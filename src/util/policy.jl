export save_policy_to_toml, load_policy_from_toml, policy_control, policy_delta

ControlPolicy(nu, nx, nl, n) = ControlPolicy(zeros(nu,n), zeros(nu,nx,n), zeros(nu,nl,n))

function check_policy_destination(enabled, path)
    isnothing(path) && return
    enabled || throw(ArgumentError("policy_file requires record_policy=true"))
    ispath(path) && throw(ArgumentError("policy output already exists: $path"))
    isdir(dirname(abspath(path))) || throw(ArgumentError("policy directory does not exist"))
end

# Reuse one snapshot across all accepted iterations. Rejections and failed
# backward passes must not replace it with partially filled work arrays.
function record_sweep!(z, law, dλ, iter, outcome, cap, option)
    s = z.policy
    keep(x, key) = isnothing(s) ? copy(x) : copyto!(getfield(s, key), x)
    z.policy = PolicySnapshot(keep(law.α_all,:α_all), keep(law.β_all,:β_all),
        keep(law.γ_all,:γ_all), keep(z.x_all,:x_ref), keep(z.u_all,:u_ref),
        keep(z.λ,:λ_ref), keep(dλ,:Δλ), keep(z.p,:p), iter, :hddp, outcome,
        :forward, :native, cap, option.forward.is_saturated, 0.)
end

# Local feedback for a solver without a quadratic backward pass. One LQ
# sweep with frozen parameters, linearized transitions and a proximal cost
# ρ/2 ||δu||². H is a terminal Gauss-Newton metric. W = ∂²V/∂x∂λ.
# This is an auxiliary controller, never presented as a projected iteration.
function linearized_policy(stage!, z, J, g, H, W, iter, direction, cone;
                           regularization=1.0, fixed=false)
    nx = size(z.x_all,1)
    nu, n = size(z.u_all)
    law = ControlPolicy(nu,nx,length(z.λ),n)
    if !fixed
        # Only the previous and next values of g,H,W are live. The solves
        # overwrite the output slices, reusing one Cholesky factor per step.
        riccati!(stage!,law,J,copy(g),Matrix(H),Matrix(W),regularization,direction)
    end
    return PolicySnapshot(law.α_all, law.β_all, law.γ_all, copy(z.x_all), copy(z.u_all),
        copy(z.λ), zeros(length(z.λ)), copy(z.p), iter, :linearized,
        fixed ? :fixed : :postsolve, direction, cone ? :cone : :native, Inf, true, regularization)
end

function riccati!(stage!,law,J,g,H,W,ρ,direction)
    nx,nu,n = length(g),size(law.α_all,1),size(law.α_all,2)
    qx,qxx,nextW=similar(g),similar(H),similar(W)
    qux,quu=zeros(nu,nx),zeros(nu,nu)
    AtH,BtH=similar(H),similar(qux)
    for k in (direction == :forward ? (n:-1:1) : (1:n))
        A, B = view(J,:,1:nx,k), view(J,:,nx+1:nx+nu,k)
        a,b,c=view(law.α_all,:,k),view(law.β_all,:,:,k),view(law.γ_all,:,:,k)
        mul!(AtH,A',H)
        mul!(BtH,B',H)
        mul!(qxx,AtH,A)
        mul!(qux,BtH,A)
        mul!(quu,BtH,B)
        for i in 1:nu
            quu[i,i]+=ρ
        end
        mul!(qx,A',g)
        mul!(a,B',g)
        stage!(qx,a,qxx,quu,k)
        R=cholesky!(Symmetric(quu))
        a .*= -1.
        b .= .-qux
        mul!(c,B',W,-1.,0.)
        ldiv!(R,a)
        ldiv!(R,b)
        ldiv!(R,c)
        mul!(qx,qux',a,1.,1.)
        mul!(qxx,qux',b,1.,1.)
        for j in 2:nx,i in 1:j-1
            qxx[i,j]=qxx[j,i]=(qxx[i,j]+qxx[j,i])/2
        end
        mul!(nextW,A',W)
        mul!(nextW,qux',c,1.,1.)
        g,qx=qx,g
        H,qxx=qxx,H
        W,nextW=nextW,W
    end
    return law
end

"""Raw affine increment at physical interval k, before step clipping or projection."""
function policy_delta(s::PolicySnapshot, k::Integer, x; Δλ=s.Δλ)
    i = s.direction == :forward ? k : k+1
    dx = x - view(s.x_ref,:,i)
    return s.α_all[:,k] + view(s.γ_all,:,:,k)*Δλ + view(s.β_all,:,:,k)*dx
end

"""
    policy_control(model, snapshot, k, x; Δλ=snapshot.Δλ)

Evaluate a stored policy with the originating model. For backward phases x
is the state at the *right* end of physical interval k. Returns the native
command, after clipping and projection. The cone policy acts on (τ, τ*d).
"""
function policy_control(model, s::PolicySnapshot, k::Integer, x; Δλ=s.Δλ)
    u = s.u_ref[:,k]
    s.outcome == :fixed && return u
    du = policy_delta(s, k, x; Δλ)
    all(isfinite,du) || throw(ArgumentError("nonfinite policy increment"))
    isfinite(s.max_step) && saturate!(du, s.max_step)
    if s.coordinates == :cone
        uses_throttle(model) || throw(ArgumentError("cone policy needs a four-control model"))
        w, _ = project_thrust_cone([u[1]; u[1]*u[2:4]] + du)
        return vec(native_step!(zeros(4,1), w, reshape(u,4,1)))
    end
    model isa LowThrustModel && check_control_size(model,u)
    u .+= du
    (s.saturated || uses_throttle(model)) && project_control!(model, u)
    return u
end

function validate_policy(s::PolicySnapshot)
    nu,n = size(s.u_ref)
    nx,nl = size(s.x_ref,1),length(s.λ_ref)
    nu > 0 && n > 0 && nx > 0 && size(s.x_ref,2) == n+1 &&
        length(s.Δλ) == nl && size(s.α_all) == (nu,n) &&
        size(s.β_all) == (nu,nx,n) && size(s.γ_all) == (nu,nl,n) ||
        throw(DimensionMismatch("policy dimension mismatch"))
    for a in (s.α_all,s.β_all,s.γ_all,s.x_ref,s.u_ref,s.λ_ref,s.Δλ,s.p)
        all(isfinite,a) || throw(ArgumentError("nonfinite policy data"))
    end
    s.iteration > 0 && s.direction in (:forward,:backward) &&
        (s.coordinates == :native || (s.coordinates == :cone && nu == 4)) &&
        ((s.method == :hddp && s.outcome in (:accepted,:converged) &&
          s.coordinates == :native && s.regularization == 0 && s.direction == :forward) ||
         (s.method == :linearized && s.outcome in (:fixed,:postsolve) &&
          0 < s.regularization < Inf)) && s.max_step >= 0 ||
        throw(ArgumentError("invalid policy metadata"))
    return s
end

function policy_data(s::PolicySnapshot)
    validate_policy(s)
    nu,n = size(s.u_ref)
    return Dict{String,Any}(
        "format"=>"hddp-policy-v1", "order"=>"column-major", "intervals"=>n,
        "nx"=>size(s.x_ref,1), "nu"=>nu, "nlambda"=>length(s.λ_ref), "np"=>length(s.p),
        "iteration"=>s.iteration, "method"=>string(s.method), "outcome"=>string(s.outcome),
        "direction"=>string(s.direction), "coordinates"=>string(s.coordinates),
        "max_step"=>s.max_step, "saturated"=>s.saturated, "regularization"=>s.regularization,
        "alpha"=>vec(s.α_all), "beta"=>vec(s.β_all), "gamma"=>vec(s.γ_all),
        "state_reference"=>vec(s.x_ref), "control_reference"=>vec(s.u_ref),
        "lambda_reference"=>s.λ_ref, "delta_lambda"=>s.Δλ, "static_param"=>s.p)
end

"""Write coefficients and their operating point to a new TOML file."""
function save_policy_to_toml(s::PolicySnapshot, path)
    check_policy_destination(true, path)
    data = policy_data(s)
    open(io -> TOML.print(io, data; sorted=true),path,"w")
    return path
end
function save_policy_to_toml(z::Trajectory, path)
    isnothing(z.policy) && throw(ArgumentError("trajectory has no recorded policy"))
    return save_policy_to_toml(z.policy, path)
end

"""Read a policy file or the [policy] table of a saved HDDP trajectory."""
function load_policy_from_toml(path)
    doc = TOML.parsefile(path)
    d = get(doc,"policy",doc)
    d isa AbstractDict && get(d,"format",nothing) == "hddp-policy-v1" &&
        get(d,"order",nothing) == "column-major" || throw(ArgumentError("invalid policy format"))
    function integer(key)
        x = get(d,key,nothing)
        x isa Int && 0 <= x < typemax(Int) || throw(ArgumentError("invalid $key"))
        return x
    end
    function array(key, dims...)
        a = get(d,key,nothing)
        a isa Vector && all(t -> t isa Real && !(t isa Bool) && isfinite(t),a) ||
            throw(ArgumentError("invalid $key"))
        prod(big.(dims)) == length(a) || throw(DimensionMismatch("wrong length for $key"))
        return reshape(convert(Vector{Float64},a), dims)
    end
    label(k) = get(d,k,nothing) isa String ? Symbol(d[k]) : throw(ArgumentError("invalid $k"))
    number(k) = get(d,k,nothing) isa Union{Int,Float64} ? d[k] : throw(ArgumentError("invalid $k"))
    get(d,"saturated",nothing) isa Bool || throw(ArgumentError("invalid saturated flag"))
    n, nx, nu, nl, np = integer.(("intervals","nx","nu","nlambda","np"))
    return validate_policy(PolicySnapshot(array("alpha",nu,n), array("beta",nu,nx,n),
        array("gamma",nu,nl,n), array("state_reference",nx,n+1),
        array("control_reference",nu,n), array("lambda_reference",nl),
        array("delta_lambda",nl), array("static_param",np), integer("iteration"),
        label("method"), label("outcome"), label("direction"), label("coordinates"),
        number("max_step"), d["saturated"], number("regularization")))
end
