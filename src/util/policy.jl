export save_policy_to_toml, load_policy_from_toml, policy_control, policy_delta

ControlPolicy(nu, nx, nl, n) = ControlPolicy(zeros(nu, n), zeros(nu, nx, n), zeros(nu, nl, n))

function check_policy_destination(enabled, path)
    isnothing(path) && return
    enabled || throw(ArgumentError("policy_file requires record_policy=true"))
    ispath(path) && throw(ArgumentError("policy output already exists: $path"))
    isdir(dirname(abspath(path))) || throw(ArgumentError("policy directory does not exist"))
end

# Reuse one snapshot across all accepted iterations. Rejections and failed
# backward passes must not replace it with partially filled work arrays.
function record_sweep!(traj, law, δλ, iter, outcome, cap, options)
    s = traj.policy
    keep(x, key) = isnothing(s) ? copy(x) : copyto!(getfield(s, key), x)
    traj.policy = PolicySnapshot(keep(law.α_all, :α_all), keep(law.β_all, :β_all),
        keep(law.γ_all, :γ_all), keep(traj.x_all, :x_ref), keep(traj.u_all, :u_ref),
        keep(traj.λ, :λ_ref), keep(δλ, :Δλ), keep(traj.p, :p), iter, :hddp, outcome,
        :forward, :native, cap, options.forward.is_saturated, 0.)
end

# Local feedback for a solver without a quadratic backward pass. One LQ
# sweep with frozen parameters, linearized transitions and a proximal cost
# ρ/2 ||δu||². H is a terminal Gauss-Newton metric. W = ∂²V/∂x∂λ.
# This is an auxiliary controller, never presented as a projected iteration.
function linearized_policy(stage!, traj, J, g, H, W, iter, direction, cone;
                           regularization = 1.0, fixed = false)
    nx = size(traj.x_all, 1)
    nu, n = size(traj.u_all)
    law = ControlPolicy(nu, nx, length(traj.λ), n)
    if !fixed
        # Only the previous and next values of g,H,W are live. The solves
        # overwrite the output slices, reusing one Cholesky factor per step.
        riccati!(stage!, law, J, copy(g), Matrix(H), Matrix(W), regularization, direction)
    end
    return PolicySnapshot(law.α_all, law.β_all, law.γ_all, copy(traj.x_all), copy(traj.u_all),
        copy(traj.λ), zeros(length(traj.λ)), copy(traj.p), iter, :linearized,
        fixed ? :fixed : :postsolve, direction, cone ? :cone : :native, Inf, true, regularization)
end

function riccati!(stage!, law, J, Vx, Vxx, Vxλ, ρ, direction)
    # Vx (nx), Vxx (nx × nx), Vxλ (nx × nc) — value derivatives / 価値関数の微分
    # fx, fu — state and input Jacobians in model units / モデル単位の状態・制御ヤコビ行列
    # α stores Qu until the solve. β and γ hold the feedback gains.
    # 連立方程式を解くまでは α の領域に Qu を保持し、β と γ に各ゲインを格納する。
    nx, nu, n = length(Vx), size(law.α_all, 1), size(law.α_all, 2)
    Qx, Qxx, next_Vxλ = similar(Vx), similar(Vxx), similar(Vxλ)
    Qux, Quu = zeros(nu, nx), zeros(nu, nu)
    fxT_Vxx, fuT_Vxx = similar(Vxx), similar(Qux)
    for k in (direction == :forward ? (n:-1:1) : (1:n))
        fx, fu = view(J, :, 1:nx, k), view(J, :, nx + 1:nx + nu, k)
        α, β, γ = view(law.α_all, :, k), view(law.β_all, :, :, k), view(law.γ_all, :, :, k)
        mul!(fxT_Vxx, fx', Vxx)
        mul!(fuT_Vxx, fu', Vxx)
        mul!(Qxx, fxT_Vxx, fx)
        mul!(Qux, fuT_Vxx, fx)
        mul!(Quu, fuT_Vxx, fu)
        for i in 1:nu
            Quu[i, i] += ρ
        end
        mul!(Qx, fx', Vx)
        mul!(α, fu', Vx)
        stage!(Qx, α, Qxx, Quu, k)
        R = cholesky!(Symmetric(Quu))
        α .*= -1.
        β .= .-Qux
        mul!(γ, fu', Vxλ, -1., 0.)
        ldiv!(R, α)
        ldiv!(R, β)
        ldiv!(R, γ)
        mul!(Qx, Qux', α, 1., 1.)
        mul!(Qxx, Qux', β, 1., 1.)
        for j in 2:nx, i in 1:j - 1
            Qxx[i, j] = Qxx[j, i] = (Qxx[i, j] + Qxx[j, i]) / 2
        end
        mul!(next_Vxλ, fx', Vxλ)
        mul!(next_Vxλ, Qux', γ, 1., 1.)
        Vx, Qx = Qx, Vx
        Vxx, Qxx = Qxx, Vxx
        Vxλ, next_Vxλ = next_Vxλ, Vxλ
    end
    return law
end

"""Raw affine increment at physical interval k, before step clipping or projection."""
function policy_delta(s::PolicySnapshot, k::Integer, x; Δλ = s.Δλ)
    # δu = α + β * δx + γ * δλ — preserve the original summation order / 元の加算順を保持
    # δx (nx), δλ (nc) — deviations from the reference / 基準状態と基準乗数からの変化
    # α (nu), β (nu × nx), γ (nu × nc) — feedforward and feedback / 定数項と2種のゲイン
    # δu (nu) — model input or (τ, τd) for :cone / モデル入力または無次元の (τ, τd) の増分
    i = s.direction == :forward ? k : k + 1
    δx = x - view(s.x_ref, :, i)
    α = s.α_all[:, k]
    β = view(s.β_all, :, :, k)
    γ = view(s.γ_all, :, :, k)
    δλ = Δλ
    return α + γ * δλ + β * δx
end

"""
    policy_control(model, snapshot, k, x; Δλ=snapshot.Δλ)

Evaluate a stored policy with the originating model. For backward phases x
is the state at the *right* end of physical interval k. Returns the native
command, after clipping and projection. The cone policy acts on (τ, τ*d).
"""
function policy_control(model, s::PolicySnapshot, k::Integer, x; Δλ = s.Δλ)
    u = s.u_ref[:, k]
    s.outcome == :fixed && return u
    δu = policy_delta(s, k, x; Δλ)
    all(isfinite, δu) || throw(ArgumentError("nonfinite policy increment"))
    isfinite(s.max_step) && saturate!(δu, s.max_step)
    if s.coordinates == :cone
        uses_throttle(model) || throw(ArgumentError("cone policy needs a four-control model"))
        w, _ = project_thrust_cone([u[1]; u[1] * u[2:4]] + δu)
        return vec(native_step!(zeros(4, 1), w, reshape(u, 4, 1)))
    end
    model isa LowThrustModel && check_control_size(model, u)
    u .+= δu
    (s.saturated || uses_throttle(model)) && project_control!(model, u)
    return u
end

function validate_policy(s::PolicySnapshot)
    nu, n = size(s.u_ref)
    nx, nl = size(s.x_ref, 1), length(s.λ_ref)
    nu > 0 && n > 0 && nx > 0 && size(s.x_ref, 2) == n + 1 &&
        length(s.Δλ) == nl && size(s.α_all) == (nu, n) &&
        size(s.β_all) == (nu, nx, n) && size(s.γ_all) == (nu, nl, n) ||
        throw(DimensionMismatch("policy dimension mismatch"))
    for a in (s.α_all, s.β_all, s.γ_all, s.x_ref, s.u_ref, s.λ_ref, s.Δλ, s.p)
        all(isfinite, a) || throw(ArgumentError("nonfinite policy data"))
    end
    s.iteration > 0 && s.direction in (:forward, :backward) &&
        (s.coordinates == :native || (s.coordinates == :cone && nu == 4)) &&
        ((s.method == :hddp && s.outcome in (:accepted, :converged) &&
          s.coordinates == :native && s.regularization == 0 && s.direction == :forward) ||
         (s.method == :linearized && s.outcome in (:fixed, :postsolve) &&
          0 < s.regularization < Inf)) && s.max_step >= 0 ||
        throw(ArgumentError("invalid policy metadata"))
    return s
end

function policy_data(s::PolicySnapshot)
    validate_policy(s)
    nu, n = size(s.u_ref)
    return Dict{String, Any}(
        "format" => "hddp-policy-v1", "order" => "column-major", "intervals" => n,
        "nx" => size(s.x_ref, 1), "nu" => nu, "nlambda" => length(s.λ_ref), "np" => length(s.p),
        "iteration" => s.iteration, "method" => string(s.method), "outcome" => string(s.outcome),
        "direction" => string(s.direction), "coordinates" => string(s.coordinates),
        "max_step" => s.max_step, "saturated" => s.saturated, "regularization" => s.regularization,
        "alpha" => vec(s.α_all), "beta" => vec(s.β_all), "gamma" => vec(s.γ_all),
        "state_reference" => vec(s.x_ref), "control_reference" => vec(s.u_ref),
        "lambda_reference" => s.λ_ref, "delta_lambda" => s.Δλ, "static_param" => s.p)
end

"""Write coefficients and their operating point to a new TOML file."""
function save_policy_to_toml(s::PolicySnapshot, path)
    check_policy_destination(true, path)
    data = policy_data(s)
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    return path
end
function save_policy_to_toml(traj::Trajectory, path)
    isnothing(traj.policy) && throw(ArgumentError("trajectory has no recorded policy"))
    return save_policy_to_toml(traj.policy, path)
end

"""Read a policy file or the [policy] table of a saved HDDP trajectory."""
function load_policy_from_toml(path)
    doc = TOML.parsefile(path)
    d = get(doc, "policy", doc)
    d isa AbstractDict && get(d, "format", nothing) == "hddp-policy-v1" &&
        get(d, "order", nothing) == "column-major" || throw(ArgumentError("invalid policy format"))
    function integer(key)
        x = get(d, key, nothing)
        x isa Int && 0 <= x < typemax(Int) || throw(ArgumentError("invalid $key"))
        return x
    end
    function array(key, dims...)
        a = get(d, key, nothing)
        a isa Vector && all(t -> t isa Real && !(t isa Bool) && isfinite(t), a) ||
            throw(ArgumentError("invalid $key"))
        prod(big.(dims)) == length(a) || throw(DimensionMismatch("wrong length for $key"))
        return reshape(convert(Vector{Float64}, a), dims)
    end
    label(k) = get(d, k, nothing) isa String ? Symbol(d[k]) : throw(ArgumentError("invalid $k"))
    number(k) = get(d, k, nothing) isa Union{Int, Float64} ? d[k] : throw(ArgumentError("invalid $k"))
    get(d, "saturated", nothing) isa Bool || throw(ArgumentError("invalid saturated flag"))
    n, nx, nu, nl, np = integer.(("intervals", "nx", "nu", "nlambda", "np"))
    return validate_policy(PolicySnapshot(array("alpha", nu, n), array("beta", nu, nx, n),
        array("gamma", nu, nl, n), array("state_reference", nx, n + 1),
        array("control_reference", nu, n), array("lambda_reference", nl),
        array("delta_lambda", nl), array("static_param", np), integer("iteration"),
        label("method"), label("outcome"), label("direction"), label("coordinates"),
        number("max_step"), d["saturated"], number("regularization")))
end
