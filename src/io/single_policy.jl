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
command, after imposing the input bounds.
"""
function policy_control(model, s::PolicySnapshot, k::Integer, x; Δλ = s.Δλ)
    u = s.u_ref[:, k]
    s.outcome == :fixed && return u
    δu = policy_delta(s, k, x; Δλ)
    all(isfinite, δu) || throw(ArgumentError("nonfinite policy increment"))
    isfinite(s.max_step) && saturate!(δu, s.max_step)
    # The recursive adapter also records its Part 2 step cap.
    s.coordinates == :native || throw(ArgumentError("use Comparison.reference_control for a cone policy"))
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
        ((s.method == :hddp && s.outcome in (:accepted, :converged, :criteria_met) &&
          s.coordinates == :native && s.regularization == 0 && s.direction == :forward) ||
         (s.method == :linearized && s.outcome in (:fixed, :postsolve) &&
          0 < s.regularization < Inf)) && s.max_step >= 0 ||
        throw(ArgumentError("invalid policy metadata"))
    return s
end

function policy_data(s::PolicySnapshot)
    validate_policy(s)
    nu, n = size(s.u_ref)
    paper = s.method == :hddp
    gains = paper ? gain_tables(s) : Dict("alpha" => vec(s.α_all), "beta" => vec(s.β_all),
        "gamma" => vec(s.γ_all), "delta_lambda" => s.Δλ)
    return Dict{String, Any}(
        "format" => (paper ? "hddp-policy-v2" : "hddp-policy-v1"), "order" => "column-major", "intervals" => n,
        "nx" => size(s.x_ref, 1), "nu" => nu, "nlambda" => length(s.λ_ref), "np" => length(s.p),
        "iteration" => s.iteration, "method" => string(s.method), "outcome" => string(s.outcome),
        "direction" => string(s.direction), "coordinates" => string(s.coordinates),
        "max_step" => s.max_step, "saturated" => s.saturated, "regularization" => s.regularization,
        gains...,
        "state_reference" => vec(s.x_ref), "control_reference" => vec(s.u_ref),
        "lambda_reference" => s.λ_ref, "static_param" => s.p)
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
    if d isa AbstractDict && get(d, "format", nothing) in ("hddp-recursive-policy-v1", "hddp-recursive-policy-v2")
        return read_recursive_policy(d)
    end
    if d isa AbstractDict && get(d, "format", nothing) == "hddp-policy-v2"
        get(d, "method", nothing) == "hddp" || throw(ArgumentError("invalid HDDP policy method"))
        d = unpack_gains(d; single = true)
    end
    d isa AbstractDict && get(d, "format", nothing) in ("hddp-policy-v1", "hddp-policy-v2") &&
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
