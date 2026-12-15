# The magnitude and direction constraints have different units from the
# physical thrust bound. Never project a four-control column onto a force ball.
const LowThrustModel = Union{TwoBodyProblem, TwoBodySundman, DestinySpiral}

stage_value(::Union{TwoBodyProblem, TwoBodySundman}, x, u, k, p) = 0.0
stage_value(m::DestinySpiral, x, u, k, p) = spiral_barrier(m.params, view(x, :, k))

uses_throttle(model) = false
uses_throttle(model::LowThrustModel) = model.params.control_formulation == Dynamics.RELAXED

function check_control_size(model::LowThrustModel, u)
    n = uses_throttle(model) ? 4 : 3
    size(u, 1) == n || throw(DimensionMismatch("expected $n control rows"))
end

"""Return the Cartesian thrust history in model force units (3 × stages)."""
function cartesian_thrust(model::LowThrustModel, u::AbstractMatrix)
    # u (nu × N) — Cartesian forces or dimensionless (τ, d) / 直交推力または無次元指令
    # F = Tmax τ d (3 × N) — model force units / モデル単位の推力。N は区間数。
    check_control_size(model, u)
    uses_throttle(model) || return copy(u)
    return model.params.max_thrust .* u[1:1, :] .* u[2:4, :]
end

"""
    throttle_controls(thrust, max_thrust)

Convert Cartesian columns to dimensionless [τ, dx, dy, dz]. Thrust and limit
must use the same units. A coast inherits the nearest firing direction
(earlier on ties), or the first axis for an entirely unpowered arc.
"""
function throttle_controls(thrust::AbstractMatrix, max_thrust)
    # thrust (3 × N), max_thrust — same force units / 推力履歴と上限は同じ力の単位
    # q (4 × N) — throttle and direction / 無次元のスロットルと方向
    size(thrust, 1) == 3 || throw(DimensionMismatch("expected three Cartesian rows"))
    check_thrust_limit(max_thrust)
    max_thrust > 0 || throw(ArgumentError("a positive thrust limit is required"))
    magnitudes = [norm(v) for v in eachcol(thrust)]
    all(x -> isfinite(x) && x <= max_thrust * (1 + 8 * eps()), magnitudes) ||
        throw(ArgumentError("initial thrust must be finite and within max_thrust"))
    on = findall(>(0), magnitudes)
    q = zeros(4, size(thrust, 2))
    for k in eachindex(magnitudes)
        if isempty(on)
            q[2, k] = 1
            continue
        end
        idx = searchsortedfirst(on, k)
        left, right = on[max(1, idx - 1)], on[min(end, idx)]
        j = k - left <= right - k ? left : right
        q[1, k] = min(1, magnitudes[k] / max_thrust)
        q[2:4, k] = thrust[:, j] ./ magnitudes[j]
    end
    return q
end

function throttle_feasible(u, tol)
    return all(isfinite, u) && -tol <= u[1] <= 1 + tol && norm(view(u, 2:4)) <= 1 + tol
end

function initial_controls(model::LowThrustModel, x0, controls, λ)
    length(x0) == 7 || throw(DimensionMismatch("low thrust requires seven states"))
    all(isfinite, x0) && x0[7] > 0 && norm(x0[1:3]) > 0 ||
        throw(ArgumentError("expected finite states, positive mass and nonzero position"))
    all(isfinite, controls) && all(isfinite, λ) ||
        throw(ArgumentError("controls and multipliers must be finite"))
    length(λ) == model.num_phase_constraints ||
        throw(DimensionMismatch("wrong number of terminal multipliers for this model"))
    size(controls, 2) > 0 || throw(ArgumentError("at least one control interval is required"))
    if uses_throttle(model) && size(controls, 1) == 3
        return throttle_controls(controls, model.params.max_thrust)
    end
    check_control_size(model, controls)
    if uses_throttle(model)
        all(q -> 0 <= q[1] <= 1 && throttle_feasible(q, 8 * eps()), eachcol(controls)) ||
            throw(ArgumentError("initial throttle or direction is outside its bounds"))
    end
    return controls
end

function project_control!(model, u)
    if uses_throttle(model)
        u[1] = clamp(u[1], 0, 1)
        saturate!(view(u, 2:4), 1.0)
    else
        saturate!(u, model.params.max_thrust)
    end
    return u
end

function stage_constraint_func(model::LowThrustModel, x, u, t, p)
    # g ≤ 0 — one squared force residual or three dimensionless bounds per stage
    # 各区間で直交形式は推力二乗の差、4変数形式は無次元の3不等式。
    check_control_size(model, u)
    if uses_throttle(model)
        τ = u[1:1, :]
        return vcat(-τ, τ .- 1, sum(abs2, u[2:4, :]; dims = 1) .- 1)
    end
    g = u[1, :].^2 .+ u[2, :].^2 .+ u[3, :].^2 .- model.params.max_thrust^2
    return reshape(g, 1, :)
end

function stage_constraint_func_diff(model::LowThrustModel, x, u, t, p, dg)
    check_control_size(model, u)
    dg.dx .= 0
    dg.du .= 0
    dg.dp .= 0
    if uses_throttle(model)
        dg.du[1, 1, :] .= -1
        dg.du[2, 1, :] .= 1
        dg.du[3, 2:4, :] .= 2 .* u[2:4, :]
    else
        dg.du[1, :, :] = 2 .* u
    end
    return dg
end

independent_step(model::TwoBodyProblem) = model.params.Δt
independent_step(model::Union{TwoBodySundman, DestinySpiral}) = model.params.Δν

propagation_mode(model::TwoBodyProblem) = model.params.propagation
propagation_mode(::Union{TwoBodySundman, DestinySpiral}) = :sundman
alternative_map(m) = m isa TwoBodyProblem && propagation_mode(m) != :continuous_thrust

function make_propagator(model::LowThrustModel, y, need_stm, step = independent_step(model))
    alternative_map(model) && throw(ArgumentError("use low_thrust_step for fixed-time impulse or Sundman maps"))
    p = model.params
    C = model isa TwoBodyProblem ? TwoBodyPropagator : TwoBodySundmanPropagator
    return C(y, (0.0, step); μ = p.μ, isp = p.isp, g0 = p.g0 / (p.lsf / p.tsf^2),
             control_formulation = p.control_formulation, max_thrust = p.max_thrust,
             eps_mass_leak = p.dm_eps, need_stm)
end

# A batch is evaluated column by column. A trajectory may include its
# terminal node. A vector call is always a single autonomous stage.
function check_stages(x, u)
    n = size(u, 2)
    size(x, 1) == 7 && size(x, 2) in (n, n + 1) && n > 0 ||
        throw(DimensionMismatch("expected N or N+1 seven-state columns for N controls"))
    return n
end

function low_thrust_step(model, x, u, step = independent_step(model))
    # x (7) — scaled position, velocity, mass / 無次元位置・速度・質量
    # step — signed scaled time or angle [rad] / 符号付きの無次元時間または角度 [rad]
    if alternative_map(model)
        all(isfinite, x) && x[7] > 0 && norm(view(x, 1:3)) > 0 && all(isfinite, u) &&
            (!uses_throttle(model) || (0 <= u[1] <= 1 && throttle_feasible(u, 8eps()))) ||
            throw(DomainError(x, "invalid two-body state or command"))
        y = alternative_step(model, x, u, step)
        all(isfinite, y) && y[7] > 0 || throw(DomainError(y, "invalid propagated state"))
        return y
    end
    _, state = propagate(make_propagator(model, [x; u], false, step);
                         save_everystep = false, save_start = false)
    return state[1:7, end]
end

"""Evaluate a vector pair or a batch of independent low-thrust steps."""
function dynamics_func(model::LowThrustModel, x, u, t, p)
    check_control_size(model, u)
    n = check_stages(x, u)
    if x isa AbstractVector || u isa AbstractVector
        size(x, 2) == n == 1 || throw(DimensionMismatch("expected one vector pair"))
        return low_thrust_step(model, view(x, :, 1), view(u, :, 1))
    end
    return reduce(hcat, [low_thrust_step(model, view(x, :, j), view(u, :, j)) for j in 1:n])
end

"""Calculate both orders of state, control, and mixed sensitivities per stage."""
function dynamics_func_diff(model::LowThrustModel, x, u, t, p, df)
    # y = [x; u] (n = 7 + nu) — augmented model state / 制御を含むモデル状態
    # Φ (n × n), Ψ (n × n × n) per sample — first and second variations / 各時点の一次・二次感度
    # df.dxu[:, :, :, k] = fxu (7 × 7 × nu) — output, state, input / 出力、状態、制御の順
    check_control_size(model, u)
    check_stages(x, u)
    controls = 8:7 + size(u, 1)
    Threads.@threads for k in axes(u, 2)
        y = [view(x, :, k); view(u, :, k)]
        if alternative_map(model)
            jet = transition_jet(v -> alternative_step(model, v[1:7], v[controls], independent_step(model)), y)
            Φ, Ψ = jet.D, jet.D2
        else
            _, _, first_order, second_order = propagate(make_propagator(model, y, true);
                                                       save_everystep = false, save_start = false)
            Φ, Ψ = view(first_order, :, :, size(first_order, 3)), view(second_order, :, :, :, size(second_order, 4))
        end
        @views df.dx[:, :, k] .= Φ[1:7, 1:7]
        @views df.du[:, :, k] .= Φ[1:7, controls]
        @views df.dxx[:, :, :, k] .= Ψ[1:7, 1:7, 1:7]
        @views df.dxu[:, :, :, k] .= Ψ[1:7, 1:7, controls]
        @views df.duu[:, :, :, k] .= Ψ[1:7, controls, controls]
    end
    df.dp .= 0
    df.dpp .= 0
    df.dxp .= 0
    df.dup .= 0
    return df
end

# Both Sundman models use the same weighted least-squares terminal cost.
# The Hessian also contains the residual-weighted constraint curvature.
const AngularModel = Union{TwoBodySundman, DestinySpiral}

function phase_cost_func(model::AngularModel, xf, p)
    ψ = phase_constraint_func(model, xf, p)
    return -model.params.cmf * xf[7] + ψ' * diagm(model.params.cxf) * ψ
end

function phase_cost_func_diff(model::AngularModel, xf, p, dϕ)
    return terminal_cost_diff(model, xf, p, dϕ,
        phase_constraint_func_diff(model, xf, p, Diffψx(model.num_phase_constraints, 7)))
end

function terminal_cost_diff(model::AngularModel, xf, p, dϕ, dψ)
    ψ = phase_constraint_func(model, xf, p)
    weighted = 2 .* model.params.cxf .* ψ
    dϕ.dx .= dψ.dx' * weighted
    dϕ.dx[7] = -model.params.cmf
    dϕ.dxx .= 2 .* (dψ.dx' * Diagonal(model.params.cxf) * dψ.dx)
    for k in eachindex(ψ)
        @views dϕ.dxx .+= weighted[k] .* dψ.dxx[k, :, :]
    end
    return dϕ
end
