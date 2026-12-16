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
