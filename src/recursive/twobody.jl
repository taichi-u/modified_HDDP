export TwoBodyMap

"""
    TwoBodyMap(model, intervals; duration_s, direction=:forward, command=(u,k)->u)

Signed, autonomous two-body flow for HDDPPhase. duration_s is a positive
number or a differentiable function of w in seconds. command maps local
controls into the model's native controls. Use the same direction in the phase.
"""
struct TwoBodyMap{M, T, U} <: Function
    model::M
    intervals::Int
    duration_s::T
    direction::Symbol
    command::U
    function TwoBodyMap(model::TwoBodyProblem, intervals::Int;
                        duration_s, direction = :forward, command = native_command)
        intervals > 0 && direction in (:forward, :backward) || throw(ArgumentError("invalid two-body arc"))
        new{typeof(model), typeof(duration_s), typeof(command)}(model, intervals, duration_s, direction, command)
    end
end

native_command(u, k) = u

function signed_step(F, w)
    T = F.duration_s isa Real ? F.duration_s : F.duration_s(w)
    0 < T < Inf || throw(DomainError(T, "flight time must be positive"))
    return (F.direction == :forward ? T : -T) / (F.intervals * F.model.params.tsf)
end

function (F::TwoBodyMap)(x, u, w, k)
    # x: scaled [r; v; m], dt: signed model time / 無次元状態と符号付きモデル時間
    x[7] > 0 && norm(x[1:3]) > 0 && all(isfinite, x) ||
        throw(DomainError(x, "invalid two-body state"))
    dt = signed_step(F, w)
    command = F.command(u, k)
    check_control_size(F.model, command)
    all(isfinite, command) && (!uses_throttle(F.model) ||
        (0 <= command[1] <= 1 && throttle_feasible(command, 8eps()))) ||
        throw(DomainError(command, "invalid two-body command"))
    alternative_map(F.model) && return low_thrust_step(F.model, x, command, dt)
    prop = make_propagator(F.model, [x; command], false, dt)
    _, state = propagate(prop; save_everystep = false, save_start = false, reltol = 1e-12, abstol = 1e-12)
    return state[1:7, end]
end

function stage_transition(F::TwoBodyMap, q, ix, iw, k)
    # y = [x; native u], Φ = ∂y_end/∂y, Ψ = ∂²y_end/∂y².
    # 飛行時間の混合微分には出口の速度場 f とヤコビ行列 fx を使う。
    length(ix) == 7 || throw(DimensionMismatch("two-body state must have seven elements"))
    if alternative_map(F.model)
        # Differentiate the complete signed map, including the clock and time parameters.
        # 時間の静的変数と Sundman の時計補正も含む区間写像を二階まで微分する。
        return transition_jet(q) do v
            u = F.command(v[8 + length(iw):end], k)
            alternative_step(F.model, v[ix], u, signed_step(F, v[iw]))
        end
    end
    inputs(v) = [v[ix]; F.command(v[8 + length(iw):end], k); signed_step(F, v[iw])]
    y = inputs(q)
    prop = make_propagator(F.model, y[1:end - 1], true, y[end])
    _, state, Φ, Ψ = propagate(prop; save_everystep = false, save_start = false,
                              reltol = 1e-12, abstol = 1e-12)
    f = similar(prop.x0)
    fx, _ = Dynamics.time_partials!(f, state[:, end], prop.kwargs)
    # F_t = f, F_ty = fx Φ, F_tt = fx f. Chain signed time and control coordinates.
    # 符号付き時間と制御座標の変換を二階まで合成する。
    D = [Φ[1:7, :, end] f[1:7]]
    D2 = zeros(7, length(y), length(y))
    D2[:, 1:end - 1, 1:end - 1] = Ψ[1:7, :, :, end]
    D2[:, end, :] = fx[1:7, :] * [Φ[:, :, end] f]
    D2[:, :, end] = D2[:, end, :]
    inner = transition_jet(inputs, q)
    H = zeros(7, length(q), length(q))
    for j in 1:7
        @views H[j, :, :] .= inner.D' * D2[j, :, :] * inner.D
        for a in axes(D, 2)
            @views H[j, :, :] .+= D[j, a] .* inner.D2[a, :, :]
        end
    end
    return TransitionJet(D * inner.D, H)
end

# Native directions live in the unit ball. Reapply the physical bound after
# feedback since Eq. (40) is only a tangent approximation to a curved surface.
# 方向ベクトルの有効制約は接平面近似なので、前進時に物理上限を再適用する。
function enforce_native_bounds!(p, u, k)
    F = p.dynamics
    if F isa TwoBodyMap && F.command === native_command
        project_control!(F.model, u)
        all(p.u_lower[:, k] .<= u .<= p.u_upper[:, k]) ||
            throw(DomainError(u, "bounded command violates component bounds"))
    end
    return u
end

function recursive_twobody(prob, u_scale, λ_scale)
    # TwoBodyProblem uses model force units or dimensionless (τ, d).
    # 直交推力はモデル単位、4 変数の大きさ・方向は無次元。
    m = prob.model
    limit = m.params.max_thrust
    native = uses_throttle(m)
    F = TwoBodyMap(m, prob.n_stage; duration_s = prob.n_stage * m.params.Δt * m.params.tsf)
    lower = native ? [0., -Inf, -Inf, -Inf] : fill(-limit, 3)
    upper = native ? [1., Inf, Inf, Inf] : fill(limit, 3)
    g(x, u, w, k) = native ? [sum(abs2, u[2:4]) - 1.] : [sum(abs2, u) - limit^2]
    return RecursiveHDDP(HDDPPhase(prob.u_all_guess;
        initial = w -> prob.x0, λ = prob.λ, dynamics = F, inequalities = g,
        phase_cost = (x, w, xn, wn) -> phase_cost_func(m, x, prob.p),
        equalities = (x, w, xn, wn) -> phase_constraint_func(m, x, prob.p),
        u_lower = lower, u_upper = upper, u_scale, λ_scale))
end
