function propagate_phase(p, law, δprev, δw1)
    # Eq. (52) precedes (48) on the forward pass. Bounds are in model units.
    # 前進時は静的変数、乗数、制御の順。上下限はモデル単位で適用する。
    if isnothing(law)
        w, λ, u = copy(p.w), copy(p.λ), copy(p.u)
        δw, δλ = Float64[], Float64[]
    else
        δxprev, δwprev, δλprev = δprev
        step = isempty(δxprev) ? law.Aw :
            law.Aw + law.Bw * δxprev + law.Cw * δwprev + law.Dw * δλprev
        w = clamp.(law.ref.w + step, p.w_lower, p.w_upper)
        δw = [w - law.ref.w; δw1]
        δλ = law.Aλ + law.Cλ * δw
        λ = law.ref.λ + δλ
        u = similar(p.u)
    end
    x0 = p.initial(w)
    x0 isa AbstractVector && !isempty(x0) || throw(ArgumentError("Γ must return a state vector"))
    x = Matrix{Float64}(undef, length(x0), size(u, 2) + 1)
    x[:, inlet(p, first(phase_order(p)))] = x0
    for k in phase_order(p)
        state = x[:, inlet(p, k)]
        if !isnothing(law)
            δu = policy_delta(law, k, state; δw, δλ)
            isfinite(law.max_step) && saturate!(δu, law.max_step)  # Part 2 (9)
            u[:, k] = clamp.(law.ref.u[:, k] + δu, p.u_lower[:, k], p.u_upper[:, k])
            enforce_native_bounds!(p, view(u, :, k), k)
        end
        x[:, outlet(p, k)] = p.dynamics(state, u[:, k], w, k)
    end
    all(isfinite, x) && all(isfinite, u) && all(isfinite, w) && all(isfinite, λ) ||
        throw(DomainError(w, "nonfinite forward pass"))
    return PhasePoint(x, u, w, λ)
end

function recursive_rollout(phases, laws = nothing, cyclic_boundary = :coupled)
    points = PhasePoint[]
    δprev = (Float64[], Float64[], Float64[])
    for (i, p) in enumerate(phases)
        law = isnothing(laws) ? nothing : laws[i]
        δw1 = i == 1 || isnothing(law) || cyclic_boundary == :paper ? Float64[] : points[1].w - laws[1].ref.w
        z = propagate_phase(p, law, δprev, δw1)
        push!(points, z)
        if !isnothing(law)
            δprev = (phase_end(p, z) - phase_end(p, law.ref), [z.w - law.ref.w; δw1], z.λ - law.ref.λ)
        end
    end
    return points
end

"""Apply a stored recursive policy once, starting from its own reference."""
function replay_policy(prob::RecursiveHDDP, policy::RecursivePolicy)
    length(prob.phases) == length(policy.phases) || throw(DimensionMismatch("phase count"))
    for (p, law) in zip(prob.phases, policy.phases)
        p.direction == law.direction && size(p.u) == size(law.ref.u) &&
            length(p.w) == length(law.ref.w) && length(p.λ) == length(law.ref.λ) ||
            throw(DimensionMismatch("incompatible phase or direction"))
    end
    phases = recursive_rollout(prob.phases, policy.phases, policy.cyclic_boundary)
    return (; phases, recursive_metrics(prob.phases, phases)...)
end

function recursive_trial(phases, laws, current, σ, ER, cyclic_boundary)
    try
        points = recursive_rollout(phases, laws, cyclic_boundary)
        trial = recursive_metrics(phases, points)
        # Eq. (55) in differences to avoid subtracting large offsets / 大きい定数項の相殺を避ける
        actual = (trial.cost - current.cost) + (trial.dual - current.dual) +
                 σ * dot(trial.residual - current.residual, trial.residual + current.residual)
        # In an exact quadratic saddle problem primal and dual changes can cancel.
        # 主・双対の変化が相殺した場合だけ、丸め幅内の一致と残差の改善を要求する。
        noise = 32eps(Float64) * max(1., abs(current.cost), abs(current.dual))
        cancelled = abs(ER) <= noise && abs(actual - ER) <= noise &&
                    max(trial.f, trial.violation) < max(current.f, current.violation) / 2
        return (; points, trial, actual, cancelled, ρ = cancelled ? 1. : actual / ER)
    catch err
        err isa Union{DomainError, Dynamics.PropagationError} || rethrow()
        return (; points = nothing, trial = nothing, actual = NaN, cancelled = false, ρ = NaN)
    end
end
