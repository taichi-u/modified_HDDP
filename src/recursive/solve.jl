function propagate_phase(p, law, δprev, δw1)
    # Eq. (52) precedes (48) on the forward pass. Bounds are in model units.
    # 前進時は静的変数、乗数、制御の順。上下限はモデル単位で適用する。
    if isnothing(law)
        w, λ, u = copy(p.w), copy(p.λ), copy(p.u)
        δw, δλ = Float64[], Float64[]
    else
        δxprev, δwprev, δλprev = δprev
        step = law.Aw + law.Bw * δxprev + law.Cw * δwprev + law.Dw * δλprev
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
            u[:, k] = clamp.(law.ref.u[:, k] + δu, p.u_lower[:, k], p.u_upper[:, k])
            enforce_native_bounds!(p, view(u, :, k), k)
        end
        x[:, outlet(p, k)] = p.dynamics(state, u[:, k], w, k)
    end
    all(isfinite, x) && all(isfinite, u) && all(isfinite, w) && all(isfinite, λ) ||
        throw(DomainError(w, "nonfinite forward pass"))
    return PhasePoint(x, u, w, λ)
end

function recursive_rollout(phases, laws = nothing)
    points = PhasePoint[]
    δprev = (Float64[], Float64[], Float64[])
    for (i, p) in enumerate(phases)
        law = isnothing(laws) ? nothing : laws[i]
        δw1 = i == 1 || isnothing(law) ? Float64[] : points[1].w - laws[1].ref.w
        z = propagate_phase(p, law, δprev, δw1)
        push!(points, z)
        if !isnothing(law)
            δprev = (phase_end(p, z) - phase_end(p, law.ref), [z.w - law.ref.w; δw1], z.λ - law.ref.λ)
        end
    end
    return points
end

function recursive_metrics(phases, points)
    # h = J_raw/M, f = ||[ψ₁; …; ψ_M]||₂/M (58). Track inequalities separately.
    # h は平均費用、f は連結残差の二乗和平方根を相数で割った値。区間違反は別集計。
    cost, dual, violation = 0., 0., 0.
    residual = Float64[]
    M = length(points)
    for (i, p) in enumerate(phases)
        z = points[i]
        for k in phase_order(p)
            args = (z.x[:, inlet(p, k)], z.u[:, k], z.w, k)
            cost += p.stage_cost(args...)
            violation = max(violation, maximum(p.inequalities(args...); init = 0.))
        end
        j = mod1(i + 1, M)
        args = (phase_end(p, z), z.w, phase_start(phases[j], points[j]), points[j].w)
        ψ = p.equalities(args...)
        ψ isa AbstractVector && length(ψ) == length(z.λ) ||
            throw(DimensionMismatch("phase $i: one multiplier per equality required"))
        cost += p.phase_cost(args...)
        dual += dot(z.λ, ψ)
        append!(residual, ψ)
    end
    f = norm(residual) / M
    all(isfinite, (cost, dual, f, violation)) || throw(DomainError(f, "nonfinite objective or constraints"))
    return (; cost, dual, residual, residual_inf = norm(residual, Inf), h = cost / M, f, violation)
end

"""Apply a stored recursive policy once, starting from its own reference."""
function replay_policy(prob::RecursiveHDDP, policy::RecursivePolicy)
    length(prob.phases) == length(policy.phases) || throw(DimensionMismatch("phase count"))
    for (p, law) in zip(prob.phases, policy.phases)
        p.direction == law.direction && size(p.u) == size(law.ref.u) &&
            length(p.w) == length(law.ref.w) && length(p.λ) == length(law.ref.λ) ||
            throw(DimensionMismatch("incompatible phase or direction"))
    end
    phases = recursive_rollout(prob.phases, policy.phases)
    return (; phases, recursive_metrics(prob.phases, phases)...)
end

function radius_update(ρ, Δ, options)
    # Eq. (56), Step 5 on p. 37. Both bands accept, only the inner band grows.
    # 内帯では拡大、外帯では維持。上下いずれに外れても棄却して縮小。
    error = abs(ρ - 1)
    error <= options.ϵ1 && return true, min((1 + options.κ) * Δ, options.Δ_max)
    error <= options.ϵ2 && return true, Δ
    return false, max((1 - options.κ) * Δ, options.Δ_min)
end

function penalty_update(σ, h, f, f_new, kσ)
    # Step 6 uses the old h, f before Step 7 / 基準点の値を使い、採択後にだけ更新
    f_new > f || return σ
    target = iszero(f) ? (h > 0 ? Inf : 0.) : 0.5 * h / f^2
    return clamp(target, σ, kσ * σ)
end

function recursive_trial(phases, laws, current, σ, ER)
    try
        points = recursive_rollout(phases, laws)
        trial = recursive_metrics(phases, points)
        # Eq. (55) in differences to avoid subtracting large offsets / 大きい定数項の相殺を避ける
        actual = (trial.cost - current.cost) + (trial.dual - current.dual) +
                 σ * dot(trial.residual - current.residual, trial.residual + current.residual)
        # In an exact quadratic saddle problem primal and dual changes can cancel.
        # 主・双対の変化が相殺した場合だけ、丸め幅内の一致と残差の改善を要求する。
        noise = 32eps(Float64) * max(1., abs(current.cost), abs(current.dual))
        cancelled = abs(ER) <= noise && abs(actual - ER) <= noise &&
                    max(trial.f, trial.violation) < max(current.f, current.violation) / 2
        return (; points, trial, actual, ρ = cancelled ? 1. : actual / ER)
    catch err
        err isa Union{DomainError, Dynamics.PropagationError} || rethrow()
        return (; points = nothing, trial = nothing, actual = NaN, ρ = NaN)
    end
end

"""
    solve(prob::RecursiveHDDP; σ=1., Δ_ini=1., tol_optimal=1e-10, tol_feasible=1e-9, ...)

Solve a single- or multi-phase problem by Eqs. (13)–(58). Returns
(status, trace, result). Each trace row describes the reference BEFORE the
trial. result.phases contains chronological x, u and local w, λ. A recorded
policy is evaluated at its own reference, including on an iteration limit.
"""
function solve(prob::RecursiveHDDP; σ = 1., kσ = 1.1, Δ_ini = 1., Δ_min = 1e-12, Δ_max = 1e6,
               ϵ1 = 0.01, ϵ2 = 0.1, κ = 0.25, cutoff = 1e-13, active_tol = 1e-12,
               tol_optimal = 1e-10, tol_feasible = 1e-9, tol_stationarity = sqrt(tol_optimal),
               max_minor_iter::Integer = 500, record_policy::Bool = true, policy_file = nothing)
    check_policy_destination(record_policy, policy_file)
    all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0,
        (tol_optimal, tol_feasible, tol_stationarity, Δ_min, Δ_ini, Δ_max, active_tol, kσ)) &&
        0 <= cutoff < Inf && 0 <= ϵ1 < ϵ2 < 1 && 0 < κ < 1 && Δ_min <= Δ_ini <= Δ_max &&
        0 < σ < Inf && kσ > 1 && max_minor_iter >= 0 && !(max_minor_iter isa Bool) ||
        throw(ArgumentError("invalid recursive HDDP options"))
    options = (; Δ_min, Δ_max, ϵ1, ϵ2, κ, cutoff, active_tol, κ_easy = 1e-10,
               max_iter = 150, λ_max = 1e25)
    phases = prob.phases
    points = recursive_rollout(phases)
    current = recursive_metrics(phases, points)
    Δ = float(Δ_ini)
    trace = NamedTuple[]
    status = :max_minor_iter
    policy = jets = nothing
    for iteration in 1:max_minor_iter
        if isnothing(jets)
            jets = expand_trajectory(phases, points, σ)
        end
        sweep = try
            recursive_sweep(phases, points, jets, Δ, options)
        catch err
            err isa SweepFailure || rethrow()
            status = err.reason
            break
        end
        # Sign-cancelling ER or tiny trust radii alone must never certify a solution.
        # ER の相殺や半径縮小だけで収束としない。停留性、実行可能性、曲率を独立に確認。
        is_converged = abs(sweep.ER) < tol_optimal && current.f < tol_feasible &&
            current.violation < tol_feasible && sweep.curvature > cutoff &&
            sweep.stationarity < tol_stationarity
        row = (; iteration, current.cost, current.f, current.residual_inf, current.violation, Δ, σ, sweep.ER,
               sweep.curvature, sweep.stationarity)
        if is_converged
            status = :solved
            record_policy && (policy = RecursivePolicy(sweep.laws, iteration, :converged))
            push!(trace, (; row..., actual = NaN, ρ = NaN, accepted = false, state_step = 0.))
            break
        end
        step = recursive_trial(phases, sweep.laws, current, σ, sweep.ER)
        accepted, Δ_new = radius_update(step.ρ, Δ, options)
        state_step = accepted ? sqrt(sum(sum(abs2(b.x[j] - a.x[j]) for j in eachindex(a.x))
            for (a, b) in zip(points, step.points))) : 0.
        push!(trace, (; row..., step.actual, step.ρ, accepted, state_step))
        if accepted
            σ = penalty_update(σ, current.h, current.f, step.trial.f, kσ)
            record_policy && (policy = RecursivePolicy(sweep.laws, iteration, :accepted))
            points, current = step.points, step.trial
            jets = nothing
        elseif Δ <= Δ_min
            status = :trust_region_failed
            break
        end
        Δ = Δ_new
    end
    !isnothing(policy_file) && !isnothing(policy) && save_policy_to_toml(policy, policy_file)
    return status, trace, (; phases = points, current..., σ, policy, method = :recursive_hddp)
end
