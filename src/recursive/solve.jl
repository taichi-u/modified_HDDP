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

function recursive_metrics(phases, points)
    # h = J_raw/M, f = ||[ψ₁; …; ψ_M]||₂/M (58). Track inequalities separately.
    # h は平均費用、f は連結残差の二乗和平方根を相数で割った値。区間違反は別集計。
    cost, dual, violation = 0., 0., 0.
    residual = Float64[]
    M = length(points)
    for (i, p) in enumerate(phases)
        z = points[i]
        violation = max(violation, box_violation(z.u, p.u_lower, p.u_upper),
                        box_violation(z.w, p.w_lower, p.w_upper))
        for k in phase_order(p)
            args = (z.x[:, inlet(p, k)], z.u[:, k], z.w, k)
            cost += p.stage_cost(args...)
            g = p.inequalities(args...)
            all(isfinite, g) || throw(DomainError(k, "nonfinite stage constraint"))
            violation = max(violation, maximum(g; init = 0.))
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
    phases = recursive_rollout(prob.phases, policy.phases, policy.cyclic_boundary)
    return (; phases, recursive_metrics(prob.phases, phases)...)
end

function penalty_update(σ, h, f, f_new, kσ)
    # Step 6 uses the old h, f before Step 7 / 基準点の値を使い、採択後にだけ更新
    f_new > f || return σ
    target = iszero(f) ? (h > 0 ? Inf : 0.) : 0.5 * h / f^2
    return clamp(target, σ, kσ * σ)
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

"""
    solve(prob::RecursiveHDDP; σ=1., Δ_ini=1., tol_optimal=1e-10, tol_feasible=1e-9, ...)

Solve a single- or multi-phase problem by Eqs. (13)–(58). Returns
(status, trace, result). Each trace row describes the reference BEFORE the
trial. result.phases contains chronological x, u and local w, λ. A recorded
policy is evaluated at its own reference, including on an iteration limit.
Use optimality = path or a named tuple to select stop tests. The independent
quality table controls classification of the returned point. Inspect
result.termination_reason, result.quality and result.optimality separately.
The paper closure lags boundary feedback. Set cyclic_boundary = :coupled to
carry first-phase parameters. Optional variants use scaling = :hessian or
:affine or safeguards = true. Select acceptance_rule = :symmetric (default),
:symmetric_filter or :one_sided. A trust_region table or TOML path also works.
use_filter = true is the compatibility spelling for :symmetric_filter.
"""
function solve(prob::RecursiveHDDP; σ = 1., kσ = 1.1, trust_region = (;), acceptance_rule = nothing,
               Δ_ini = nothing, Δ_min = nothing, Δ_max = nothing, ϵ1 = nothing, ϵ2 = nothing,
               κ = nothing, cutoff = nothing, active_tol = 1e-12,
               tol_optimal = 1e-10, tol_feasible = 1e-9, tol_stationarity = sqrt(tol_optimal),
               cyclic_boundary = :paper, optimality = nothing, quality = (;), scaling = :fixed,
               safeguards::Bool = false, η1 = 10., η2 = 1000., use_filter = nothing,
               max_minor_iter::Integer = 500, record_policy::Bool = true, policy_file = nothing)
    check_policy_destination(record_policy, policy_file)
    t = trust_region_settings(trust_region)
    all(k -> k in TRUST_KEYS, keys(t)) || throw(ArgumentError("unsupported recursive trust_region key"))
    acceptance_rule = selected_rule(t, acceptance_rule, use_filter)
    Δ_ini = trust_option(t, :Δ_ini, Δ_ini, 1.)
    Δ_min = trust_option(t, :Δ_min, Δ_min, 1e-12)
    Δ_max = trust_option(t, :Δ_max, Δ_max, 1e6)
    ϵ1 = trust_option(t, :ϵ1, ϵ1, 0.01)
    ϵ2 = trust_option(t, :ϵ2, ϵ2, 0.1)
    κ = trust_option(t, :κ, κ, 0.25)
    cutoff = trust_option(t, :ϵ_svd, cutoff, 1e-13)
    cyclic_boundary in (:paper, "paper", :coupled, "coupled") ||
        throw(ArgumentError("cyclic_boundary must be paper or coupled"))
    cyclic_boundary = Symbol(cyclic_boundary)
    criteria = isnothing(optimality) ? nothing : optimality_settings(optimality)
    scaling in (:fixed, :hessian, :affine) || throw(ArgumentError("unknown scaling"))
    previous = changes = nothing
    all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0,
        (tol_optimal, tol_feasible, tol_stationarity, Δ_min, Δ_ini, Δ_max, active_tol, kσ, η1, η2)) &&
        all(x -> x isa Real && !(x isa Bool) && isfinite(x), (ϵ1, ϵ2, κ, cutoff)) &&
        0 <= cutoff && 0 <= ϵ1 < ϵ2 < 1 && 0 < κ < 1 && Δ_min <= Δ_ini <= Δ_max &&
        0 < σ < Inf && kσ > 1 && max_minor_iter >= 0 && !(max_minor_iter isa Bool) ||
        throw(ArgumentError("invalid recursive HDDP options"))
    options = (; acceptance_rule, Δ_min, Δ_max, ϵ1, ϵ2, κ, cutoff, active_tol, scaling, safeguards, η1, η2, κ_easy = 1e-10,
               max_iter = 150, λ_max = 1e25)
    limits = quality_settings(quality, tol_feasible, tol_stationarity, cutoff)
    trace = NamedTuple[]
    phases = prob.phases
    points = PhasePoint[]
    current = try
        points = recursive_rollout(phases)
        recursive_metrics(phases, points)
    catch err
        detail = numerical_reason(err)
        report = termination_report(:numerical_failure, detail, criteria, limits, NaN, NaN, nothing, false)
        return report.status, trace, (; phases = points, cost = NaN, dual = NaN, residual = Float64[],
            residual_inf = NaN, h = NaN, f = NaN, violation = NaN, σ, policy = nothing,
            method = :recursive_hddp, cyclic_boundary, acceptance_rule, report...)
    end
    entries = acceptance_rule == :symmetric_filter ? [(current.h, current.f)] : nothing
    Δ = float(Δ_ini)
    reason, detail = :max_iterations, :none
    policy = jets = metrics = nothing
    applicable = false
    # After a last accepted step, measure the returned point once without a trial.
    # 最終採択後は評価のみ。反復数・制御則・半径・ペナルティを変えない。
    for completed in 0:max_minor_iter
        audit_only = completed == max_minor_iter
        iteration = completed + 1
        audit_only && (isempty(trace) || !last(trace).accepted) && break
        local sweep
        try
            isnothing(jets) && (jets = expand_trajectory(phases, points, σ, cyclic_boundary))
            sweep = recursive_sweep(phases, points, jets, Δ, options, previous, changes)
            metrics = optimality_metrics(phases, points, current, jets, sweep)
            finite_metrics(metrics) || throw(SweepFailure(:nonfinite_metrics))
        catch err
            detail = numerical_reason(err)
            audit_only || (reason = :numerical_failure)
            metrics = nothing
            break
        end
        applicable = first_order(metrics, limits) && local_curvature_applicable(jets, limits)
        audit_only && break
        # Keep the additional paper sweep guards in the default test.
        # 既定判定では原論文の局所曲率と後退計算の停留性も検査する。
        stop = stop_test(metrics, criteria, limits, tol_optimal) &&
            (!isnothing(criteria) || (sweep.curvature > limits.minimum_reduced_eigenvalue &&
                                      sweep.stationarity <= limits.stationarity))
        row = (; iteration, acceptance_rule, current.cost, current.h, current.f, current.residual_inf, current.violation, Δ, σ, sweep.ER,
               sweep.curvature, sweep_stationarity = sweep.stationarity, metrics...,
               lagged = !isnothing(previous))
        if stop
            reason = :criteria_met
            outcome = first_order(metrics, limits) ? :converged : :criteria_met
            record_policy && (policy = RecursivePolicy(sweep.laws, iteration, outcome, cyclic_boundary))
            push!(trace, (; row..., actual = NaN, ρ = NaN, cancelled = false, accepted = false,
                            decision = outcome, Δ_next = Δ, trial_h = NaN, trial_f = NaN, state_step = 0.))
            break
        end
        step = recursive_trial(phases, sweep.laws, current, σ, sweep.ER, cyclic_boundary)
        trial_h, trial_f = isnothing(step.trial) ? (NaN, NaN) : (step.trial.h, step.trial.f)
        accepted, Δ_new, decision = isnothing(step.trial) ?
            (false, shrink_radius(Δ, options), :forward_failed) :
            trial_decision!(step.ρ, Δ, options, entries, trial_h, trial_f)
        state_step = accepted ? sqrt(sum(sum(abs2(b.x[j] - a.x[j]) for j in eachindex(a.x))
            for (a, b) in zip(points, step.points))) : 0.
        push!(trace, (; row..., step.actual, step.ρ, step.cancelled, accepted, decision, Δ_next = Δ_new,
                        trial_h, trial_f, state_step))
        if accepted
            σ = penalty_update(σ, current.h, current.f, step.trial.f, kσ)
            record_policy && (policy = RecursivePolicy(sweep.laws, iteration, :accepted, cyclic_boundary))
            safeguards && (changes = [b.x - a.x for (a, b) in zip(points, step.points)])
            previous = sweep.closing
            points, current = step.points, step.trial
            jets = nothing
        elseif Δ <= Δ_min
            reason, detail = :trust_region_failed, decision
            break
        end
        Δ = Δ_new
    end
    !isnothing(policy_file) && !isnothing(policy) && save_policy_to_toml(policy, policy_file)
    report = termination_report(reason, detail, criteria, limits, current.residual_inf,
                                current.violation, metrics, applicable)
    return report.status, trace, (; phases = points, current..., σ, policy, method = :recursive_hddp,
                                  cyclic_boundary, acceptance_rule, report...)
end
