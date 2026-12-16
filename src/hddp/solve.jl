function penalty_update(σ, h, f, f_new, kσ)
    # Step 6 uses the old h, f before Step 7 / 基準点の値を使い、採択後にだけ更新
    f_new > f || return σ
    target = iszero(f) ? (h > 0 ? Inf : 0.) : 0.5 * h / f^2
    return clamp(target, σ, kσ * σ)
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
Pass workspace = HDDPWorkspace(storage = :recompute) to regenerate interval
derivatives on demand. The default :store keeps them across rejected steps.
An optional on_iteration callback receives scalar progress after each decision.
"""
function solve(prob::RecursiveHDDP; σ = 1., kσ = 1.1, trust_region = (;), acceptance_rule = nothing,
               Δ_ini = nothing, Δ_min = nothing, Δ_max = nothing, ϵ1 = nothing, ϵ2 = nothing,
               κ = nothing, cutoff = nothing, active_tol = 1e-12,
               tol_optimal = 1e-10, tol_feasible = 1e-9, tol_stationarity = nothing,
               cyclic_boundary = :paper, optimality = nothing, quality = (;), scaling = :fixed,
               safeguards::Bool = false, η1 = 10., η2 = 1000., use_filter = nothing,
               max_minor_iter::Integer = 500, record_policy::Bool = true, policy_file = nothing,
               workspace::HDDPWorkspace = HDDPWorkspace(), on_iteration = nothing)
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
    κ_easy = get(t, :κ_easy, 1e-10)
    max_iter = get(t, :max_iter, 150)
    λ_max = get(t, :λ_max, 1e25)
    cyclic_boundary in (:paper, "paper", :coupled, "coupled") ||
        throw(ArgumentError("cyclic_boundary must be paper or coupled"))
    cyclic_boundary = Symbol(cyclic_boundary)
    criteria = isnothing(optimality) ? nothing : optimality_settings(optimality)
    scaling in (:fixed, :hessian, :affine) || throw(ArgumentError("unknown scaling"))
    tol_optimal isa Real && !(tol_optimal isa Bool) && 0 < tol_optimal < Inf ||
        throw(ArgumentError("tol_optimal must be positive and finite"))
    isnothing(tol_stationarity) && (tol_stationarity = sqrt(tol_optimal))
    previous = changes = nothing
    all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0,
        (tol_feasible, tol_stationarity, Δ_min, Δ_ini, Δ_max, active_tol, kσ, η1, η2)) &&
        all(x -> x isa Real && !(x isa Bool) && isfinite(x), (ϵ1, ϵ2, κ, cutoff, κ_easy, λ_max, σ)) &&
        0 < κ_easy < 1 && λ_max >= 0 && max_iter isa Integer && !(max_iter isa Bool) && max_iter >= 0 &&
        0 <= cutoff && 0 <= ϵ1 < ϵ2 < 1 && 0 < κ < 1 && Δ_min <= Δ_ini <= Δ_max &&
        0 < σ < Inf && kσ > 1 && max_minor_iter >= 0 && !(max_minor_iter isa Bool) ||
        throw(ArgumentError("invalid recursive HDDP options"))
    options = (; acceptance_rule, Δ_min, Δ_max, ϵ1, ϵ2, κ, cutoff, active_tol, scaling,
               safeguards, η1, η2, κ_easy, max_iter, λ_max)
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
            isnothing(jets) && (jets = expand_trajectory(phases, points, σ, cyclic_boundary, workspace))
            sweep = recursive_sweep(phases, points, jets, Δ, options, previous, changes)
            metrics = optimality_metrics(phases, points, current, jets, sweep)
            finite_metrics(metrics) || throw(SweepFailure(:nonfinite_metrics))
        catch err
            detail = numerical_reason(err)
            if !audit_only
                reason = detail == :max_lambda && Δ <= Δ_min ? :trust_region_failed : :numerical_failure
            end
            metrics = nothing
            break
        end
        applicable = first_order(metrics, limits) &&
            local_curvature_applicable(jets, limits, current.max_stage_constraint)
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
            isnothing(on_iteration) || on_iteration((; iteration, current.cost, current.residual_inf, accepted = false))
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
        if !isnothing(on_iteration)
            point = accepted ? step.trial : current
            on_iteration((; iteration, point.cost, point.residual_inf, accepted))
        end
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
