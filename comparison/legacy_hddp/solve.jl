"""Run the archived single-phase sweep explicitly for regression comparisons."""
function solve_legacy(prob::ModelHDDP; record_policy = true, policy_file = nothing,
                      trust_region = (;), acceptance_rule = nothing, kwargs...)
    check_policy_destination(record_policy, policy_file)
    t = trust_region_settings(trust_region)
    t = merge(t, (; acceptance_rule = selected_rule(t, acceptance_rule)))
    status, trace, traj = solve_hddp(prob, record_policy; trust_region = t, kwargs...)
    traj.method = :legacy_hddp
    if !isnothing(policy_file) && !isnothing(traj.policy)
        save_policy_to_toml(traj, policy_file)
    end
    return status, trace, traj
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

# Compute the increment before overwriting the reference used by the next sweep.
function accept_states!(reference, candidate, delta)
    delta .= candidate .- reference
    reference .= candidate
    return nothing
end

function solve_hddp(prob, record_policy; optimality = nothing, quality = (;), kwargs...)
    criteria = isnothing(optimality) ? nothing : optimality_settings(optimality)
    # N = prob.n_stage — intervals / 制御区間数。状態は N + 1 節点。
    # traj, traj_new — reference and trial in model units / モデル単位の基準軌道と試行軌道
    # δx_all (nx × (N + 1)), δλ (nc) — accepted state changes and multiplier step
    # 採択した状態変化と乗数の更新量。nc は終端等式数、乗数は目的関数 / 残差の単位。

    # Merge keyword arguments / キーワード引数で既定値を上書き
    defaults = (;
        max_minor_iter = 300, # Iteration limit / 反復上限
        tol_optimal = 1.0e-10, # Optimality tolerance / 最適性許容値
        tol_feasible = 1.0e-10, # Feasibility tolerance / 制約許容値
        is_silent = false, # Suppress log / ログを抑制
        trust_region = (;
            Δ_ini = 1.0e-1, # Initial trust radius / 信頼領域の初期半径
            Δ_max = 1.0e+1, # Maximum radius / 最大半径
            Δ_min = 1.0e-8, # Minimum radius / 最小半径
            scaling_for_λ = 1.0e+1, # Multiplier radius scale / 乗数側の半径倍率
            acceptance_rule = :symmetric,
            ϵ1 = 1.0e-2, # Inner band / 半径拡大の判定幅 (Eq. 56)
            ϵ2 = 1.0e-1, # Outer band / 更新採択の判定幅 (Eq. 56)
            κ = 0.25, # Radius change factor / 半径の増減率 (Eq. 56)
            ϵ_svd = 1.0e-8, # Eigenvalue cutoff / 逆行列計算の固有値閾値 (Eq. 39)
            # For Trust Regions Quadratic Programming
            κ_easy = 1.0e-3, # Relative radius tolerance / 半径の相対許容差
            nearly_zero = 1.0e-15, # Absolute zero tolerance / ゼロ判定の絶対許容差
            λ_max = 1.0e+25, # Upper bound on the Hessian shift / ヘッセ行列の対角シフト上限
            max_iter = 1000 # QP iteration limit / QP 反復上限
        ),
        backward = (;
            is_silent_quadprog = true, # Suppress OSQP output / OSQP ログを抑制
            near_zero_s = 1.0e-20, # Offset added to the constraint Jacobian / 制約ヤコビ行列への加算値
            near_zero_l = 1.0e-15, # Unused legacy setting / 互換用の未使用設定
            safe_guard_param = 1.0e+3 # State feedback cap factor / 状態フィードバック上限の係数
        ),
        forward = (;
            is_saturated = true, # Cap controls / 前進計算で入力を制限
            safe_guard_param = 1.0e+3 # Control step cap factor / 制御増分上限の係数
        )
    )
    options = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

    options.max_minor_iter isa Integer && !(options.max_minor_iter isa Bool) && options.max_minor_iter >= 0 ||
        throw(ArgumentError("max_minor_iter must be a nonnegative integer"))
    trust = options.trust_region
    trust.ϵ1 < trust.ϵ2 || throw(ArgumentError("expected epsilon_1 < epsilon_2"))
    all(x -> x isa Real && !(x isa Bool) && 0 < x < Inf,
        (options.tol_optimal, options.tol_feasible, trust.Δ_ini, trust.Δ_min, trust.Δ_max,
         options.forward.safe_guard_param)) || throw(ArgumentError("invalid solver tolerance, radius or step cap"))
    limits = quality_settings(quality, options.tol_feasible,
        get(options, :tol_stationarity, sqrt(options.tol_optimal)), trust.ϵ_svd)
    # Some legacy examples explicitly start above Δ_max on their first sweep.
    trust.Δ_min <= min(trust.Δ_ini, trust.Δ_max) || throw(ArgumentError("invalid trust region bounds"))
    if !options.is_silent
        @printf("======================================================================================\n")
        @printf("               Hybrid Differential Dynamic Programming (HDDP) - v0.0.0                \n")
        @printf("======================================================================================\n")
    end

    # Initialization
    trace = MVHistory() # Iteration history / 反復履歴
    new_trajectory() = Trajectory(zeros(prob.nₓ, prob.n_stage + 1), copy(prob.u_all_guess),
                                  copy(prob.λ), copy(prob.p))
    new_costs() = CostConstraints(zeros(prob.n_stage), 0., zeros(prob.n_λ))
    traj, costs = new_trajectory(), new_costs()
    # The initial rollout has no feedback. It can write directly to the
    # nominal arrays, and replay-only runs never need trial buffers.
    local g, g_new
    try
        forward_sweep_propagate(prob, traj, nothing, trust.Δ_ini, traj, costs, options)
        finite_rollout(traj, costs) || throw(SweepFailure(:nonfinite_rollout))
        g = stage_residuals(prob.model, traj)
    catch err
        report = termination_report(:numerical_failure, numerical_reason(err), criteria,
                                    limits, NaN, NaN, nothing, false)
        traj.x_all = zeros(prob.nₓ, 0)
        return report.status, trace, set_report!(traj, report)
    end
    if options.max_minor_iter == 0
        report = legacy_report(prob, traj, costs, g, :max_iterations, :none, criteria, limits, nothing)
        return report.status, trace, set_report!(traj, report)
    end
    traj_new, costs_new = new_trajectory(), new_costs()
    # Single phase (M = 1), Eq. (13). Exclude the multiplier term from h.
    # 単相のフィルターには乗数項を含めず、等式残差の2ノルムを使う。
    entries = trust.acceptance_rule == :symmetric_filter ?
        [(sum(costs.l_cost_all) + costs.ϕ_cost, norm(costs.ψ_constr))] : nothing

    δx_all = zeros(prob.nₓ, prob.n_stage + 1) # State changes / 状態変化
    δλ = zeros(prob.n_λ) # Multiplier step / 乗数増分
    policy = ControlPolicy(prob.nᵤ, prob.nₓ, prob.n_λ, prob.n_stage)
    diffs = Differentials(
        DiffFxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_stage), # df, Dynamics / 状態遷移
        DiffLxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_stage), # dl, Stage cost / 区間費用
        Diffϕx(prob.nₓ), # dϕ, Terminal cost / 終端費用
        DiffGxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_g, prob.n_stage), # dg, Stage constraints / 区間制約
        Diffψx(prob.n_λ, prob.nₓ), # dψ, Terminal constraints / 終端制約
    )

    expected_reduction = zeros(2, prob.n_stage + 1)
    dv = DiffVxλ(prob.nₓ, prob.n_λ, prob.n_stage) # Value derivatives / 価値関数の微分

    is_updated = true # Recompute derivatives / 微分を再計算
    reason, detail = :max_iterations, :none
    metrics = nothing
    active = falses(prob.n_g, prob.n_stage)
    curvature = Ref(Inf)
    Δ_trust_region = options.trust_region.Δ_ini # Trust radius / 信頼領域半径

    attempts = 0
    accepted = 0
    elapsed_time = @elapsed for completed = 0:options.max_minor_iter
        audit_only = completed == options.max_minor_iter
        iter = completed + 1
        audit_only && !is_updated && break

        ΔJ_actual = ρ_rate = NaN
        cancelled = false
        Δ_before = Δ_trust_region
        Δ_next = shrink_radius(Δ_before, trust)
        decision = :backward_failed

        if !options.is_silent && !audit_only
            if ((iter - 1) % 10) == 0
                @printf("+--------+---------+-----------+-----------+-----------+-----------+-----------+-----+\n")
                @printf("|  iter  | update  |  cost J   |  exp. ΔJ  |  act. ΔJ  | ψ_constr  | log10(Δ)  | aux |\n")
                @printf("+--------+---------+-----------+-----------+-----------+-----------+-----------+-----+\n")
            end
        end

        # Steps 1–2. Never transfer metrics across an accepted update.
        # 最終採択時は新しい点で再評価し、履歴と保存済み制御則を変更しない。
        residual = norm(costs.ψ_constr, Inf)
        local hddp_status, ΔJ_expected
        metrics = nothing
        try
            if is_updated
                diffs = forward_sweep_diff(prob, traj, diffs, options)
                is_updated = false
            end
            curvature[] = Inf
            observations = (; active, curvature, g)
            hddp_status, expected_reduction, dv, policy, δλ = backward_sweep(
                prob, observations, traj, δx_all, diffs, Δ_trust_region,
                expected_reduction, dv, policy, δλ, options
            )
            ΔJ_expected = hddp_status == :backward_success ?
                sum(expected_reduction[1, :] + expected_reduction[2, :]) : NaN
            if hddp_status == :backward_success
                metrics = legacy_metrics(prob, traj, diffs, residual, ΔJ_expected, observations)
                finite_metrics(metrics) || throw(SweepFailure(:nonfinite_metrics))
            elseif hddp_status == :inf_nan
                throw(SweepFailure(hddp_status))
            end
        catch err
            detail = numerical_reason(err)
            audit_only || (reason = :numerical_failure)
            metrics = nothing
            break
        end
        if audit_only
            isnothing(metrics) && (detail = hddp_status)
            break
        end

        step_limit = options.forward.safe_guard_param * Δ_trust_region
        if !isnothing(metrics)
            for (key, value) in pairs(metrics)
                push!(trace, key, iter, value)
            end
        end
        if !isnothing(metrics) && stop_test(metrics, criteria, limits, options.tol_optimal)
            reason = :criteria_met
            outcome = first_order(metrics, limits) ? :converged : :criteria_met
            record_policy && record_sweep!(traj, policy, δλ, iter, outcome, step_limit, options)

            # Update Trace
            push!(trace, :update, iter, false) # Convergence check only
            push!(trace, :cost, iter, sum(costs.l_cost_all) + costs.ϕ_cost)
            push!(trace, :phase_constraint, iter, residual)
            push!(trace, :dj_exp, iter, ΔJ_expected)
            push!(trace, :dj_act, iter, NaN)
            push!(trace, :trust_region_Δ, iter, Δ_trust_region)
            record_decision!(trace, iter, trust.acceptance_rule, NaN, outcome, Δ_before, Δ_before)
            break
        end
        attempts += 1

        # Step 4: Forward-sweep and trust-region update
        if hddp_status == :backward_success

            # Preload α + γδλ. The forward sweep adds βδx at each new state.
            # α + γδλ を先に加え、前進計算で各節点の βδx を反映する。
            @tensor traj_new.u_all[i, k] = traj.u_all[i, k] + policy.α_all[i, k] + policy.γ_all[i, j, k] * δλ[j]
            try
                traj_new, costs_new = forward_sweep_propagate(prob, traj, policy, Δ_trust_region, traj_new, costs_new, options)
                finite_rollout(traj_new, costs_new) || throw(DomainError(Δ_before, "nonfinite trial"))
                g_new = stage_residuals(prob.model, traj_new)
                h = sum(costs_new.l_cost_all) + costs_new.ϕ_cost
                f = norm(costs_new.ψ_constr)
                # Subtract primal and dual terms separately / 主・双対の差を別々に計算する。
                cost = sum(costs.l_cost_all) + costs.ϕ_cost
                dual = dot(traj.λ, costs.ψ_constr)
                ΔJ_actual = (h - cost) + (dot(traj.λ + δλ, costs_new.ψ_constr) - dual)
                ρ_rate, cancelled = reduction_ratio(ΔJ_expected, ΔJ_actual, cost, dual,
                    max(norm(costs.ψ_constr), metrics.inequality_feasibility),
                    max(f, legacy_violation(prob.model, traj_new.u_all, g_new)))
                accept, Δ_next, decision = trial_decision!(ρ_rate, Δ_before, trust, entries, h, f)
                hddp_status = accept ? :forward_success : :forward_failure
            catch err
                # A partial integration cannot be compared to the reference.
                err isa Union{DomainError, Dynamics.PropagationError} || rethrow()
                hddp_status = :forward_failure
                decision = :forward_failed
            end
        end

        # A rejected forward trial at the radius floor is still a measured trial.
        # 最小半径で棄却した場合も試行結果を残す。後退計算の失敗には比がない。
        at_floor = hddp_status != :forward_success && Δ_before <= trust.Δ_min
        if at_floor && decision == :backward_failed
            reason, detail = :trust_region_failed, hddp_status
            @warn "Trust region radius is too small (Δ_trust_region = " * string(Δ_trust_region) * ")"
            break
        end

        # Step 5: Accept (or reject) and update reference trajectory, draw graphics
        if hddp_status == :forward_success
            # Capture the operating point before acceptance overwrites it.
            record_policy && record_sweep!(traj, policy, δλ, iter, :accepted, step_limit, options)

            accept_states!(traj.x_all, traj_new.x_all, δx_all)
            accepted += 1
            push!(trace, :state_step, iter, norm(δx_all))
            traj.u_all .= traj_new.u_all
            g = g_new
            costs.l_cost_all .= costs_new.l_cost_all
            costs.ϕ_cost = costs_new.ϕ_cost
            costs.ψ_constr .= costs_new.ψ_constr
            traj.λ .+= δλ
            is_updated = true

        end
        Δ_trust_region = Δ_next

        updated = hddp_status == :forward_success
        cost = sum(costs.l_cost_all) + costs.ϕ_cost
        residual = norm(costs.ψ_constr, Inf)
        if !options.is_silent
            @printf("| %6d | %s | %+.2e | %+.2e | %+.2e | %+.2e | %+.2e | %s |\n",
                    iter, updated ? "UPDATED" : "Oops...", cost, ΔJ_expected, ΔJ_actual,
                    residual, log10(Δ_trust_region), string(hddp_status)[1:3])
        end
        push!(trace, :update, iter, updated)
        push!(trace, :cost, iter, cost)
        push!(trace, :phase_constraint, iter, residual)
        push!(trace, :dj_exp, iter, ΔJ_expected)
        push!(trace, :dj_act, iter, ΔJ_actual)
        push!(trace, :trust_region_Δ, iter, Δ_trust_region)
        record_decision!(trace, iter, trust.acceptance_rule, ρ_rate, decision, Δ_before, Δ_next, cancelled)
        if at_floor
            reason, detail = :trust_region_failed, decision
            break
        end
        if iter == options.max_minor_iter && decision == :backward_failed
            reason, detail = :numerical_failure, hddp_status
        end
    end
    report = legacy_report(prob, traj, costs, g, reason, detail, criteria, limits, metrics)
    set_report!(traj, report)

    # Print Final Results
    if !options.is_silent
        (minutes, seconds) = fldmod(elapsed_time, 60)
        (hours, minutes) = fldmod(minutes, 60)

        @printf("======================================================================================\n")
        @printf("* HDDP Results\n")
        @printf("- Status: %s (stop=%s, quality=%s)\n", report.status, reason, report.quality)
        @printf("- Iterations: %6d\n", attempts)
        @printf("- Accepted updates: %6d\n", accepted)
        @printf("- Objective value: %12.7e\n", sum(costs.l_cost_all) + costs.ϕ_cost)
        @printf("- Phase constraint norm: %12.7e\n", norm(costs.ψ_constr, Inf))
        if haskey(trace, :dj_exp)
            @printf("- Expected cost reduction: %12.7e\n", last(trace, :dj_exp)[2])
        end
        @printf("- Elapsed time (HH:MM:ss): %02d:%02d:%06.3f\n", hours, minutes, seconds)
        @printf("======================================================================================\n")
    end

    return report.status, trace, traj
end
