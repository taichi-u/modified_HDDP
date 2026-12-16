# Fixed-duration, four-input adapter / 飛行時間固定・4 入力用の既存 API との接続
# Recursive rows are before a trial. MVHistory reports the returned iterate.
# 再帰側は更新前を記録し、既存の履歴では採択後の費用・残差を返す。
function single_history(rows, result)
    trace = MVHistory()
    for (i, row) in enumerate(rows)
        next = i == length(rows) ? result : rows[i + 1]
        point = row.accepted ? next : row
        push!(trace, :update, i, row.accepted)
        push!(trace, :cost, i, point.cost)
        push!(trace, :phase_constraint, i, point.residual_inf)
        push!(trace, :dj_exp, i, row.ER)
        push!(trace, :dj_act, i, row.actual)
        push!(trace, :trust_region_Δ, i, row.Δ)
        push!(trace, :penalty, i, row.σ)
        record_decision!(trace, i, row.acceptance_rule, row.ρ, row.decision, row.Δ, row.Δ_next, row.cancelled)
        for key in OPTIMALITY_KEYS
            push!(trace, key, i, getproperty(row, key))
        end
        push!(trace, :sweep_stationarity, i, row.sweep_stationarity)
        push!(trace, :curvature, i, row.curvature)
        row.accepted && push!(trace, :state_step, i, row.state_step)
    end
    return trace
end

function single_policy(policy, p)
    # w is empty, so δλ = Aλ and the v1 native policy is lossless.
    # 静的変数が空のため、δλ = Aλ。従来形式で全係数を保持できる。
    law = only(policy.phases)
    ref = law.ref
    return PolicySnapshot(law.α, law.β, law.γ, copy(ref.x), copy(ref.u), copy(ref.λ),
        law.Aλ, copy(p), policy.iteration, :hddp, policy.outcome, :forward, :native, law.max_step, true, 0.)
end

"""Recursive HDDP with per-coordinate scales for the MSJL position/velocity rendezvous."""
function solve_native(prob, record_policy; recursive = (;), trust_region = (;), on_iteration = nothing,
                      max_minor_iter = 300, tol_optimal = 1e-10, tol_feasible = 1e-10,
                      optimality = nothing, quality = (;), is_silent = false, forward = (;), backward = (;))
    recursive isa NamedTuple && trust_region isa NamedTuple && forward isa NamedTuple &&
        backward isa NamedTuple || throw(ArgumentError("expected named solver options"))
    max_minor_iter isa Integer || throw(ArgumentError("invalid max_minor_iter"))
    isempty(backward) && all(==(:is_saturated), keys(forward)) ||
        throw(ArgumentError("recursive HDDP uses native bounds and its own active set"))
    all(k -> k in (:u_scale, :lambda_scale, :sigma, :k_sigma, :tol_stationarity,
                   :safeguards, :eta1, :eta2, :use_filter, :scaling), keys(recursive)) ||
        throw(ArgumentError("unknown recursive option"))
    # u = [τ; d] (4), λ = [λr; λv] (6), model units per scaled increment.
    # 推力率・方向と終端位置・速度の乗数。無次元増分 1 に対応するモデル量。
    scales = get(recursive, :u_scale, [0.1, 1., 1., 1.])
    multipliers = get(recursive, :lambda_scale, [fill(1e4, 3); fill(10., 3)])
    r = RecursiveHDDP(prob; u_scale = scales, λ_scale = multipliers)
    t = merge((; Δ_ini = 0.2, ϵ2 = 0.5), trust_region)
    scaling = get(recursive, :scaling, :fixed)
    scaling isa Union{Symbol, String} || throw(ArgumentError("invalid scaling"))
    status, rows, result = solve(r; optimality, quality, record_policy, max_minor_iter, tol_optimal, tol_feasible,
        tol_stationarity = get(recursive, :tol_stationarity, 1e-10),
        scaling = Symbol(scaling), safeguards = get(recursive, :safeguards, false),
        η1 = get(recursive, :eta1, 10.), η2 = get(recursive, :eta2, 1000.),
        use_filter = get(recursive, :use_filter, nothing),
        σ = get(recursive, :sigma, 1e5), kσ = get(recursive, :k_sigma, 1.1),
        trust_region = t, on_iteration)
    if isempty(result.phases)
        # No propagated state exists / 初期伝播失敗を架空の軌道にしない
        traj = Trajectory(zeros(prob.nₓ, 0), copy(prob.u_all_guess), copy(prob.λ), copy(prob.p))
    else
        z = only(result.phases)
        traj = Trajectory(z.x, z.u, z.λ, copy(prob.p))
    end
    set_report!(traj, result)
    isnothing(result.policy) || (traj.policy = single_policy(result.policy, prob.p))
    is_silent || @printf("HDDP %s, sweeps %d, ‖ψ‖∞ %.3e\n", status, length(rows), result.residual_inf)
    return status, single_history(rows, result), traj
end
