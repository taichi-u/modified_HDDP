# Fixed-parameter model adapter / 固定パラメータの単相モデル用変換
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
    # w is empty, so δλ = Aλ and the single-phase policy is lossless.
    # 静的変数が空のため、δλ = Aλ。従来形式で全係数を保持できる。
    law = only(policy.phases)
    ref = law.ref
    return PolicySnapshot(law.α, law.β, law.γ, copy(ref.x), copy(ref.u), copy(ref.λ),
        law.Aλ, copy(p), policy.iteration, :hddp, policy.outcome, :forward, :native, law.max_step, true, 0.)
end

# Numerical presets only. All models share the same backward and forward sweeps.
# 変数の単位に合わせた既定値。前進・後退計算は全モデルで共通。
function single_defaults(p)
    if p.model isa TwoBodyProblem && uses_throttle(p.model)
        # u = [τ; d] (4), λ = [λr; λv] (6) / 推力率・方向と終端位置・速度の乗数
        return (; u_scale = [0.1, 1., 1., 1.], λ_scale = [fill(1e4, 3); fill(10., 3)],
                trust = (; Δ_ini = 0.2, ϵ2 = 0.5), solver = (; σ = 1e5, tol_stationarity = 1e-10))
    end
    return (; u_scale = ones(p.nᵤ), λ_scale = ones(p.n_λ), trust = (; Δ_ini = 0.1), solver = (;))
end

# TOML names and pre-unification keywords / TOML 表記および旧キーワードの変換
const SINGLE_KEYS = (; sigma = :σ, k_sigma = :kσ, eta1 = :η1, eta2 = :η2,
                     tol_stationarity = :tol_stationarity, safeguards = :safeguards,
                     use_filter = :use_filter, scaling = :scaling)

function single_options(prob, recursive, trust_region, forward, backward, explicit)
    all(t -> t isa NamedTuple, (recursive, forward, backward)) ||
        throw(ArgumentError("expected named solver options"))
    all(k -> haskey(SINGLE_KEYS, k) || k in (:u_scale, :lambda_scale), keys(recursive)) ||
        throw(ArgumentError("unknown recursive option"))
    all(k -> k in (:safe_guard_param, :is_saturated), keys(forward)) &&
        all(==(:safe_guard_param), keys(backward)) && get(forward, :is_saturated, true) isa Bool ||
        throw(ArgumentError("unsupported single-phase sweep option"))
    defaults = single_defaults(prob)
    t = trust_region_settings(trust_region)
    u_scale = get(recursive, :u_scale, defaults.u_scale)
    λ_scale = get(recursive, :lambda_scale, defaults.λ_scale)
    if haskey(t, :scaling_for_λ)
        haskey(recursive, :lambda_scale) && throw(ArgumentError("duplicate multiplier scale"))
        t.scaling_for_λ isa Real && !(t.scaling_for_λ isa Bool) && 0 < t.scaling_for_λ < Inf ||
            throw(ArgumentError("scaling_for_λ must be positive and finite"))
        λ_scale = fill(t.scaling_for_λ, prob.n_λ)
        t = Base.structdiff(t, (; scaling_for_λ = nothing))
    end
    for (key, value) in pairs(defaults.trust)
        if !haskey(t, key) && !haskey(explicit, key)
            t = merge(t, (; key => value))
        end
    end
    settings = (; (SINGLE_KEYS[k] => v for (k, v) in pairs(recursive) if haskey(SINGLE_KEYS, k))...)
    if haskey(settings, :scaling)
        settings.scaling isa Union{Symbol, AbstractString} || throw(ArgumentError("invalid scaling"))
        settings = merge(settings, (; scaling = Symbol(settings.scaling)))
    end
    for (table, key) in ((backward, :η1), (forward, :η2))
        haskey(table, :safe_guard_param) || continue
        haskey(settings, key) && throw(ArgumentError("duplicate step safeguard $key"))
        get(settings, :safeguards, true) === true || throw(ArgumentError("conflicting safeguards"))
        settings = merge(settings, (; safeguards = true, key => table.safe_guard_param))
    end
    for (key, value) in pairs(settings)
        haskey(explicit, key) && explicit[key] != value &&
            throw(ArgumentError("conflicting recursive option $key"))
    end
    phase = HDDPPhase(prob; u_scale, λ_scale)
    return phase, merge(defaults.solver, settings, explicit, (; trust_region = t))
end

function single_trajectory(prob, result)
    if isempty(result.phases)
        # No propagated state exists / 初期伝播失敗を架空の軌道にしない
        traj = Trajectory(zeros(prob.nₓ, 0), copy(prob.u_all_guess), copy(prob.λ), copy(prob.p))
    else
        z = only(result.phases)
        traj = Trajectory(z.x, z.u, z.λ, copy(prob.p))
    end
    traj.method = result.method
    set_report!(traj, result)
    isnothing(result.policy) || (traj.policy = single_policy(result.policy, prob.p))
    return traj
end
