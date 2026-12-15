module HybridDifferentialDynamicProgramming
using ValueHistories
using ForwardDiff
using Printf
using OSQP
using TensorOperations
using Dates
using TOML
using NamedTupleTools

export HDDP
export solve, cartesian_thrust, throttle_controls
export dynamics_func, dynamics_func_diff
export stage_cost_func, stage_cost_func_diff
export phase_cost_func, phase_cost_func_diff
export stage_constraint_func, stage_constraint_func_diff
export phase_constraint_func, phase_constraint_func_diff

abstract type HDDPModel end

include("dynamics/Dynamics.jl")
include("dynamics/propagation.jl")
include("util/util_diff.jl")
include("util/util_type.jl")
include("util/util_io.jl")
include("forward_sweep.jl")
include("backward_sweep.jl")
include("trustregion_quadprog.jl")
include("acceptance.jl")
include("model/model_lqr.jl")
include("model/model_double_integrator.jl")
include("model/model_twobody.jl")
include("model/model_twobody_sundman.jl")
include("model/model_destiny_spiral.jl")
include("model/low_thrust.jl")
include("util/thrust_history.jl")
include("util/policy.jl")

initial_controls(model, x0, controls, λ) = controls

function initial_controls(::Union{LQR, DoubleIntegrator}, x0, controls, λ)
    length(x0) == length(λ) == 2 && size(controls, 1) == 1 && size(controls, 2) > 0 ||
        throw(DimensionMismatch("expected two states, one control per interval and two multipliers"))
    all(isfinite, x0) && all(isfinite, controls) && all(isfinite, λ) ||
        throw(ArgumentError("initial state, controls and multipliers must be finite"))
    return controls
end

"""
# Hybrid Differential Dynamic Programming

# Arguments
- `nₓ` : Dimension of the state vector
- `nᵤ` : Dimension of the control vector
- `nₚ` : Dimension of the static parameter vector
- `n_g` : Number of stage constraints
- `n_λ` : Number of phase constraints
- `n_stage` : Number of stages
- `m_phase` : Number of phases
- `x0` : Initial state
- `u_all_guess` : Initial guess of control inputs
- `λ` : Lagrange multiplier
- `p` : Static parameters
"""
struct HDDP
    # Fields
    model # Model of the problem
    nₓ::Integer # State dimension / 状態次元
    nᵤ::Integer # Control dimension / 制御次元
    nₚ::Integer # Static parameter count / 静的パラメータ数
    n_g::Integer # Stage inequalities / 区間ごとの不等式数
    n_λ::Integer # Terminal equalities / 終端等式数
    n_stage::Integer # Intervals / 区間数
    m_phase::Integer # Phases / フェーズ数
    x0::Array{Float64, 1} # Initial state / 初期状態
    u_all_guess::Array{Float64, 2} # Initial controls / 初期制御履歴
    λ::Array{Float64, 1} # Terminal multipliers / 終端乗数
    p::Array{Float64, 1} # Static parameters / 静的パラメータ

    # Constructor of the Struct
    function HDDP(model::T, iniguess) where {T<:HDDPModel}
        length(iniguess["phase"]) == 1 || throw(ArgumentError("HDDP requires exactly one phase"))
        # Getting Initial Guess Data
        x0_ = iniguess["phase"][1]["state_node"]
        u_all_guess_ = reduce(hcat, iniguess["phase"][1]["control_fwd"])'
        λ_ = iniguess["phase"][1]["lagrange_multiplier"]
        p_ = iniguess["phase"][1]["static_param"]
        u_all_guess_ = initial_controls(model, x0_, u_all_guess_, λ_)
        all(isfinite, p_) || throw(ArgumentError("static parameters must be finite"))

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0_)
        nᵤ_ = size(u_all_guess_, 1)
        nₚ_ = length(p_)
        n_λ_ = length(λ_)
        n_stage_ = size(u_all_guess_, 2)

        # Substitute the value to the fields
        new(
            model,
            nₓ_,
            nᵤ_,
            nₚ_,
            model.num_stage_constraints, # n_g
            model.num_phase_constraints, # n_λ
            n_stage_,
            length(iniguess["phase"]),            #= m_phase_ =#
            x0_,
            u_all_guess_,
            λ_,
            p_,)
    end
end

# Compute the increment before overwriting the reference used by the next sweep.
function accept_states!(reference, candidate, delta)
    delta .= candidate .- reference
    reference .= candidate
    return nothing
end

"""
Solve Hybrid Differential Dynamic Programming (HDDP) problem.

# Arguments
- `prob`: HDDP definition

# Keyword Arguments
- `throttle_step`: only `"hddp"` is accepted. Four-input TwoBodyProblem uses
  the recursive sweep. See `solve_native` for its trust region and scaling defaults.
- `record_policy`: attach the last accepted or converged HDDP sweep (default true).
- `policy_file`: optional new TOML path. Written if a policy is available.
- `max_minor_iter`: maximum minor iterations (default value is 300)
- `tol_optimal` : Tolerance of optimality (default value is 1.0e-10)
- `tol_feasible` : Tolerance of feasibility (default value is 1.0e-10)
- `is_silent`: Silent mode (default value is false)
- `trust_region.acceptance_rule`: symmetric (default), symmetric_filter, or one_sided.
  Accepts a TOML table or path via `trust_region`. The direct keyword `acceptance_rule` also works.
- `trust_region.Δ_ini` : Initial value of trust region radius (default value is 1.0e-1)
- `trust_region.Δ_max` : Maximum value of trust region radius (default value is 1.0e+1)
- `trust_region.Δ_min` : Minimum value of trust region radius (default value is 1.0e-8)
- `trust_region.scaling_for_λ` : Scaling parameter of trust-region radius for λ (default value is 1.0e+1)
- `trust_region.ϵ1` : Tolerance of trust region (p.34, Eq.(56) of HDDP paper) (default value is 1.0e-2)
- `trust_region.ϵ2` : Tolerance of trust region (p.34, Eq.(56) of HDDP paper) (default value is 1.0e-1)
- `trust_region.κ` : Trust region parameter (p.34, Eq.(56) of HDDP paper) (default value is 0.25)
- `trust_region.ϵ_svd` : Tolerance to compute inverse in trust region computation (p.26, Eq.(39) of HDDP paper) (default value is 1.0e-8)
- `trust_region.κ_easy` : Value for termination, κ_easy∈(0,1) (default value is 1.0e-3)
- `trust_region.λ₁⁺` : legacy keyword, ignored by the spectral solver
- `trust_region.nearly_zero` : Value to consider as zero (default value is 1.0e-15)
- `trust_region.λ_max` : Upper bound on the Hessian shift / ヘッセ行列の対角シフト上限 (default value is 1.0e+25)
- `trust_region.max_iter` : maximum iterations (default value is 1000)
- `backward.is_silent_quadprog` : Suppress OSQP output / OSQP ログを抑制 (default value is true)
- `backward.near_zero_s` : Offset added to the constraint Jacobian / 制約ヤコビ行列への加算値 (default value is 1.0e-20)
- `backward.near_zero_l` : Unused legacy setting / 互換用の未使用設定 (default value is 1.0e-15)
- `backward.safe_guard_param` : State feedback cap factor / 状態フィードバック上限の係数 (default value is 1.0e+3)
- `forward.safe_guard_param` : Control step cap factor / 制御増分上限の係数 (default value is 1.0e+3)

# Return
- `hddp_status`: `:optimal`, `:first_order_converged`, `:feasible`, `:criteria_met`,
  `:max_iterations`, `:trust_region_failed` or `:numerical_failure`. Use
  `is_converged(status)` for a first-order or stronger termination. The trajectory
  also records the stopping reason and the quality of the returned point separately.
- `trace`: `:phase_constraint` is the infinity norm, `:update` marks accepted steps,
  and `:state_step` records the Frobenius norm of each accepted state change.
- `Trajectory`: HDDP results including
    - `x_all`: State trajectory
    - `u_all`: Control on trajectory
    - `λ`: Lagrange multiplier
    - `p`: Static parameters
    - `policy`: Coefficients and their reference, including the step limit.

"""
function solve(prob::HDDP; record_policy::Bool = true, policy_file = nothing,
               throttle_step = :hddp, trust_region = (;), acceptance_rule = nothing, kwargs...)
    throttle_step in (:hddp, "hddp") || throw(ArgumentError("only throttle_step = hddp is supported"))
    any(k -> k in (:dynamics, :propagation), keys(kwargs)) &&
        throw(ArgumentError("set propagation on TwoBodyProblem(; dynamics_settings(path)...) before solving"))
    any(k -> k in (:method, :algorithm, :solver), keys(kwargs)) &&
        throw(ArgumentError("solve(HDDP) only runs HDDP"))
    check_policy_destination(record_policy, policy_file)
    native = prob.model isa TwoBodyProblem && uses_throttle(prob.model)
    !native && haskey(kwargs, :recursive) &&
        throw(ArgumentError("use RecursiveHDDP(prob) to specify recursion scales for this model"))
    run = native ? solve_native : solve_hddp
    t = trust_region_settings(trust_region)
    if !isnothing(acceptance_rule)
        t = merge(t, (; acceptance_rule = selected_rule(t, acceptance_rule)))
    end
    status, trace, traj = run(prob, record_policy; trust_region = t, kwargs...)
    if !isnothing(policy_file) && !isnothing(traj.policy)
        save_policy_to_toml(traj, policy_file)
    end
    return status, trace, traj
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
                ΔJ_actual = h + (traj.λ + δλ)' * costs_new.ψ_constr - sum(costs.l_cost_all) -
                    costs.ϕ_cost - traj.λ' * costs.ψ_constr
                ρ_rate = ΔJ_actual / ΔJ_expected
                f = isnothing(entries) ? NaN : norm(costs_new.ψ_constr)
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
        record_decision!(trace, iter, trust.acceptance_rule, ρ_rate, decision, Δ_before, Δ_next)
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

include("util/msjl.jl")
const LinearModel = Union{LQR, DoubleIntegrator}
include("recursive/problem.jl")
include("recursive/expansion.jl")
include("recursive/twobody.jl")
include("recursive/optimality.jl")
include("recursive/termination.jl")
include("recursive/variants.jl")
include("recursive/cycle.jl")
include("recursive/minimize.jl")
include("recursive/gains.jl")
include("recursive/policy.jl")
include("recursive/solve.jl")
include("recursive/single.jl")

end # module HybridDifferentialDynamicProgramming
