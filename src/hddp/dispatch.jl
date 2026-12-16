"""
Solve Hybrid Differential Dynamic Programming (HDDP) problem.

# Arguments
- `prob`: HDDP definition

# Keyword Arguments
- `throttle_step`: only `"hddp"` is accepted. Four-input TwoBodyProblem uses
  the recursive sweep. See `solve_native` for its trust region and scaling defaults.
- `record_policy`: attach the last accepted or converged HDDP sweep (default true).
- `on_iteration`: optional callback receiving `(; iteration, cost, residual_inf, accepted)`
  after each recorded decision. Metrics refer to the current point after acceptance.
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
