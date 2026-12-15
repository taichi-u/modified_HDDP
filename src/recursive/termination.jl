"""True for first-order or locally second-order HDDP convergence."""
is_converged(status::Symbol) = status in (:optimal, :first_order_converged)

# These tests are mandatory for a quality label, even when only one stop test is enabled.
# 停止条件の選択と独立に、返却点で常に確認する許容値。モデル単位で指定。
const QUALITY_KEYS = (:equality_feasibility, :inequality_feasibility, :stationarity,
                      :complementarity, :dual_feasibility, :minimum_reduced_eigenvalue)

function quality_settings(source, feasibility, stationarity, cutoff)
    defaults = (; equality_feasibility = feasibility, inequality_feasibility = feasibility,
                stationarity, complementarity = feasibility, dual_feasibility = feasibility,
                minimum_reduced_eigenvalue = cutoff)
    all(x -> x isa Real && !(x isa Bool) && 0 <= x < Inf, defaults) ||
        throw(ArgumentError("invalid default quality tolerance"))
    return merge(defaults, tolerance_table(source, :quality, QUALITY_KEYS))
end

function primal_quality(eq, ineq, limits)
    isfinite(eq) && isfinite(ineq) || return :unknown
    return eq <= limits.equality_feasibility && ineq <= limits.inequality_feasibility ?
        :feasible : :infeasible
end

function box_violation(z, lo, hi)
    r = 0.
    for j in eachindex(z, lo, hi)
        r = max(r, lo[j] - z[j], z[j] - hi[j])
    end
    return r
end

function first_order(m, limits)
    return primal_quality(m.equality_feasibility, m.inequality_feasibility, limits) == :feasible &&
           m.stationarity <= limits.stationarity && m.complementarity <= limits.complementarity &&
           m.dual_feasibility <= limits.dual_feasibility && isfinite(m.kkt_residual)
end

# Quality refers to the returned point. A limit or a failure always wins in status.
# 返却点の品質と停止理由を分離。反復上限・失敗を事後の品質検査で上書きしない。
function termination_report(reason, detail, criteria, limits, eq, ineq, metrics, applicable)
    quality = primal_quality(eq, ineq, limits)
    second_order = :not_checked
    if !isnothing(metrics) && first_order(metrics, limits)
        curvature = metrics.minimum_reduced_eigenvalue
        second_order = !applicable || !isfinite(curvature) ? :unverified :
            curvature > limits.minimum_reduced_eigenvalue ? :passed : :failed
        quality = second_order == :passed ? :optimal : :first_order_converged
    end
    status = reason == :criteria_met && quality in (:optimal, :first_order_converged, :feasible) ?
        quality : reason
    return (; status, termination_reason = reason, failure_reason = detail, quality, second_order,
            criteria, quality_tolerances = limits, optimality = metrics)
end

function set_report!(traj, report)
    for key in (:status, :termination_reason, :failure_reason, :quality, :second_order,
                :criteria, :quality_tolerances, :optimality)
        setproperty!(traj, key, getproperty(report, key))
    end
    return traj
end

# An explicit table only changes when to stop. The default includes all five KKT checks.
# 標準設定では予測変化に加えて KKT の全項目が必須。個別指定は停止のみに適用。
function stop_test(m, criteria, limits, tol_optimal)
    return isnothing(criteria) ? m.expected_reduction <= tol_optimal && first_order(m, limits) :
        passes_optimality(m, criteria)
end

# The local quadratic sweep linearizes g. A binding curved row needs the term
# μ∇²g, and lagged closure does not test every cross term in this sweep.
# 非線形の有効行と遅延循環の交差項は現行の局所曲率だけで二次確認済みにしない。
function local_curvature_applicable(jets, limits)
    !isnothing(jets.edge) && !iszero(jets.edge.Hay) && return false
    return all(g -> g < -limits.inequality_feasibility,
               (g for phase in jets.stages for stage in phase for g in stage.g))
end

function finite_metrics(m)
    # +Inf denotes a zero-dimensional tangent space / 自由方向ゼロの記号のみ許す
    return isfinite(m.expected_reduction) && isfinite(m.kkt_residual) &&
           (isfinite(m.minimum_reduced_eigenvalue) || m.minimum_reduced_eigenvalue == Inf)
end

finite_rollout(traj, costs) = all(isfinite, traj.x_all) && all(isfinite, traj.u_all) &&
    all(isfinite, costs.ψ_constr) && isfinite(sum(costs.l_cost_all) + costs.ϕ_cost)

function stage_residuals(model, traj)
    g = stage_constraint_func(model, traj.x_all, traj.u_all, NaN, traj.p)
    all(isfinite, g) || throw(DomainError(nothing, "nonfinite stage constraint"))
    return g
end

# Keep the original force limit even if the squared residual is tiny.
# 推力上限が小さい場合にも、二乗差と推力そのものの超過を両方検査する。
function legacy_violation(model, u, g)
    violation = maximum(g; init = 0.)
    if !uses_throttle(model) && hasproperty(model, :params) && hasproperty(model.params, :max_thrust)
        for uk in eachcol(u)
            violation = max(violation, norm(uk) - model.params.max_thrust)
        end
    end
    return violation
end

function legacy_report(prob, traj, costs, g, reason, detail, criteria, limits, metrics)
    eq = norm(costs.ψ_constr, Inf)
    ineq = legacy_violation(prob.model, traj.u_all, g)
    # A scalar thrust bound has no tangential curvature on its active face.
    # 1次元入力の上限では有効面の接方向がない。曲面上の多次元推力は一次まで。
    applicable = prob.model isa LinearModel || maximum(g; init = -Inf) < -limits.inequality_feasibility
    return termination_report(reason, detail, criteria, limits, eq, ineq, metrics, applicable)
end

function numerical_reason(err)
    err isa SweepFailure && return err.reason
    err isa Dynamics.PropagationError && return :propagation_failed
    err isa DomainError && return :domain_error
    err isa Union{SingularException, PosDefException, LinearAlgebra.LAPACKException} &&
        return :factorization_failed
    rethrow(err)  # malformed model or option / 設定・次元・コードの誤りを隠さない
end
