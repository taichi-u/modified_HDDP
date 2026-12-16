"""True for first-order or locally second-order HDDP convergence."""
is_converged(status::Symbol) = status in (:optimal, :first_order_converged)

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

function numerical_reason(err)
    err isa SweepFailure && return err.reason
    err isa Dynamics.PropagationError && return :propagation_failed
    err isa DomainError && return :domain_error
    err isa Union{SingularException, PosDefException, LinearAlgebra.LAPACKException} &&
        return :factorization_failed
    rethrow(err)  # malformed model or option / 設定・次元・コードの誤りを隠さない
end
