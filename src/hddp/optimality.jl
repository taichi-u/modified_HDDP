function passes_optimality(metrics, settings)
    for (key, tolerance) in pairs(settings)
        value = getproperty(metrics, key)
        if key == :minimum_reduced_eigenvalue
            value > tolerance || return false  # +Inf if there are no free directions
        else
            isfinite(value) && value <= tolerance || return false
        end
    end
    return true
end

function first_order(m, limits)
    return primal_quality(m.equality_feasibility, m.inequality_feasibility, limits) == :feasible &&
           m.stationarity <= limits.stationarity && m.complementarity <= limits.complementarity &&
           m.dual_feasibility <= limits.dual_feasibility && isfinite(m.kkt_residual)
end

# An explicit table only changes when to stop. The default includes all five KKT checks.
# 標準設定では予測変化に加えて KKT の全項目が必須。個別指定は停止のみに適用。
function stop_test(m, criteria, limits, tol_optimal)
    return isnothing(criteria) ? m.expected_reduction <= tol_optimal && first_order(m, limits) :
        passes_optimality(m, criteria)
end

function finite_metrics(m)
    # +Inf denotes a zero-dimensional tangent space / 自由方向ゼロの記号のみ許す
    return isfinite(m.expected_reduction) && isfinite(m.kkt_residual) &&
           (isfinite(m.minimum_reduced_eigenvalue) || m.minimum_reduced_eigenvalue == Inf)
end
