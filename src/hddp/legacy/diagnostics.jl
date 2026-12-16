# Fixed-parameter single-phase HDDP. Estimate μ on active rows using the
# adjoint at the nominal trajectory, never the shifted trust-region Hessian.
# 従来の単相版。基準点の随伴と有効行から不等式乗数を最小二乗で復元する。
function legacy_metrics(prob, traj, diffs, residual, ER, observations)
    g = observations.g
    v = diffs.dϕ.dx + diffs.dψ.dx' * traj.λ
    violation = legacy_violation(prob.model, traj.u_all, g)
    dual_feasibility = stationarity = complementarity = 0.
    for k in prob.n_stage:-1:1
        ind = observations.active[:, k]
        Gu = diffs.dg.du[ind, :, k]
        gu = diffs.dl.du[:, k] + diffs.df.du[:, :, k]' * v
        μ = any(ind) ? -pinv(Gu') * gu : Float64[]
        stationarity = max(stationarity, norm(gu + Gu' * μ, Inf))
        complementarity = max(complementarity, norm(g[ind, k] .* μ, Inf))
        dual_feasibility = max(dual_feasibility, -minimum(μ; init = 0.))
        v = diffs.dl.dx[:, k] + diffs.df.dx[:, :, k]' * v + diffs.dg.dx[ind, :, k]' * μ
    end
    return kkt_metrics(ER, residual, violation, dual_feasibility, stationarity,
                       complementarity, observations.curvature[])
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
