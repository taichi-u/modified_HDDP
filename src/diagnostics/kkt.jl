# Inequality multipliers ν and stacked box multipliers [μ_lower; μ_upper].
# 区間不等式と上下限の乗数。負の乗数を逆側の境界に振り替えない。
struct StageDuals
    ν::Vector{Vector{Float64}}
    u::Matrix{Float64}
    w::Vector{Float64}
end

# Stationarity in model coordinates, after eliminating dynamics and entrances.
# 各相の境界費用・等式の両側を微分する。ペナルティと信頼領域シフトは含めない。
function boundary_gradients(phases, points)
    gx = [zeros(size(z.x, 1)) for z in points]
    gw = [zeros(length(z.w)) for z in points]
    for (i, p) in enumerate(phases)
        j = mod1(i + 1, length(phases))
        z = points[i]
        x = phase_end(p, z)
        nx, nw = length(x), length(z.w)
        function L(y)
            w = y[nx + 1:nx + nw]
            wn = y[nx + nw + 1:end]
            args = (y[1:nx], w, phases[j].initial(wn), wn)
            return p.phase_cost(args...) + dot(z.λ, p.equalities(args...))
        end
        g = ForwardDiff.gradient(L, [x; z.w; points[j].w])
        gx[i] .+= g[1:nx]
        gw[i] .+= g[nx + 1:nx + nw]
        gw[j] .+= g[nx + nw + 1:end]
    end
    return gx, gw
end

function bound_errors(z, lower, upper, gradient, μ)
    primal = dual = stationarity = complementarity = 0.
    n = length(z)
    for j in eachindex(z)
        primal = max(primal, lower[j] - z[j], z[j] - upper[j])
        lower[j] == upper[j] && continue  # fixed coordinate / 固定成分
        lo, hi = μ[j], μ[n + j]
        stationarity = max(stationarity, abs(gradient[j] + hi - lo))
        dual = max(dual, -lo, -hi)
        if isfinite(lower[j])
            complementarity = max(complementarity, abs(lo * (z[j] - lower[j])))
        end
        if isfinite(upper[j])
            complementarity = max(complementarity, abs(hi * (z[j] - upper[j])))
        end
    end
    return primal, dual, stationarity, complementarity
end

function optimality_metrics(phases, points, current, jets, sweep)
    # Independent first-order adjoint for the original Lagrangian, Eqs. (59)–(63).
    # 元のラグランジアンの離散随伴で停留性を測る。混合制約の x,w 項も戻す。
    gx, gw = boundary_gradients(phases, points)
    errors = (current.violation, 0., 0., 0.)
    for (i, p) in enumerate(phases)
        z, dual = points[i], sweep.duals[i]
        nx, nw, nu = length(gx[i]), length(z.w), size(z.u, 1)
        v = gx[i]
        for k in reverse(phase_order(p))
            stage = jets.stages[i][k]
            ν = dual.ν[k]
            q = stage.cost.g + stage.transition.D[1:nx, :]' * v + stage.G' * ν
            v = q[1:nx]
            gw[i] .+= q[nx + 1:nx + nw]
            residuals = bound_errors(z.u[:, k], p.u_lower[:, k], p.u_upper[:, k],
                                     q[end - nu + 1:end], dual.u[:, k])
            errors = max.(errors, residuals, (0., -minimum(ν; init = 0.), 0., norm(ν .* stage.g, Inf)))
        end
        if nw > 0
            gw[i] .+= ForwardDiff.jacobian(p.initial, z.w)' * v
            errors = max.(errors, bound_errors(z.w, p.w_lower, p.w_upper, gw[i], dual.w))
        end
    end
    return kkt_metrics(sweep.ER, current.residual_inf, errors..., sweep.curvature)
end

# Original Lagrangian in model units. The mean 2-norm f is only a filter/penalty metric.
# 元のラグランジアンをモデル単位で評価。相平均の f を等式の最大違反に混ぜない。
function kkt_metrics(ER, equality_feasibility, inequality_feasibility, dual_feasibility,
                     stationarity, complementarity, curvature)
    primal_feasibility = max(equality_feasibility, inequality_feasibility)
    kkt_residual = max(primal_feasibility, dual_feasibility, stationarity, complementarity)
    return (; expected_reduction = abs(ER), primal_feasibility, dual_feasibility, stationarity,
            complementarity, kkt_residual, minimum_reduced_eigenvalue = curvature,
            equality_feasibility, inequality_feasibility)
end
