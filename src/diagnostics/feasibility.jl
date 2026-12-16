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

function recursive_metrics(phases, points)
    # h = J_raw/M, f = ||[ψ₁; …; ψ_M]||₂/M (58). Track inequalities separately.
    # h は平均費用、f は連結残差の二乗和平方根を相数で割った値。区間違反は別集計。
    cost, dual, violation = 0., 0., 0.
    max_stage_constraint = -Inf
    residual = Float64[]
    M = length(points)
    for (i, p) in enumerate(phases)
        z = points[i]
        violation = max(violation, box_violation(z.u, p.u_lower, p.u_upper),
                        box_violation(z.w, p.w_lower, p.w_upper))
        for k in phase_order(p)
            args = (z.x[:, inlet(p, k)], z.u[:, k], z.w, k)
            cost += p.stage_cost(args...)
            g = p.inequalities(args...)
            all(isfinite, g) || throw(DomainError(k, "nonfinite stage constraint"))
            max_stage_constraint = max(max_stage_constraint, maximum(g; init = -Inf))
            violation = max(violation, max_stage_constraint)
        end
        j = mod1(i + 1, M)
        args = (phase_end(p, z), z.w, phase_start(phases[j], points[j]), points[j].w)
        ψ = p.equalities(args...)
        ψ isa AbstractVector && length(ψ) == length(z.λ) ||
            throw(DimensionMismatch("phase $i: one multiplier per equality required"))
        cost += p.phase_cost(args...)
        dual += dot(z.λ, ψ)
        append!(residual, ψ)
    end
    f = norm(residual) / M
    all(isfinite, (cost, dual, f, violation)) || throw(DomainError(f, "nonfinite objective or constraints"))
    return (; cost, dual, residual, residual_inf = norm(residual, Inf), h = cost / M, f, violation,
            max_stage_constraint)
end
