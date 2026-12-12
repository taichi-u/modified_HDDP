using TensorOperations
using LinearAlgebra
using SparseArrays
using Logging
using OSQP

# In the hard case, both signs of the minimum-eigenspace component
# minimize the QP. Try the other sign before imposing a new equality.
function feasible_boundary(step, A, rhs, vectors, values)
    all(A * step .<= rhs) && return step
    kernel = vectors[:, values .<= length(values) * eps(Float64) * maximum(abs, values)]
    alternate = step - 2 * kernel * (kernel' * step)
    return all(A * alternate .<= rhs) ? alternate : step
end

# For a singular shifted Hessian the unconstrained boundary solution
# can violate a linearized stage constraint even with zero OSQP dual.
# Keep the component normal to the active rows and optimize the rest
# in their nullspace inside the remaining trust-region radius.
function constrained_boundary(H, g, A, rhs, Δ, options)
    lift = pinv(A)
    normal = lift * rhs
    if !isapprox(A * normal, rhs; atol=options.nearly_zero) || norm(normal) > Δ
        return nothing
    end
    Z = nullspace(A)
    radius = Δ * sqrt(max(0, 1 - (norm(normal) / Δ)^2))
    if isempty(Z) || iszero(radius)
        return normal, zero(H), lift
    end
    reduced, status, step = trustregion_quadprog(Z' * H * Z, Z' * (g + H * normal), radius, options)
    status == :optimal || return nothing
    K = Z * pinv(reduced; atol=options.ϵ_svd) * Z'
    return normal + Z * step, K, (I - K * H) * lift
end

# OSQP 0.8 setup! replaces the workspace pointer. Give each setup its own
# lifetime. Copy the active rows before releasing the native workspace, also
# on failure. Calling clean! directly would leave a second finalizer installed.
function active_rows(P, q, A, ub, verbose)
    model = OSQP.Model()
    try
        OSQP.setup!(model; P, q, A, u=ub, verbose)
        result = OSQP.solve!(model)
        return result.info.status, result.y .> 0.0
    finally
        finalize(model)
    end
end

"""
Backward Sweep Calculation of HDDP

# Arguments
- `prob`: HDDP problem definition.
- The second argument is retained for callers of the former internal API.
- `traj`: Trajectory data includes:
    - `x_all`: All state vectors along trajectory.
    - `u_all`: All control vectors along trajectory.
    - `p`: Static parameters.
    - `λ`: Lagrange multiplier of phase constraint.
- `Δx_all`: Difference between new and old state.
- `diffs`: Derivatives of cost and constraints includes:
    - `df`: Dynamics function derivatives.
    - `dl`: Stage cost function derivatives.
    - `dϕ`: Phase cost function derivatives.
    - `dg`: Stage constraint function derivatives.
    - `dψ`: Phase constraint function derivatives.
- `Δ_trust_region`: Trust region radius.
- `expected_reduction`: Expected reduction of cost (for output).
- `dv`: Derivatives of cost-to-go approximation (for output).
- `policy`: All control policy along trajectory (for output) includes:
    - `α_all`: All linear open loop control policy along trajectory (for output).
    - `β_all`: All linear closed loop control policy with respect to state along trajectory (for output).
    - `γ_all`: All linear closed loop control policy with respect to Lagrange multiplier along trajectory (for output).
- `Δλ`: Lagrange multiplier update (for output).

# Returns
- `status`: status of the solution
- `expected_reduction`: Expected reduction of cost.
- `dv`: Derivatives of cost-to-go approximation.
- `policy`: All control policy along trajectory includes:
    - `α_all`: All linear closed loop control policy along trajectory.
    - `β_all`: All linear closed loop control policy along trajectory.
    - `γ_all`: All linear closed loop control policy along trajectory.
- `Δλ`: Lagrange multiplier update.
"""
function backward_sweep(prob, _, traj, Δx_all, diffs, Δ_trust_region, expected_reduction, dv, policy, Δλ, option)
    # Initialization
    status = :backward_success
    expected_reduction .= 0.0
    dv.dx .= 0.0
    dv.dλ .= 0.0
    dv.dxx .= 0.0
    dv.dλλ .= 0.0
    dv.dxλ .= 0.0
    policy.α_all .= 0.0
    policy.β_all .= 0.0
    policy.γ_all .= 0.0

    # Calculate Constraint
    g = stage_constraint_func(prob.model, traj.x_all, traj.u_all, NaN, traj.p) # NaN = traj.t_all
    ψ = phase_constraint_func(prob.model, traj.x_all[:, end], traj.p)

    # Set terminal Condition
    dv.dx[:, end] .= diffs.dϕ.dx + (diffs.dψ.dx') * traj.λ
    dv.dλ[:, end] .= ψ
    @tensor dv.dxx[:, :, end][i, j] = diffs.dϕ.dxx[i, j] + diffs.dψ.dxx[k, i, j] * traj.λ[k]
    dv.dλλ[:, :, end] .= 0.0
    dv.dxλ[:, :, end] .= diffs.dψ.dx'

    for k = prob.n_stage:-1:1
        # Principle of Optimality Vk(x) = Lk(x,u) + Vk+1(f(x,u))
        # Ref. Jacobson and Mayer's DDP book pp.103, and Lin and Arora's paper
        qx = diffs.dl.dx[:, k] + diffs.df.dx[:, :, k]' * dv.dx[:, k+1]
        qu = diffs.dl.du[:, k] + diffs.df.du[:, :, k]' * dv.dx[:, k+1]
        qλ = dv.dλ[:, k+1]
        @tensor qxx[i, j] := diffs.dl.dxx[:, :, k][i, j] + dv.dxx[:, :, k+1][m, n] * diffs.df.dx[:, :, k][m, i] * diffs.df.dx[:, :, k][n, j] + dv.dx[:, k+1][l] * diffs.df.dxx[:, :, :, k][l, i, j]
        @tensor quu[i, j] := diffs.dl.duu[:, :, k][i, j] + dv.dxx[:, :, k+1][m, n] * diffs.df.du[:, :, k][m, i] * diffs.df.du[:, :, k][n, j] + dv.dx[:, k+1][l] * diffs.df.duu[:, :, :, k][l, i, j]
        qλλ = dv.dλλ[:, :, k+1]
        @tensor qxu[i, j] := diffs.dl.dxu[:, :, k][i, j] + dv.dxx[:, :, k+1][m, n] * diffs.df.dx[:, :, k][m, i] * diffs.df.du[:, :, k][n, j] + dv.dx[:, k+1][l] * diffs.df.dxu[:, :, :, k][l, i, j]
        @tensor qxλ[i, j] := dv.dxλ[:, :, k+1][l, j] * diffs.df.dx[:, :, k][l, i]
        @tensor quλ[i, j] := dv.dxλ[:, :, k+1][l, j] * diffs.df.du[:, :, k][l, i]

        # Regularization
        quu = 0.5 * (quu + quu')
        qλλ = 0.5 * (qλλ + qλλ')

        # Compute Trust-region Coefficient
        quu_reg, trqp_status, step = trustregion_quadprog(quu, qu, Δ_trust_region, option.trust_region)
        if trqp_status != :optimal
            status = :backward_failure
            return status, expected_reduction, dv, policy, Δλ
        end

        # Compute Inverse
        eig_set = eigen(quu_reg)
        s2 = eig_set.values
        s2_inv = map(v -> v <= option.trust_region.ϵ_svd ? 0.0 : inv(v), s2)
        quu_inv = eig_set.vectors * diagm(s2_inv) * (eig_set.vectors')

        # Calculate Quadratic Programming to Search Active Constraints
        qp_pmat = sparse(quu_reg)
        qp_qvec = qu
        qp_amat = sparse(diffs.dg.du[:, :, k] .+ option.backward.near_zero_s)
        qp_ub = -g[:, k]
        qp_status, ind = active_rows(qp_pmat, qp_qvec, qp_amat, qp_ub,
                                     !option.backward.is_silent_quadprog)
        if qp_status != :Solved
            @warn "OSQP failed at stage $k" qp_status
            return :backward_failure, expected_reduction, dv, policy, Δλ
        end
        singular = minimum(s2) <= option.trust_region.ϵ_svd
        if singular
            A = diffs.dg.du[:, :, k]
            step = feasible_boundary(step, A, qp_ub, eig_set.vectors, s2)
            ind .|= A * step .> qp_ub
        end
        g_active = g[ind, k]
        dgdx_active = diffs.dg.dx[ind, :, k]
        dgdu_active = diffs.dg.du[ind, :, k]

        # Find control law
        if any(ind) && singular
            boundary = constrained_boundary(quu, qu, dgdu_active, -g_active, Δ_trust_region, option.trust_region)
            if isnothing(boundary)
                return :backward_failure, expected_reduction, dv, policy, Δλ
            end
            α_k, K, lift = boundary
            β_k = -K * qxu' - lift * dgdx_active
            γ_k = -K * quλ
        elseif any(ind)
            # There is active constraint
            g_mat_ = ((dgdu_active * (quu_inv * dgdu_active')) \ dgdu_active) * quu_inv
            k_mat_ = quu_inv * (Matrix{Float64}(I, prob.nᵤ, prob.nᵤ) - dgdu_active' * g_mat_)
            α_k = -k_mat_ * qu - g_mat_' * g_active * (Δ_trust_region / maximum([Δ_trust_region, norm(g_mat_' * g_active)]))
            β_k = -k_mat_ * qxu' - g_mat_' * dgdx_active
            γ_k = -k_mat_ * quλ
        else
            # The pseudoinverse alone would discard the nullspace component.
            α_k = step
            β_k = -quu_inv * qxu'
            γ_k = -quu_inv * quλ
        end

        # Limit the state feedback (Lantoine et al. 2012, Part 2, Eq. 8).
        cap = option.backward.safe_guard_param * norm(α_k .+ option.backward.near_zero_s)
        feedback = norm(β_k * Δx_all[:, k])
        if feedback > cap
            β_k .*= cap / feedback
        end
        policy.α_all[:, k] = α_k
        policy.β_all[:, :, k] = β_k
        policy.γ_all[:, :, k] = γ_k

        # Update Cost-to-go Approximation
        # See Jacobson and Mayne's DDP book p.107
        expected_reduction[:, k] = [qu' * α_k; 0.5 * α_k' * quu * α_k]
        dv.dx[:, k] = qx + β_k' * qu + qxu * α_k + β_k' * quu * α_k
        dv.dλ[:, k] = qλ + γ_k' * qu + quλ' * α_k + γ_k' * quu * α_k
        dv.dxx[:, :, k] = qxx + qxu * β_k + β_k' * qxu' + β_k' * quu * β_k
        dv.dxλ[:, :, k] = qxλ + qxu * γ_k + β_k' * quλ + β_k' * quu * γ_k
        dv.dλλ[:, :, k] = qλλ + quλ' * γ_k + γ_k' * quλ + γ_k' * quu * γ_k

        # Regularization
        dv.dxx[:, :, k] = 0.5 * (dv.dxx[:, :, k] + dv.dxx[:, :, k]')
        dv.dλλ[:, :, k] = 0.5 * (dv.dλλ[:, :, k] + dv.dλλ[:, :, k]')

    end

    # Update Lagrange (Calculate Δλ)
    if status == :backward_success
        qλ = dv.dλ[:, 1]
        qλλ = dv.dλλ[:, :, 1]
        qλλ = 0.5 * (qλλ + qλλ')
        qλλ_reg, trqp_status, Δλ = trustregion_quadprog(-qλλ, -qλ, Δ_trust_region * option.trust_region.scaling_for_λ, option.trust_region)
        if trqp_status != :optimal
            status = :backward_failure
            Δλ = zeros(prob.n_λ)
        end

        expected_reduction[:, end] = [qλ' * Δλ; 0.5 * Δλ' * qλλ * Δλ]
    else
        Δλ = zeros(prob.n_λ)
        expected_reduction[:, end] = [qλ' * Δλ; 0.5 * Δλ' * qλλ * Δλ]
    end

    return status, expected_reduction, dv, policy, Δλ
end
