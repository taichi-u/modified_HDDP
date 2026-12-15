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
    if !isapprox(A * normal, rhs; atol = options.nearly_zero) || norm(normal) > Δ
        return nothing
    end
    Z = nullspace(A)
    radius = Δ * sqrt(max(0, 1 - (norm(normal) / Δ)^2))
    if isempty(Z) || iszero(radius)
        return normal, zero(H), lift
    end
    reduced, status, step = trustregion_quadprog(Z' * H * Z, Z' * (g + H * normal), radius, options)
    status == :optimal || return nothing
    K = Z * pinv(reduced; atol = options.ϵ_svd) * Z'
    return normal + Z * step, K, (I - K * H) * lift
end

# OSQP 0.8 setup! replaces the workspace pointer. Give each setup its own
# lifetime. Copy the active rows before releasing the native workspace, also
# on failure. Calling clean! directly would leave a second finalizer installed.
function active_rows(P, q, A, ub, verbose)
    model = OSQP.Model()
    try
        OSQP.setup!(model; P, q, A, u = ub, verbose)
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
- `δx_all`: Difference between new and old state.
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
- `δλ`: Lagrange multiplier update (for output).

# Returns
- `status`: status of the solution
- `expected_reduction`: Expected reduction of cost.
- `dv`: Derivatives of cost-to-go approximation.
- `policy`: All control policy along trajectory includes:
    - `α_all`: Feedforward terms.
    - `β_all`: State feedback gains.
    - `γ_all`: Multiplier feedback gains.
- `δλ`: Lagrange multiplier update.
"""
function backward_sweep(prob, observations, traj, δx_all, diffs, Δ_trust_region, expected_reduction, dv, policy, δλ, options)
    # k = N, …, 1 — reverse sweep in model units / モデル単位での後退計算
    # Qx (nx), Qu (nu), Quu (nu × nu) — local cost derivatives / 局所費用の微分
    # dv.dx, dv.dxx, dv.dxλ store Vx, Vxx, Vxλ per node / 各節点での価値関数の微分
    # δu = α + β * δx + γ * δλ — model units / モデル単位の制御増分
    # α (nu), β (nu × nx), γ (nu × nc) — feedforward, state and multiplier gains
    # フィードフォワード項、状態ゲイン、乗数ゲイン。nc は終端等式数。
    # Initialization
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
    g = stage_constraint_func(prob.model, traj.x_all, traj.u_all, NaN, traj.p)
    ψ = phase_constraint_func(prob.model, traj.x_all[:, end], traj.p)

    # Set terminal Condition
    dv.dx[:, end] .= diffs.dϕ.dx + (diffs.dψ.dx') * traj.λ
    dv.dλ[:, end] .= ψ
    @tensor dv.dxx[:, :, end][i, j] = diffs.dϕ.dxx[i, j] + diffs.dψ.dxx[k, i, j] * traj.λ[k]
    dv.dλλ[:, :, end] .= 0.0
    dv.dxλ[:, :, end] .= diffs.dψ.dx'

    for k = prob.n_stage:-1:1
        # Principle of Optimality Vk(x) = Lk(x,u) + Vk+1(f(x,u))
        # Ref. Jacobson and Mayne's DDP book pp.103, and Lin and Arora's paper
        Qx = diffs.dl.dx[:, k] + diffs.df.dx[:, :, k]' * dv.dx[:, k + 1]
        Qu = diffs.dl.du[:, k] + diffs.df.du[:, :, k]' * dv.dx[:, k + 1]
        Qλ = dv.dλ[:, k + 1]
        @tensor Qxx[i, j] := diffs.dl.dxx[:, :, k][i, j] +
            dv.dxx[:, :, k + 1][m, n] * diffs.df.dx[:, :, k][m, i] * diffs.df.dx[:, :, k][n, j] +
            dv.dx[:, k + 1][l] * diffs.df.dxx[:, :, :, k][l, i, j]
        @tensor Quu[i, j] := diffs.dl.duu[:, :, k][i, j] +
            dv.dxx[:, :, k + 1][m, n] * diffs.df.du[:, :, k][m, i] * diffs.df.du[:, :, k][n, j] +
            dv.dx[:, k + 1][l] * diffs.df.duu[:, :, :, k][l, i, j]
        Qλλ = dv.dλλ[:, :, k + 1]
        @tensor Qxu[i, j] := diffs.dl.dxu[:, :, k][i, j] +
            dv.dxx[:, :, k + 1][m, n] * diffs.df.dx[:, :, k][m, i] * diffs.df.du[:, :, k][n, j] +
            dv.dx[:, k + 1][l] * diffs.df.dxu[:, :, :, k][l, i, j]
        @tensor Qxλ[i, j] := dv.dxλ[:, :, k + 1][l, j] * diffs.df.dx[:, :, k][l, i]
        @tensor Quλ[i, j] := dv.dxλ[:, :, k + 1][l, j] * diffs.df.du[:, :, k][l, i]

        # Regularization
        Quu = 0.5 * (Quu + Quu')
        Qλλ = 0.5 * (Qλλ + Qλλ')

        # Compute Trust-region Coefficient
        Quu_reg, trqp_status, step = trustregion_quadprog(Quu, Qu, Δ_trust_region, options.trust_region)
        if trqp_status != :optimal
            return :backward_failure, expected_reduction, dv, policy, δλ
        end

        # Compute Inverse
        eig_set = eigen(Quu_reg)
        s2 = eig_set.values
        s2_inv = map(v -> v <= options.trust_region.ϵ_svd ? 0.0 : inv(v), s2)
        Quu_inv = eig_set.vectors * diagm(s2_inv) * (eig_set.vectors')

        # Calculate Quadratic Programming to Search Active Constraints
        qp_pmat = sparse(Quu_reg)
        qp_qvec = Qu
        qp_amat = sparse(diffs.dg.du[:, :, k] .+ options.backward.near_zero_s)
        qp_ub = -g[:, k]
        qp_status, ind = active_rows(qp_pmat, qp_qvec, qp_amat, qp_ub,
                                     !options.backward.is_silent_quadprog)
        if qp_status != :Solved
            @warn "OSQP failed at stage $k" qp_status
            return :backward_failure, expected_reduction, dv, policy, δλ
        end
        singular = minimum(s2) <= options.trust_region.ϵ_svd
        if singular
            A = diffs.dg.du[:, :, k]
            step = feasible_boundary(step, A, qp_ub, eig_set.vectors, s2)
            ind .|= A * step .> qp_ub
        end
        g_active = g[ind, k]
        dgdx_active = diffs.dg.dx[ind, :, k]
        dgdu_active = diffs.dg.du[ind, :, k]

        if observations isa NamedTuple
            observations.active[:, k] = ind
            Z = nullspace(dgdu_active)
            if !isempty(Z)
                observations.curvature[] = min(observations.curvature[], eigmin(Symmetric(Z' * Quu * Z)))
            end
        end

        # Find control law
        if any(ind) && singular
            boundary = constrained_boundary(Quu, Qu, dgdu_active, -g_active, Δ_trust_region, options.trust_region)
            if isnothing(boundary)
                return :backward_failure, expected_reduction, dv, policy, δλ
            end
            α_k, K, lift = boundary
            β_k = -K * Qxu' - lift * dgdx_active
            γ_k = -K * Quλ
        elseif any(ind)
            # K maps gradients into the feasible tangent space / 制約の接空間に勾配を写す行列
            constraint_lift_T = ((dgdu_active * (Quu_inv * dgdu_active')) \ dgdu_active) * Quu_inv
            K = Quu_inv * (Matrix{Float64}(I, prob.nᵤ, prob.nᵤ) - dgdu_active' * constraint_lift_T)
            α_k = -K * Qu - constraint_lift_T' * g_active * (Δ_trust_region / maximum([Δ_trust_region, norm(constraint_lift_T' * g_active)]))
            β_k = -K * Qxu' - constraint_lift_T' * dgdx_active
            γ_k = -K * Quλ
        else
            # The pseudoinverse alone would discard the nullspace component.
            α_k = step
            β_k = -Quu_inv * Qxu'
            γ_k = -Quu_inv * Quλ
        end

        # Limit the state feedback (Lantoine et al. 2012, Part 2, Eq. 8).
        cap = options.backward.safe_guard_param * norm(α_k .+ options.backward.near_zero_s)
        feedback = norm(β_k * δx_all[:, k])
        if feedback > cap
            β_k .*= cap / feedback
        end
        policy.α_all[:, k] = α_k
        policy.β_all[:, :, k] = β_k
        policy.γ_all[:, :, k] = γ_k

        # Update Cost-to-go Approximation
        # See Jacobson and Mayne's DDP book p.107
        expected_reduction[:, k] = [Qu' * α_k; 0.5 * α_k' * Quu * α_k]
        dv.dx[:, k] = Qx + β_k' * Qu + Qxu * α_k + β_k' * Quu * α_k
        dv.dλ[:, k] = Qλ + γ_k' * Qu + Quλ' * α_k + γ_k' * Quu * α_k
        dv.dxx[:, :, k] = Qxx + Qxu * β_k + β_k' * Qxu' + β_k' * Quu * β_k
        dv.dxλ[:, :, k] = Qxλ + Qxu * γ_k + β_k' * Quλ + β_k' * Quu * γ_k
        dv.dλλ[:, :, k] = Qλλ + Quλ' * γ_k + γ_k' * Quλ + γ_k' * Quu * γ_k

        # Regularization
        dv.dxx[:, :, k] = 0.5 * (dv.dxx[:, :, k] + dv.dxx[:, :, k]')
        dv.dλλ[:, :, k] = 0.5 * (dv.dλλ[:, :, k] + dv.dλλ[:, :, k]')

    end

    # Unsuccessful stage solves already returned. Only a complete sweep
    # supplies meaningful multiplier sensitivities.
    Qλ = dv.dλ[:, 1]
    Qλλ = dv.dλλ[:, :, 1]
    Qλλ = 0.5 * (Qλλ + Qλλ')
    if observations isa NamedTuple && !isempty(Qλλ)
        observations.curvature[] = min(observations.curvature[], eigmin(Symmetric(-Qλλ)))
    end
    _, trqp_status, δλ = trustregion_quadprog(-Qλλ, -Qλ,
        Δ_trust_region * options.trust_region.scaling_for_λ, options.trust_region)
    if trqp_status != :optimal
        return :backward_failure, expected_reduction, dv, policy, zeros(prob.n_λ)
    end
    expected_reduction[:, end] = [Qλ' * δλ; 0.5 * δλ' * Qλλ * δλ]
    return :backward_success, expected_reduction, dv, policy, δλ
end
