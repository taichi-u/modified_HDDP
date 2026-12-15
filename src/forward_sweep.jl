using LinearAlgebra

function check_thrust_limit(limit)
    limit isa Real && !(limit isa Bool) && isfinite(limit) && limit >= 0 || throw(ArgumentError("max_thrust must be finite and nonnegative"))
end

# Custom models may define their own constraints without a thrust bound.
function controls_feasible(model, u_all, tol)
    all(isfinite, u_all) || return false
    uses_throttle(model) && return all(q -> throttle_feasible(q, tol), eachcol(u_all))
    hasproperty(model, :params) && hasproperty(model.params, :max_thrust) || return true
    return all(u -> norm(u) <= model.params.max_thrust + tol, eachcol(u_all))
end

function saturate!(u, limit)
    check_thrust_limit(limit)
    n = norm(u)
    if n > limit
        u .*= limit / n
    end
    return u
end

terminal_cost_diff(model, xf, p, dϕ, dψ) = phase_cost_func_diff(model, xf, p, dϕ)

stage_value(model, x, u, k, p) = stage_cost_func(model, x[:, k], u[:, k], NaN, p)[1]

"""
Propagate the trial controls in traj_new and evaluate costs in model units.
Use policy = nothing for an open-loop rollout. Otherwise the caller has
already added α + γδλ to the reference controls.
"""
function forward_sweep_propagate(prob, traj, policy, Δ_trust_region, traj_new, costs, options)
    # δx (nx), δu (nu) — trial minus reference in model units / 試行値と基準値の差（モデル単位）
    # β (nu × nx) — state feedback at interval k / 区間 k の状態フィードバックゲイン
    traj_new.x_all[:, 1] = prob.x0

    for k = 1:prob.n_stage
        if policy !== nothing
            δx = traj_new.x_all[:, k] - traj.x_all[:, k]
            δu = (traj_new.u_all[:, k] + policy.β_all[:, :, k] * δx) - traj.u_all[:, k]

            saturate!(δu, options.forward.safe_guard_param * Δ_trust_region)
            @views traj_new.u_all[:, k] .= traj.u_all[:, k] .+ δu
        end

        # A negative throttle creates mass. Keep native commands admissible
        # even when optional Cartesian saturation is disabled.
        if options.forward.is_saturated || uses_throttle(prob.model)
            project_control!(prob.model, view(traj_new.u_all, :, k))
        end

        # Propagate Trajectories
        traj_new.x_all[:, k + 1] = dynamics_func(prob.model, traj_new.x_all[:, k], traj_new.u_all[:, k], NaN, traj.p)
        costs.l_cost_all[k] = stage_value(prob.model, traj_new.x_all, traj_new.u_all, k, traj.p)
    end
    costs.ϕ_cost = phase_cost_func(prob.model, traj_new.x_all[:, end], traj.p)
    costs.ψ_constr = phase_constraint_func(prob.model, traj_new.x_all[:, end], traj.p)

    return traj_new, costs
end

"""
Forward Sweep Calculation of Derivatives

# Arguments
- `prob`: HDDP problem definition.
- `traj`: Trajectory data includes:
    - `x_all`: All state vectors along trajectory.
    - `u_all`: All control vectors along trajectory.
    - `p`: Static parameters.
    - `λ`: Lagrange multiplier of phase constraint.
- `diffs`: Derivatives of cost and constraints (for output) includes:
    - `df`: Dynamics function derivatives (for output).
    - `dl`: Stage cost function derivatives (for output).
    - `dϕ`: Phase cost function derivatives (for output).
    - `dg`: Stage constraint function derivatives (for output).
    - `dψ`: Phase constraint function derivatives (for output).
- `options`: Option of HDDP.

# Returns
- `diffs`: Derivatives of cost and constraints includes:
    - `df`: Dynamics function derivatives.
    - `dl`: Stage cost function derivatives.
    - `dϕ`: Phase cost function derivatives.
    - `dg`: Stage constraint function derivatives.
    - `dψ`: Phase constraint function derivatives.
"""
function forward_sweep_diff(prob, traj, diffs, options)
    # df.dx, df.du — fx (nx × nx), fu (nx × nu) per step / 各区間のモデル単位での遷移微分
    # df.dxx, df.dxu — fxx (nx × nx × nx), fxu (nx × nx × nu) / 出力成分を先頭とする二階微分
    # NaN marks unused time in autonomous models / 自律系で未使用の時刻を NaN で表す
    diffs.df = dynamics_func_diff(prob.model, traj.x_all, traj.u_all, NaN, traj.p, diffs.df)
    diffs.dl = stage_cost_func_diff(prob.model, traj.x_all, traj.u_all, NaN, traj.p, diffs.dl)
    diffs.dg = stage_constraint_func_diff(prob.model, traj.x_all, traj.u_all, NaN, traj.p, diffs.dg)
    xf = traj.x_all[:, end]
    diffs.dψ = phase_constraint_func_diff(prob.model, xf, traj.p, diffs.dψ)
    diffs.dϕ = terminal_cost_diff(prob.model, xf, traj.p, diffs.dϕ, diffs.dψ)

    return diffs
end
