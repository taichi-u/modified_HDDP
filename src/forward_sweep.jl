using LinearAlgebra

function check_thrust_limit(limit)
    isfinite(limit) && limit >= 0 || throw(ArgumentError("max_thrust must be finite and nonnegative"))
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

stage_value(model, x, u, k, p) = stage_cost_func(model, x[:,k], u[:,k], NaN, p)[1]

"""
Forward Sweep Propagation (without Computaion of Derivatives)

# Arguments
- `prob`: DDP problem definition.
- `traj`: Trajectory data includes:
    - `x_all`: All state vectors along trajectory.
    - `u_all`: All control vectors along trajectory.
    - `t_all`: All time along trajectory.
    - `p`: Static parameters.
- `policy`: All control policy along trajectory includes:
    - `α_all`: All linear open loop control policy along trajectory.
    - `β_all`: All linear closed loop control policy with respect to state along trajectory.
    - `γ_all`: All linear closed loop control policy with respect to Lagrange multiplier along trajectory.
- `Δ_trust_region`: Trust region radius.
- `traj_new`: Updated trajectory data (for output) includes:
    - `x_all_new`: Updated all state vectors along trajectory (for output).
    - `u_all_new`: Updated all control vectors along trajectory (for output).
    - `t_all_new`: Updated all time along trajectory (for output).
    - `p`: Static parameters.
- `costs`: Cost and constraint(for output) values includes:
    - `l_cost_all`: Updated all cost vectors along trajectory (for output).
    - `ϕ_cost`: Updated phase cost (for output).
    - `ψ_constr`: Updated phase constraint (for output).

# Returns
- `traj_new`: Updated trajectory data includes:
    - `x_all_new`: Updated all state vectors along trajectory.
    - `u_all_new`: Updated all control vectors along trajectory.
    - `t_all_new`: Updated all time along trajectory.
    - `p`: Static parameters.
- `costs`: Cost and constraint(for output) values includes:
    - `l_cost_all`: Updated all cost vectors along trajectory.
    - `ϕ_cost`: Updated phase cost.
    - `ψ_constr`: Updated phase constraint.
"""
function forward_sweep_propagate(prob, traj, policy, Δ_trust_region, traj_new, costs, option) # Without reference trajectory
    traj_new.x_all[:, 1] = prob.x0

    for k = 1:prob.n_stage
        if policy !== nothing
            dx = traj_new.x_all[:, k] - traj.x_all[:, k] # Difference between new and old state
            du = (traj_new.u_all[:, k] + policy.β_all[:, :, k] * dx) - traj.u_all[:, k] # Difference between new and old control

            traj_new.u_all[:, k] = traj.u_all[:, k] + option.forward.safe_guard_param * Δ_trust_region / max(option.forward.safe_guard_param * Δ_trust_region, norm(du)) * du # New control
        end

        # A negative throttle creates mass. Keep native commands admissible
        # even when optional Cartesian saturation is disabled.
        if option.forward.is_saturated || uses_throttle(prob.model)
            project_control!(prob.model, view(traj_new.u_all, :, k))
        end

        # Propagate Trajectories
        traj_new.x_all[:, k+1] = dynamics_func(prob.model, traj_new.x_all[:, k], traj_new.u_all[:, k], NaN, traj.p)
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
- `option`: Option of HDDP.

# Returns
- `diffs`: Derivatives of cost and constraints includes:
    - `df`: Dynamics function derivatives.
    - `dl`: Stage cost function derivatives.
    - `dϕ`: Phase cost function derivatives.
    - `dg`: Stage constraint function derivatives.
    - `dψ`: Phase constraint function derivatives.
"""
function forward_sweep_diff(prob, traj, diffs, option)
    diffs.df = dynamics_func_diff(prob.model, traj.x_all, traj.u_all, NaN, traj.p, diffs.df) # NaN = traj.t_all
    diffs.dl = stage_cost_func_diff(prob.model, traj.x_all, traj.u_all, NaN, traj.p, diffs.dl) # NaN = traj.t_all
    diffs.dg = stage_constraint_func_diff(prob.model, traj.x_all, traj.u_all, NaN, traj.p, diffs.dg) # NaN = traj.t_all
    xf = traj.x_all[:,end]
    diffs.dψ = phase_constraint_func_diff(prob.model, xf, traj.p, diffs.dψ)
    diffs.dϕ = terminal_cost_diff(prob.model, xf, traj.p, diffs.dϕ, diffs.dψ)

    return diffs
end
