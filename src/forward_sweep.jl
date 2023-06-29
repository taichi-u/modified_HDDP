using LinearAlgebra

"""
Forward Sweep Propagation (without Computaion of Derivatives)

# Arguments
- `prob`: DDP problem definition.
- `traj`: Trajectory data includes:
    - `x_all`: All state vectors along trajectory.
    - `u_all`: All control vectors along trajectory.
    - `t_all`: All time along trajectory.
    - `p`: Static parameters.
- `π_all`: All control policy along trajectory includes:
    - `α_all`: All linear open loop control policy along trajectory.
    - `β_all`: All linear closed loop control policy with respect to state along trajectory.
    - `γ_all`: All linear closed loop control policy with respect to Lagrange multiplier along trajectory.
- `Δ_trust_region`: Trust region radius.
- `traj_new`: Updated trajectory data (for output) includes:
    - `x_all_new`: Updated all state vectors along trajectory (for output).
    - `u_all_new`: Updated all control vectors along trajectory (for output).
    - `t_all_new`: Updated all time along trajectory (for output).
    - `p`: Static parameters.
- `cost_constraints`: Cost and constraint(for output) values includes:
    - `l_cost_all`: Updated all cost vectors along trajectory (for output).
    - `ϕ_cost`: Updated phase cost (for output).
    - `ψ_constr`: Updated phase constraint (for output).

# Returns
- `traj_new`: Updated trajectory data includes:
    - `x_all_new`: Updated all state vectors along trajectory.
    - `u_all_new`: Updated all control vectors along trajectory.
    - `t_all_new`: Updated all time along trajectory.
    - `p`: Static parameters.
- `cost_constraints`: Cost and constraint(for output) values includes:
    - `l_cost_all`: Updated all cost vectors along trajectory.
    - `ϕ_cost`: Updated phase cost.
    - `ψ_constr`: Updated phase constraint.
"""
function forward_sweep_propagate(prob, traj, π_all, Δ_trust_region, traj_new, cost_constraints, option) # Without reference trajectory
    # println("Forward Sweep Called!!")
    traj_new.x_all .= 0.0
    traj_new.x_all[:, 1] = prob.x0

    for k = 1:prob.n_stage
        dx = traj_new.x_all[:, k] - traj.x_all[:, k] # Difference between new and old state
        du = (traj_new.u_all[:, k] + π_all.β_all[:, :, k] * dx) - traj.u_all[:, k] # Difference between new and old control

        traj_new.u_all[:, k] = traj.u_all[:, k] + option.forward.safe_guard_param * Δ_trust_region / max(option.forward.safe_guard_param * Δ_trust_region, norm(du)) * du # New control

        # Propagate Trajectories
        traj_new.x_all[:, k+1] = prob.model.dynamics_func(traj_new.x_all[:, k], traj_new.u_all[:, k], NaN, traj.p)
        cost_constraints.l_cost_all[k] = prob.model.stage_cost_func(traj_new.x_all[:, k], traj_new.u_all[:, k], NaN, traj.p)[1]
    end
    cost_constraints.ϕ_cost = prob.model.phase_cost_func(traj_new.x_all[:, end], traj.p)
    cost_constraints.ψ_constr = prob.model.phase_constraint_func(traj_new.x_all[:, end], traj.p)

    return traj_new, cost_constraints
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
    diffs.df = prob.model.dynamics_func_diff(traj.x_all, traj.u_all, NaN, traj.p, diffs.df) # NaN = traj.t_all
    diffs.dl = prob.model.stage_cost_func_diff(traj.x_all, traj.u_all, NaN, traj.p, diffs.dl) # NaN = traj.t_all
    diffs.dϕ = prob.model.phase_cost_func_diff(traj.x_all[:, end], traj.p, diffs.dϕ)
    diffs.dg = prob.model.stage_constraint_func_diff(traj.x_all, traj.u_all, NaN, traj.p, diffs.dg) # NaN = traj.t_all
    diffs.dψ = prob.model.phase_constraint_func_diff(traj.x_all[:, end], traj.p, diffs.dψ)

    return diffs
end