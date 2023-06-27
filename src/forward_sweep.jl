using LinearAlgebra

"""
Forward Sweep Propagation (without Computaion of Derivatives)

# Arguments
- `prob`: DDP problem definition.
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `β_all`: All linear closed loop control policy along trajectory.
- `Δ_trust_region`: Trust region radius.
- `x_all_new`: Updated all state vectors along trajectory (for output).
- `u_all_new`: Updated all control vectors along trajectory (for output).
- `l_cost_all_new`: Updated all cost vectors along trajectory (for output).

# Returns
- `x_all_new`: Updated all state vectors along trajectory.
- `u_all_new`: Updated all control vectors along trajectory.
- `l_cost_all_new`: Updated all cost vectors along trajectory.
- `ϕ_cost`: Phase cost.
- `ψ_constr`: Phase constraint.
"""
function forward_sweep_propagate(prob, x_all, u_all, t_all, p, β_all, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new, option) # Without reference trajectory
    # println("Forward Sweep Called!!")
    x_all_new .= 0.0
    x_all_new[:, 1] = prob.x0

    for k = 1:prob.n_stage
        dx = x_all_new[:, k] - x_all[:, k] # Difference between new and old state
        du = (u_all_new[:, k] + β_all[:, :, k] * dx) - u_all[:, k] # Difference between new and old control

        u_all_new[:, k] = u_all[:, k] + option.forward.safe_guard_param * Δ_trust_region / max(option.forward.safe_guard_param * Δ_trust_region, norm(du)) * du # New control

        # Propagate Trajectories
        x_all_new[:, k+1] = prob.model.dynamics_func(x_all_new[:, k], u_all_new[:, k], NaN, p)
        l_cost_all_new[k] = prob.model.stage_cost_func(x_all_new[:, k], u_all_new[:, k], NaN, p)[1]
    end
    ϕ_cost = prob.model.phase_cost_func(x_all_new[:, end], p)
    ψ_constr = prob.model.phase_constraint_func(x_all_new[:, end], p)

    return x_all_new, u_all_new, l_cost_all_new, ϕ_cost, ψ_constr
end

"""
Forward Sweep Calculation of Derivatives

# Arguments
- `prob`: HDDP problem definition.
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `df`: Dynamics function derivatives (for output).
- `dl`: Stage cost function derivatives (for output).
- `dϕ`: Phase cost function derivatives (for output).
- `dg`: Stage constraint function derivatives (for output).
- `dψ`: Phase constraint function derivatives (for output).

# Returns
- `df`: Dynamics function derivatives.
- `dl`: Stage cost function derivatives.
- `dϕ`: Phase cost function derivatives.
- `dg`: Stage constraint function derivatives.
- `dψ`: Phase constraint function derivatives.
"""
function forward_sweep_diff(prob, x_all, u_all, t_all, p, df::DiffFxup, dl::DiffLxup, dϕ::Diffϕx, dg::DiffGxup, dψ::Diffψx, option)
    df = prob.model.dynamics_func_diff(x_all, u_all, t_all, p, df)
    dl = prob.model.stage_cost_func_diff(x_all, u_all, t_all, p, dl)
    dϕ = prob.model.phase_cost_func_diff(x_all[:, end], p, dϕ)
    dg = prob.model.stage_constraint_func_diff(x_all, u_all, t_all, p, dg)
    dψ = prob.model.phase_constraint_func_diff(x_all[:, end], p, dψ)

    return df, dl, dϕ, dg, dψ
end