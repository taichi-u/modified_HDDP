using LinearAlgebra

"""
xnew,unew,cnew,sigmanew = forward_sweep_propagate(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function forward_sweep_propagate(prob, x_all, u_all, α_all, β_all, p, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new) # Without reference trajectory
    # println("Forward Sweep Called!!")
    x_all_new .= 0.0
    x_all_new[1,:] = prob.x0

    for i = 1:prob.n_stage
        dx = x_all_new[i,:] - x_all[i,:] # Difference between new and old state
        du = α_all[i,:] - β_all[i,:,:]*dx # Difference between new and old control
        u_all_new[i,:] = u_all[i,:] + prob.kwargs.safe_guard_param_2*Δ_trust_region/max(prob.kwargs.safe_guard_param_2*Δ_trust_region, norm(du)) * du # New control

        # Propagate Trajectories
        x_all_new[i+1,:] = dynamics_func(x_all_new[i,:],u_all_new[i,:],NaN,p)
        l_cost_all_new[i] = stage_cost_func(x_all_new[i,:],u_all_new[i,:],NaN,p)[1]
    end
    ϕ_cost = phase_cost_func(x_all_new[end,:],p)
    ψ_constr = phase_constraint_func(x_all_new[end,:],p)

    return x_all_new, u_all_new, l_cost_all_new, ϕ_cost, ψ_constr
end

function forward_sweep_propagate(x_all, u_all, β_all, p, Δ_trust_region) # With reference trajectory
    # println("Forward Sweep Called!!")
    return NaN, NaN, NaN, NaN, NaN # x_all, u_all, l_cost_all, ϕ_cost, ψ_constr
end

"""
xnew,unew,cnew,sigmanew = forward_sweep_diff(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function forward_sweep_diff()
    # println("Forward Sweep Called!!")
end