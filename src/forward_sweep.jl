"""
    xnew,unew,cnew,sigmanew = forward_sweep_propagate(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function forward_sweep_propagate(x0, u_all, p, Δ_trust_region)
    # println("Forward Sweep Called!!")
    return NaN, NaN, NaN, NaN, NaN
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