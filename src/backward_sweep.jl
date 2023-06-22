"""
    xnew,unew,cnew,sigmanew = backward_sweep(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function backward_sweep(prob,x_all,u_all,t_all,p,df,dl,dϕ,dg,dψ,expected_ΔJ,dv,α_all,β_all,γ_all,Δλ)
    # Initialization

    # Calculate constraints
    phase_constraint_func_diff(x_all[:,end], p, dψ)

    return expected_ΔJ, dv, α_all, β_all, γ_all, Δλ 
end