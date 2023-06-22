"""
    xnew,unew,cnew,sigmanew = backward_sweep(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function backward_sweep(prob,df,dl,dϕ,expected_ΔJ,dv,α_all,β_all,γ_all,Δλ)
    # Initialization

    # Calculate constraints
    

    return expected_ΔJ, dv, α_all, β_all, γ_all, Δλ 
end