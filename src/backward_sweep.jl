using TensorOperations
"""
    xnew,unew,cnew,sigmanew = backward_sweep(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function backward_sweep(prob,x_all,u_all,t_all,p,λ,df,dl,dϕ,dg,dψ,Δ_trust_region,expected_ΔJ,dv,α_all,β_all,γ_all,Δλ)
    # Initialization
    expected_ΔJ .= 0.0
    dv.dx .= 0.0
    dv.dλ .= 0.0
    dv.dxx .= 0.0
    dv.dλλ .= 0.0
    dv.dxλ .= 0.0
    α_all .= 0.0
    β_all .= 0.0
    γ_all .= 0.0
    
    # Calculate Constraint
    g = stage_constraint_func(x_all,u_all,t_all,p)
    ψ = phase_constraint_func(x_all[:,end],p)

    # Set terminal Condition
    dv.dx[:,end] .= dϕ.dx + (dψ.dx')*λ
    dv.dλ[:,end] .= ψ
    @tensor dv_dxx_[i,j] := dϕ.dxx[i,j] + dψ.dxx[k,i,j] * λ[k]
    dv.dxx[:,:,end] .= dv_dxx_
    dv.dλλ[:,:,end] .= 0.0
    dv.dxλ[:,:,end] .= dψ.dx'

    return expected_ΔJ, dv, α_all, β_all, γ_all, Δλ 
end