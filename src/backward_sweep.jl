using TensorOperations
using LinearAlgebra

"""
    xnew,unew,cnew,sigmanew = backward_sweep(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function backward_sweep(prob,x_all,u_all,t_all,   p,λ,df,dl,dϕ,dg,dψ,Δ_trust_region,expected_ΔJ,dv,α_all,β_all,γ_all,Δλ)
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
    @tensor dv.dxx[:,:,end][i,j] := dϕ.dxx[i,j] + dψ.dxx[k,i,j] * λ[k]
    dv.dλλ[:,:,end] .= 0.0
    dv.dxλ[:,:,end] .= dψ.dx'

    for k = prob.n_stage:-1:1
        # Principle of Optimality Vk(x) = Lk(x,u) + Vk+1(f(x,u))
        # Ref. Jacobson and Mayer's DDP book pp.103, and Lin and Arora's paper
        qx = dl.dx[:,k] + df.dx[:,:,k]'*dv.dx[:,k+1]
        qu = dl.du[:,k] + df.du[:,:,k]'*dv.dx[:,k+1]
        qλ = dv.dλ[:,k+1]
        @tensor Qxx[i,j] := dl.dxx[:,:,k][i,j] + dv.dxx[:,:,k+1][m,n]*df.dx[:,:,k][m,i]*df.dx[:,:,k][n,j] + dv.dx[:,k+1][l] * df.dxx[:,:,:,k][l,i,j]
        @tensor Quu[i,j] := dl.duu[:,:,k][i,j] + dv.dxx[:,:,k+1][m,n]*df.du[:,:,k][m,i]*df.du[:,:,k][n,j] + dv.dx[:,k+1][l] * df.duu[:,:,:,k][l,i,j]
        Qλλ = dv.dλλ[:,:,k+1]
        @tensor Qxu[i,j] := dl.dxu[:,:,k][i,j] + dv.dxx[:,:,k+1][m,n]*df.dx[:,:,k][m,i]*df.du[:,:,k][n,j] + dv.dx[:,k+1][l] * df.dxu[:,:,:,k][l,i,j]
        @tensor Qxλ[i,j] := dv.dxλ[:,:,k+1][l,j] * df.dx[:,:,k][l,i]
        @tensor Quλ[i,j] := dv.dxλ[:,:,k+1][l,j] * df.du[:,:,k][l,i]

        # Regularization
        Quu = 0.5*(Quu + Quu')
        Qλλ = 0.5*(Qλλ + Qλλ')

        # Compute Trust-region Coefficient
        Quu_reg, trqp_status = trustregion_quadprog(Quu,qu,Δ_trust_region)
        if trqp_status != :optimal
            is_success = false
            return is_success, expected_ΔJ, dv, α_all, β_all, γ_all, Δλ
        end

        # Compute Inverse
        eig_set = eigen(Quu_reg)
        s2 = eig_set.values
        s2_inv = 1.0 ./ s2
        s2_inv[s2.<prob.kwargs.ϵ_svd_trust_region] .= 0.0
        Quu_inv = eig_set.vectors * diagm(s2_inv) * (eig_set.vectors')

        # Calculate Quadratic Programming to Search Active Constraints

    end

    is_success = true
    return is_success, expected_ΔJ, dv, α_all, β_all, γ_all, Δλ 
end