using TensorOperations
using LinearAlgebra
using SparseArrays
using Logging
using OSQP

"""
    xnew,unew,cnew,sigmanew = backward_sweep(traj_new, x0,u,x,α,f,costfun,lims,diff)
# Arguments
- α: step size (αk is applied to old trajectory)
- diff: function to determine difference `diff(xnew[:,i], x[:,i])`
- f: forward dynamics `x(k+1)  = f(x(k), u(k), k)`
- `cnew = costfun(xnew, unew)`
"""
function backward_sweep(prob,model_quadprog,x_all,u_all,t_all,p,λ,Δx_all,df,dl,dϕ,dg,dψ,Δ_trust_region,expected_ΔJ,dv,α_all,β_all,γ_all,Δλ)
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
        @tensor qxx[i,j] := dl.dxx[:,:,k][i,j] + dv.dxx[:,:,k+1][m,n]*df.dx[:,:,k][m,i]*df.dx[:,:,k][n,j] + dv.dx[:,k+1][l] * df.dxx[:,:,:,k][l,i,j]
        @tensor quu[i,j] := dl.duu[:,:,k][i,j] + dv.dxx[:,:,k+1][m,n]*df.du[:,:,k][m,i]*df.du[:,:,k][n,j] + dv.dx[:,k+1][l] * df.duu[:,:,:,k][l,i,j]
        qλλ = dv.dλλ[:,:,k+1]
        @tensor qxu[i,j] := dl.dxu[:,:,k][i,j] + dv.dxx[:,:,k+1][m,n]*df.dx[:,:,k][m,i]*df.du[:,:,k][n,j] + dv.dx[:,k+1][l] * df.dxu[:,:,:,k][l,i,j]
        @tensor qxλ[i,j] := dv.dxλ[:,:,k+1][l,j] * df.dx[:,:,k][l,i]
        @tensor quλ[i,j] := dv.dxλ[:,:,k+1][l,j] * df.du[:,:,k][l,i]

        # Regularization
        quu = 0.5*(quu + quu')
        qλλ = 0.5*(qλλ + qλλ')

        # Compute Trust-region Coefficient
        quu_reg, trqp_status, _ = trustregion_quadprog(quu,qu,Δ_trust_region)
        if trqp_status != :optimal
            is_success = false
            return is_success, expected_ΔJ, dv, α_all, β_all, γ_all, Δλ
        end

        # Compute Inverse
        eig_set = eigen(quu_reg)
        s2 = eig_set.values
        s2_inv = 1.0 ./ s2
        s2_inv[s2.<prob.kwargs.ϵ_svd_trust_region] .= 0.0
        quu_inv = eig_set.vectors * diagm(s2_inv) * (eig_set.vectors')

        # Calculate Quadratic Programming to Search Active Constraints
        qp_pmat = sparse(quu_reg)
        qp_qvec = qu
        qp_amat = sparse(dg.du[:,:,k].+prob.kwargs.near_zero_s)
        qp_ub = -g[:,k]
        OSQP.setup!(model_quadprog; P=qp_pmat, q=qp_qvec, A=qp_amat, u=qp_ub, verbose=prob.kwargs.quadprog_verbose)
        results = OSQP.solve!(model_quadprog)
        
        if results.info.status != :solved
            is_success = false
            @warn "OSQP solver failed to solve QP problem at k = "*string(k)*" with status :"*string(results.info.status)
            return is_success, expected_ΔJ, dv, α_all, β_all, γ_all, Δλ
        else
            is_success = true
        end

        # Identification of Active Constraints
        ind = results.y .> prob.kwargs.near_zero_l
        g_active = g[ind,k]
        dgdx_active = dg.dx[ind,:,k]
        dgdu_active = dg.du[ind,:,k]

        # Find control law
        if sum(ind)>0
            # There is active constraint
            g_mat_ = ((dgdu_active*(quu_inv*dgdu_active'))\dgdu_active)*quu_inv
            k_mat_ = quu_inv*(Matrix{Float64}(prob.m,prob.m) - dgdu_active'*g_mat_)
            α_k = -k_mat_*qu - g_mat_'*g_active*(Δ_trust_region/maximum(Δ_trust_region, norm(g_mat_'*g_active)))
            β_k = -k_mat_*qxu' - g_mat_'*dgdx_active
            γ_k = -k_mat_*quλ'
        else
            # There is no active Constraint
            α_k = -quu_inv*qu
            β_k = -quu_inv*qxu'
            γ_k = -quu_inv*quλ'
        end
    
        # Substitute Control Law
        β_k = prob.kwargs.safe_guard_param_1 * norm(α_k + prob.kwargs.near_zero_s) / maximum(prob.kwargs.safe_guard_param_1*norm(α_k + prob.kwargs.near_zero_s), norm(β_k*Δx_all[:,k])) * β_k # Lantoine et al. 2012, Part 2, Eq.(8)
        α_all[:,k] = α_k
        β_all[:,:,k] = β_k
        γ_all[:,:,k] = γ_k

        # Update Cost-to-go Approximation
        # See Jacobson and Mayne's DDP book p.107
        expected_ΔJ[:,k] = [qu'*α_k; 0.5*α_k'*quu*α_k]
        dv.dx[:,k] = qx + β_k'*qu + qxu*α_k + β_k'*quu*α_k
        dv.dλ[:,k] = qλ + γ_k'*qu + qxλ*α_k + γ_k'*quu*α_k
        dv.dxx[:,:,k] = qxx + qxu*β_k + β_k'*qxu' + β_k'*quu*β_k
        dv.dxλ[:,:,k] = qxλ + qxu*γ_k + β_k'*quλ + β_k'*quu*γ_k
        dv.dλλ[:,:,k] = qλλ + quλ'*γ_k + γ_k'*quλ + γ_k'*quu*γ_k
        
        # Regularization
        dv.dxx[:,:,k] = 0.5*(dv.dxx[:,:,k] + dv.dxx[:,:,k]')
        dv.dλλ[:,:,k] = 0.5*(dv.dλλ[:,:,k] + dv.dλλ[:,:,k]')

    end

    # Update Lagrange (Calculate Δλ)
    if is_success
        qλλ_reg, trqp_status, Δλ = trustregion_quadprog(-qλλ,-qλ,Δ_trust_region*prob.kwargs.trust_region_scaling_for_λ)
        if trqp_status != :optimal
            is_success = false
            Δλ = zeros(prob.nλ)
        end
    else
        Δλ = zeros(prob.nλ)
    end

    expected_ΔJ[:,end] = [qλ'*Δλ; 0.5*Δλ'*qλλ*Δλ]

    return is_success, expected_ΔJ, dv, α_all, β_all, γ_all, Δλ 
end



# ## Find Control Law
# if ~isempty(Gval_active)
#     # There is active constraint
#     dGduS  = ((dG_act.du*(Quu2inv*dG_act.du'))\dG_act.du)*Quu2inv;
# #         u_opt  = - (Quu2inv*(eye(iDDPpar.m) - dG_act.du'*dGduS)) * [qu1,         Qxu2',  Qup2  ] ...
# #             - dGduS.'                                       * [Gval_active, dG_act.dx, dG_act.dp];
#     u_opt  = - (Quu2inv*(eye(iDDPpar.m) - dG_act.du'*dGduS)) * [qu1,         Qxu2',  Qun2  ] ...
#         - dGduS.'                                       * [Gval_active*(trDel/max(trDel,norm(dGduS.'*Gval_active))),...
#         dG_act.dx, zeros(length(ind),iDDPpar.s)];
#     ALPk   = u_opt(1:iDDPpar.m,1);
#     BETk   = u_opt(1:iDDPpar.m,2:1+iDDPpar.n);
#     GAMk   = u_opt(1:iDDPpar.m,2+iDDPpar.n:end);
#     #       CSeq.Lambda(1:size(Gval_active,1),:,k) = ...
#     #                - dGduS                            * [qu1,         Qxu2reg',  Qup2reg  ] ...
#     #                + (dG_act.du*(Quu2reg\dG_act.du')) \ [Gval_active, dG_act.dx, dG_act.dp];
# else
#     # There is no active constraint
#     u_opt  = -Quu2inv*[qu1, Qxu2', Qun2];
#     ALPk   = u_opt(1:iDDPpar.m,1);
#     BETk   = u_opt(1:iDDPpar.m,2:1+iDDPpar.n);
#     GAMk   = u_opt(1:iDDPpar.m,2+iDDPpar.n:end);
# end

# ## Substitute Control Sequence
# BETk                = iDDPOp.sfgEta1*norm(ALPk+iDDPOp.nearZeroS)/max(iDDPOp.sfgEta1*norm(ALPk+iDDPOp.nearZeroS),norm(BETk*X.dXp(:,k)))*BETk;
# CSeq.Alp(:,k)       = ALPk;
# CSeq.Bet(:,:,k)     = BETk;
# CSeq.Gam(:,:,k)     = GAMk;

# #    ## Calculate Static Control
# #    if k==1; break; end;

# ## update cost-to-go approximation
# # See Jacobson and Mayer's DDP book pp.107
# ER.U(:,k) = [qu1'*ALPk; 0.5*ALPk'*Quu2*ALPk];

# # * 'Coz actual value for ALPk has not been determined yet (until f_pass)
# dV.dx(:,k)     = qx1  + BETk'*qu1  + Qxu2 *ALPk  + BETk'*Quu2*ALPk;
# dV.dn(:,k)     = qn1  + GAMk'*qu1  + Qun2'*ALPk  + GAMk'*Quu2*ALPk;
# dV.dxn(:,:,k)  = Qxn2 + Qxu2 *GAMk + BETk'*Qun2  + BETk'*Quu2*GAMk;
# dV.dxx(:,:,k)  = Qxx2 + Qxu2 *BETk + BETk'*Qxu2' + BETk'*Quu2*BETk;
# dV.dnn(:,:,k)  = Qnn2 + Qun2'*GAMk + GAMk'*Qun2  + GAMk'*Quu2*GAMk;

# ## Regularization
# dV.dxx(:,:,k)  = 0.5*(dV.dxx(:,:,k) + dV.dxx(:,:,k).');
# dV.dnn(:,:,k)  = 0.5*(dV.dnn(:,:,k) + dV.dnn(:,:,k).');

# #     ## Debug
# #     figure;
# #     x  = linspace(-trDel,trDel,200);
# #     y  = 0.5*Quu2*x.^2 + qu1*x;
# #     ys = 0.5*Quu2*s.^2 + qu1*s;
# #     y1 = 0.5*Quu2reg*x1.^2 + qu1*x1;
# #     y2 = 0.5*Quu2reg*x.^2 + qu1*x;
# #     ya = 0.5*Quu2reg*ALPk.^2 + qu1*ALPk;
# #     plot(x,y,'m-', x,y2, 'c-', s,ys, 'r*', ALPk, ya,'bo', x1, y1, 'gs',...
# #         [+1.0-X.Ut(1,k), +1.0-X.Ut(1,k)], [min(y),max(y)], 'k--',...
# #         [-1.0-X.Ut(1,k), -1.0-X.Ut(1,k)], [min(y),max(y)], 'k--' );
# #     grid on;
# #     xlim([-trDel, trDel]);
# end

# #--------------------------------------------------------------------------
# ## Update Lagrange Multiplier: Calculate dNu
# #--------------------------------------------------------------------------
# if diverge==0
# ## Compute
# [~,flg_pdef(end)] = chol(-Qnn2,'lower');

# ## Compute Trust-region Subproblem
# [ Qnn2reg, diverge, gam, dNu ] = iDDPcore_trqp( -Qnn2, -qn1, trDel*iDDPOp.trDelScaleNu );
# end
# if diverge~=0; dNu = zeros(iDDPpar.s,1); end;
# ER.U(:,end) = [qn1'*dNu; 0.5*(dNu.')*Qnn2*dNu];

# # #--------------------------------------------------------------------------
# # ## For k = 1: Update Static/Dynamic Control: Calculate dUt, dPs
# # #--------------------------------------------------------------------------
# # k = 1;
# #
# # ## Compute Trust-region Coefficient gamma
# # [V_t,S_t] = eig(Quu2);
# # options = optimoptions('fsolve','Display','none');
# # [gam,fval,exitflag] = fsolve(@(gam_t)fun_t(V_t,S_t,eye(iDDPpar.m),qu1,trCoef,gam_t),0.0,options);
# # if exitflag~=1; warning(['DDP: Computation of gamma fails at k=',num2str(k),': fval=',num2str(fval),'.']); end
# #
# # ## Regulation
# # Quu2reg = Quu2 + gam*eye(iDDPpar.m);
# #
# # #Quupp = [Quu2reg,Qup2; Qup2',Qpp2];
# # Quupp2ex = [ Quu2reg,   Qup2,   dG_act.du';...
# #              Qup2',     Qpp2,   dG_act.dp';...
# #              dG_act.du, dG_act.dp, zeros(size(Gval_active,1),size(Gval_active,1))...
# #            ];
# #
# # ## Find Control Law
# # if iDDPgen.PsUpdate
# #     dup        = -Quupp2ex\[qu1; qp1; Gval_active]; # ALPk = Vuu^(-1)*d4, BETk = Vuu^(-1)*VuxF
# #     dup        = dup(1:iDDPpar.m+iDDPpar.l,:);
# #     #dup        = -Duupp\[du1; dp1]; # ALPk = Vuu^(-1)*d4, BETk = Vuu^(-1)*VuxF
# #     ALPk       = dup(1:iDDPpar.m,:);
# #     CSeq.Alp(:,k)  = ALPk;
# #     dPs = dup(iDDPpar.m+1:iDDPpar.m+iDDPpar.l,:);
# #
# #     ## update cost-to-go approximation
# #     # See Jacobson and Mayer's DDP book pp.107
# #     ER.U = ER.U + [qu1;qp1]'*dup + 0.5*dup'*[Quu2 Qup2; Qup2' Qpp2]*dup;
# # else
# #     ER.U = ER.U + qu1'*ALPk + 0.5*ALPk'*Quu2*ALPk;
# # end
# #
# # ## update cost-to-go approximation
# # dV.dx(:,k)     = qx1  + BETk'*qu1  + Qxu2 *ALPk  + BETk'*Quu2*ALPk;
# # dV.dp(:,k)     = qp1  + GAMk'*qu1  + Qup2'*ALPk  + GAMk'*Quu2*ALPk;
# # dV.dxp(:,:,k)  = Qxp2 + Qxu2 *GAMk + BETk'*Qup2  + BETk'*Quu2*GAMk;
# # dV.dxx(:,:,k)  = Qxx2 + Qxu2 *BETk + BETk'*Qxu2' + BETk'*Quu2*BETk;
# # dV.dpp(:,:,k)  = Qpp2 + Qup2'*GAMk + GAMk'*Qup2  + GAMk'*Quu2*GAMk;
# #
# # ## Regularization
# # dV.dxx(:,:,k)  = 0.5*(dV.dxx(:,:,k) + dV.dxx(:,:,k)');
# # dV.dpp(:,:,k)  = 0.5*(dV.dpp(:,:,k) + dV.dpp(:,:,k)');

# end