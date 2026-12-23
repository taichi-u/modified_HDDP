@testset "Multiple shooting and original HDDP" begin
    H=HybridDifferentialDynamicProgramming
    p = load_analytical_case("lqr").problem
    ref_status,_,ref=solve(p;is_silent=true,tol_feasible=1e-12,trust_region=(;Δ_ini=1e5))
    @test ref_status==:optimal
    # 39-step analytical solution. A, B imply Δx=0.0375 sum((39-k)u[k]).
    u=collect(19.:-1.:-19.)
    u .*= 10/(.0375*sum(abs2,u))
    @test vec(ref.u_all) ≈ u atol=1e-9
    @test sum(abs2,u) ≈ 14.3949617633828 atol=1e-11
    for dir in (:forward,:backward)
        for id in ("lqr", "bounded_lqr")
            shared = load_analytical_case(id).problem
            limit = shared.model.params.max_thrust
            a = ShootingPhase(shared; direction = dir)
            f = MultiPhaseProblem([a], [shared.x0, shared.model.params.xf_target])
            s,t,z=solve_shooting(f;is_silent=true)
            @test s==:solved && norm(z.residual,Inf)<1e-9
            @test maximum(abs,z.phases[1].u_all) <= limit
            @test z.phases[1].policy.direction == dir
            if limit > 1.
                @test vec(z.phases[1].u_all) ≈ u atol=1e-10
                @test z.phases[1].x_all ≈ ref.x_all atol=1e-9
            else
                @test z.cost ≈ 14.8450768555116 atol=1e-10
            end
        end
        infeasible=MultiPhaseProblem([ShootingPhase(LQR(max_thrust=.5),zeros(1,39);
                    direction=dir)],[p.x0,zeros(2)])
        s,t,z=solve_shooting(infeasible;is_silent=true,max_minor_iter=8)
        @test s!=:solved && norm(z.residual,Inf)>1e-3
        @test maximum(abs,z.phases[1].u_all) <= .5
    end
    for pair in ((:forward,:forward),(:forward,:backward),(:backward,:forward),(:backward,:backward))
        phases=[ShootingPhase(LQR(),zeros(1,n);direction=d) for (d,n) in zip(pair,(20,19))]
        mid=[StaticParameter(:x,-4.),StaticParameter(:v,1.)]
        f=MultiPhaseProblem(phases,[p.x0,mid,zeros(2)])
        st,t,z=solve_shooting(f;is_silent=true,tol_optimal=1e-10)
        @test st == :solved
        @test z.cost ≈ sum(abs2,u) atol=1e-10
        @test z.nodes[:,2] ≈ ref.x_all[:,21] atol=1e-9
        @test z.nodes[:,1] == p.x0 && z.nodes[:,3] == zeros(2)
        @test z.phases[1].x_all[:,end] ≈ z.phases[2].x_all[:,1] atol=1e-10
        @test vec(hcat((a.u_all for a in z.phases)...)) ≈ u atol=1e-9
        @test norm(z.residual,Inf) < 1e-10
        for (i,a) in enumerate(z.phases)
            snap=a.policy
            @test snap.λ_ref == z.λ && snap.p == z.p
            @test size(snap.γ_all)==(1,4,size(a.u_all,2))
            @test iszero(snap.γ_all[:,i==1 ? (3:4) : (1:2),:])
            @test norm(snap.γ_all)>0 && norm(snap.β_all)>0
            col = pair[i]==:backward ? 2 : 1
            @test policy_delta(snap,1,snap.x_ref[:,col])==snap.α_all[:,1]
            @test norm(snap.α_all,Inf) < 1e-8
        end
        st0,_,plain=solve_shooting(f;is_silent=true,tol_optimal=1e-10,record_policy=false)
        @test st0==st && plain.p==z.p && all(a->isnothing(a.policy),plain.phases)
    end
    # Three stages with independent control costs, equal total velocity change.
    # At the optimum w_i*u_i is constant.
    arcs=[ShootingPhase(LQR(cu=w,a_mat=Matrix{Float64}(I,2,2),b_mat=[0.,1.]),
            zeros(1,1);direction=d) for (w,d) in zip((1.,2.,4.),(:forward,:backward,:forward))]
    f=MultiPhaseProblem(arcs,[[0.,0.],[0.,StaticParameter(:a,0.)],
        [0.,StaticParameter(:b,0.)],[0.,1.]])
    st,t,z=solve_shooting(f;is_silent=true)
    @test st==:solved
    @test z.p ≈ [4/7,6/7] atol=1e-7
    @test [only(x.u_all) for x in z.phases] ≈ [4/7,2/7,1/7] atol=1e-7
    @test z.cost ≈ 4/7 atol=1e-10
end
