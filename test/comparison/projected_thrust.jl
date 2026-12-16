@testset "Projected thrust / Reference method" begin
    H = HybridDifferentialDynamicProgramming
    native = "magnitude_relaxed_direction"
    params = thrust_parameters
    x = [1.,.01,.2,.05,.95,-.2,1.]

    @testset "Thrust Jacobian at coast and under power" begin
        for C in (TwoBodyProblem, TwoBodySundman, DestinySpiral)
            m = C(;params..., control_formulation=native)
            for q in ([0.,.3,.5,.2],[.6,.3,.5,.2],[1.,0.,1.,0.])
                f = dynamics_func_diff(m,x,q,0,[],H.DiffFxup(7,4,0,1))
                Bw = iszero(q[1]) ? f.duu[:,1,2:4,1] : f.du[:,2:4,1]/q[1]
                B = hcat(f.dx[:,:,1],f.du[:,1,1]-Bw*q[2:4],Bw)
                @test Comparison.thrust_jacobian(m,x,q) ≈ B atol=1e-10
            end
        end
    end

    @testset "Projection and stationarity" begin
        for (s, expected) in (([-1.,0.,0.,0.],zeros(4)),
                ([.7,.1,.3,0.],[.7,.1,.3,0.]),([2.,0.,.5,0.],[1.,0.,.5,0.]),
                ([0.,0.,1.,0.],[.5,0.,.5,0.]),([1.5,0.,3.,4.],[1.,0.,.6,.8]))
            a,J = Comparison.project_thrust_cone(s)
            @test a ≈ expected
            @test norm(a[2:4]) <= a[1] + 1e-14
            @test first(Comparison.project_thrust_cone(a)) ≈ a
            v = [.1,.3,-.2,.5]
            finite_diff = (first(Comparison.project_thrust_cone(s+1e-5*v))-first(Comparison.project_thrust_cone(s-1e-5*v)))/2e-5
            @test J*v ≈ finite_diff atol=1e-8
        end
        @test Comparison.thrust_gap(zeros(4),[2.,0.,1.,0.]) == 0
        @test Comparison.thrust_gap(zeros(4),[1.,0.,3.,4.]) == 4
        @test Comparison.thrust_gap([1.,-.6,-.8,0.],[1.,3.,4.,0.]) ≈ 0 atol=1e-15
    end

    @testset "Reuse of the projection buffers" begin
        y=[.01,.02]
        K=reshape(cos.(1.:32.),2,16)
        v=[.2,.3,-.2,.3, 0.,0.,0.,0., 1.4,1.,.1,.1, .8,.2,.2,.1]
        b=ones(2)
        obj,z,r,M=Comparison.thrust_dual(y,v,K,b)
        s=v-K'*y
        @test r ≈ K*z-b
        @test obj ≈ dot(s,z)-dot(z,z)/2+dot(b,y)
        @test M ≈ M' atol=1e-14
        @test eigmin(Symmetric(M)) >= -1e-14
        for k in 1:4:length(v)
            j=k:k+3
            @test z[j] == first(Comparison.project_thrust_cone(s[j]))
        end
        @test Comparison.thrust_dual(y,v,K,b)==(obj,z,r,M)
        # Changing the next evaluation must not modify an earlier result.
        stored=copy(z)
        Comparison.thrust_dual(-y,-v,K,b)
        @test z == stored
    end

    @testset "Cold start and independent replay" begin
        m = TwoBodyProblem(control_formulation=native)
        path = joinpath(@__DIR__,"../..","data","twobody_traj_iniguess001.toml")
        p = HDDP(m,load_trjdata_from_toml(path))
        @test p.nᵤ == 4 && all(iszero,p.u_all_guess[1,:])
        st,t,z = solve_projected(p;is_silent=true)
        @test st == :solved
        @test last(t,:phase_constraint)[2] < 1e-10
        @test last(t,:stationarity_gap)[2] < 1e-10
        @test last(t,:cost)[2] ≈ phase_cost_func(m,z.x_all[:,end],p.p)
        @test count(values(t,:update)) == length(t[:state_step])
        @test maximum(stage_constraint_func(m,z.x_all,z.u_all,0,p.p)) < 1e-12
        @test count(iszero,z.u_all[1,:]) == 17
        @test z.x_all[7,end] ≈ 603.26413073 atol=1e-5
        h = thrust_history(m,z)
        @test maximum(h.magnitude_N) ≈ .5
        @test maximum(abs,h.magnitude_N-h.flow_equivalent_N) < 1e-10
        @test h.elapsed_s[end]/86400 ≈ 348.79
        @test all(iszero,h.mass_used_kg[iszero.(z.u_all[1,:])])
        @test sum(h.mass_used_kg) ≈ sum(h.predicted_mass_used_kg) atol=1e-9
        @test all(iszero,p.u_all_guess[1,:])
        again = HDDP(m,generate_trjdata(z))
        @test again.u_all_guess == z.u_all
        _,_,out = solve(again;max_minor_iter=0,is_silent=true)
        @test out.x_all ≈ z.x_all atol=1e-10
    end

    @testset "A nonfinite initial barrier cannot be a solution" begin
        m = DestinySpiral(control_formulation=native)
        ini = load_trjdata_from_toml(joinpath(@__DIR__,"../..","data","destiny_spiral_iniguess001.toml"))
        p = HDDP(m,ini)
        st,t,z = solve_projected(p;is_silent=true)
        @test st == :nonfinite_model
        @test all(isfinite,z.x_all)
        @test !only(values(t,:update))
        @test last(t,:cost)[2] == Inf
        @test last(t,:phase_constraint)[2] == norm(phase_constraint_func(m,z.x_all[:,end],z.p),Inf)
        @test z.u_all == p.u_all_guess
        @test all(==(p.x0[7]),z.x_all[7,:])
    end

    @testset "Sundman and spiral coast targets" begin
        for C in (TwoBodySundman,DestinySpiral)
            x0 = C==TwoBodySundman ? [1.,0.,0.,0.,1.,0.,1.] : [1.,0.,0.,0.,.9,.2,1.]
            target = C==TwoBodySundman ? [1.,1.] : 1.
            m = C(;params...,control_formulation=native,xf_target=target)
            for q in (zeros(4,8),repeat([.1,0.,.9,.1],1,8))
                st,t,z = solve_projected(thrust_problem(m,x0,q);is_silent=true)
                @test st == :solved
                @test last(t,:phase_constraint)[2] < 1e-10
                @test last(t,:stationarity_gap)[2] < 1e-10
                @test abs(x0[7]-z.x_all[7,end]) < 1e-10
            end
        end
    end
end
