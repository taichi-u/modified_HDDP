@testset "Bounded boundary and epoch decisions" begin
    H=HybridDifferentialDynamicProgramming
    model=LQR(a_mat=Matrix{Float64}(I,2,2),b_mat=[0.,1.])
    arc=ShootingPhase(model,zeros(1,2))
    function free_velocity(smax)
        s=StaticParameter(:v0,0.;lower=-1.,upper=smax)
        v=StaticParameter(:vf,0.;lower=-2.,upper=2.)
        MultiPhaseProblem([arc],[[0.,s],[0.,v]];objective=b->b.p.v0^2+(b.p.vf-2)^2)
    end
    # min s²+(v-2)²+2u² subject to v=s+2u. With s<=0.2,
    # the best remaining u is (2-0.2)/3.
    for (hi,s,v,u) in ((1.,.5,1.5,.5),(.2,.2,1.4,.6))
        f=free_velocity(hi)
        st,t,z=solve_shooting(f;is_silent=true,tol_optimal=1e-10)
        @test st==:solved
        @test z.parameters.v0 ≈ s atol=1e-9
        @test z.parameters.vf ≈ v atol=1e-9
        @test z.p ≈ [s,v] atol=1e-9
        @test z.nodes[1,:]==zeros(2)
        @test z.phases[1].u_all ≈ fill(u,1,2) atol=1e-9
        @test z.cost ≈ s^2+(v-2)^2+2u^2 atol=1e-10
        @test last(t,:phase_constraint)[2] == norm(z.residual,Inf) < 1e-11
        @test last(t,:stationarity_gap)[2] < 1e-10
        @test iszero(arc.controls)
    end
    # A static parameter can enter a nonlinear boundary function, independently
    # of the dynamics. Fixed nodes and fixed controls stay out of the QP.
    fixed=ShootingPhase(model,zeros(1,2);optimize_controls=false)
    q=StaticParameter(:q,1.5;lower=1.,upper=3.)
    separate=MultiPhaseProblem([fixed],zeros(2,2);parameters=[q],
        equalities=b->[b.p.q^2-4])
    st,t,z=solve_shooting(separate;is_silent=true)
    @test st == :solved
    @test z.parameters.q ≈ 2. atol=1e-9
    @test z.phases[1].policy.outcome == :fixed
    @test iszero(z.phases[1].u_all)
    @testset "A stationary row cannot amplify integration noise" begin
        q0=StaticParameter(:q,.02;lower=-1.,upper=1.,scale=1.)
        # The second Jacobian row 2q vanishes at the solution of q=0.
        # Offsets of either sign model roundoff in a propagated state.
        for offset in (0.,3e-15,-3e-15)
            f=MultiPhaseProblem([fixed],zeros(2,2);parameters=[q0],
                equalities=b->[b.p.q,b.p.q^2+offset])
            st,t,z=solve_shooting(f;is_silent=true,tol_feasible=1e-10,tol_optimal=1e-9)
            @test st==:solved
            @test abs(z.parameters.q) <= 1e-10
            @test norm(z.residual,Inf) <= 1e-10
            @test last(t,:stationarity_gap)[2] <= 1e-9
        end
        f=MultiPhaseProblem([fixed],zeros(2,2);parameters=[q0],
            equalities=b->[b.p.q,b.p.q^2+3e-7])
        st,t,z=solve_shooting(f;is_silent=true,tol_feasible=1e-10,max_minor_iter=18)
        @test st != :solved
        @test norm(z.residual,Inf) >= 3e-7
    end
    for bad in (() -> StaticParameter(:a,1.;lower=2.),
                () -> StaticParameter(:a,0.;scale=0.),
                () -> StaticParameter(:a,Inf),
                () -> StaticParameter(:a,0.;upper=0.,lower=0.),
                () -> StaticParameter(:a,true),
                () -> MultiPhaseProblem([fixed],zeros(2,2);parameters=[q,StaticParameter(:q,3.)]),
                () -> MultiPhaseProblem([fixed],zeros(2,2);parameters=[0.]),
                () -> MultiPhaseProblem([fixed],zeros(2,2);epoch_s=NaN),
                () -> ShootingPhase(model,ones(1,2);duration_s=2.),
                () -> solve_shooting(separate;tol_feasible=0.),
                () -> solve_shooting(separate;max_minor_iter=-1))
        @test_throws ArgumentError bad()
    end
    @test_throws DimensionMismatch MultiPhaseProblem([fixed],zeros(2,1))
    @test_throws DimensionMismatch ShootingPhase(model,zeros(2,1))
    bad=MultiPhaseProblem([fixed],zeros(2,2);objective=b->NaN)
    @test first(solve_shooting(bad;is_silent=true)) == :nonfinite_model
    for target in (0.,3.)
        f=MultiPhaseProblem([fixed],[[0.,0.],[0.,target]])
        s,t,z=solve_shooting(f;is_silent=true)
        @test s == (target==0 ? :solved : :no_progress)
        @test norm(z.residual,Inf)==target
        @test iszero(z.cost)
    end
end
