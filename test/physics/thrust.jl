@testset "Selectable low-thrust coordinates" begin
    H = HybridDifferentialDynamicProgramming
    D = H.Dynamics
    native = "magnitude_relaxed_direction"
    params = thrust_parameters
    x = [1.,.01,.2,.05,.95,-.2,1.]
    controls = [0. .6 0. .8; 1. .3 0. -.4; 0. .4 0. -.5; 0. 0. 1. 0.]

    @testset "Physical forces and bounds" begin
        F = [.1 0. 0.; 0. 0. -.05; 0. 0. 0.]
        q = throttle_controls(F,.1)
        @test q == [1. 0. .5; 1. 1. 0.; 0. 0. -1.; 0. 0. 0.]
        @test throttle_controls(zeros(3,2),.1) == repeat([0.,1.,0.,0.],1,2)
        @test_throws ArgumentError throttle_controls(F,.09)
        @test_throws ArgumentError throttle_controls(F,0.)
        @test_throws ArgumentError throttle_controls(fill(NaN,3,2),.1)
        @test_throws DimensionMismatch throttle_controls(q,.1)
        @test_throws ArgumentError TwoBodyProblem(control_formulation="unknown")
        @test_throws ArgumentError TwoBodyProblem(control_formulation=native,max_thrust=0.)
        @test_throws ArgumentError TwoBodyProblem(dm_eps=0.)
        @test_throws ArgumentError TwoBodyProblem(dm_eps=-1.,control_formulation=native)
        @test_throws ArgumentError TwoBodyProblem(msf=0.)
        @test_throws ArgumentError TwoBodyProblem(Δt=-.01)
        @test_throws ArgumentError TwoBodySundman(Δν=NaN)
        @test_throws ArgumentError TwoBodySundman(Δν=0.)
        @test_throws ArgumentError DestinySpiral(barrier_param=0.)
        @test_throws ArgumentError DestinySpiral(μ=-1.)
        for C in (TwoBodyProblem,TwoBodySundman,DestinySpiral)
            m = C(;params..., control_formulation=:magnitude_relaxed_direction)
            legacy = C(;params...)
            @test m.params.dm_eps == 0.
            @test legacy.params.control_formulation == "cartesian"
            @test m.num_stage_constraints == 3
            @test legacy.num_stage_constraints == 1
            @test thrust_problem(m,x,F).u_all_guess == q
            @test cartesian_thrust(m,q) == F
            @test cartesian_thrust(legacy,F) == F
            @test thrust_problem(m,x,controls).u_all_guess == controls
            @test_throws DimensionMismatch thrust_problem(legacy,x,controls)
            @test_throws ArgumentError thrust_problem(m,x,fill(NaN,4,2))
            @test_throws ArgumentError thrust_problem(m,x,fill(-.1,4,2))
            @test_throws ArgumentError thrust_problem(m,x,ones(4,2))
            @test_throws ArgumentError dynamics_func(m,x,[-.1,0.,0.,0.],NaN,[])
            @test_throws DimensionMismatch dynamics_func(m,x,zeros(3),NaN,[])
            @test H.project_control!(m,[-1.,3.,4.,0.]) ≈ [0.,.6,.8,0.]
            @test H.project_control!(m,[2.,.3,.4,0.]) == [1.,.3,.4,0.]
            @test H.controls_feasible(m,controls,0.)
            @test !H.controls_feasible(m,ones(4,1),1e-12)
            @test all(stage_constraint_func(m,x,controls,0,[]) .<= 0)
            dg = stage_constraint_func_diff(m,x,controls,0,[],H.DiffGxup(7,4,0,3,4))
            for (j,u) in enumerate(eachcol(controls))
                ad = ForwardDiff.jacobian(a -> vec(stage_constraint_func(m,x,a,0,[])), u)
                @test dg.du[:,:,j] == ad
            end
        end
    end

    @testset "Mass balance including coasts and slack" begin
        for C in (TwoBodyProblem, TwoBodySundman, DestinySpiral), form in ("cartesian",native)
            m = C(; params..., control_formulation=form)
            F = .1 .* controls[1:1,:] .* controls[2:4,:]
            p = thrust_problem(m,x,form==native ? controls : F)
            st,t,z = solve(p; max_minor_iter=0, is_silent=true)
            @test st == :max_iterations
            @test isempty(keys(t))
            @test z.u_all == p.u_all_guess
            history = thrust_history(m,z)
            @test history.components_N ≈ 10 .* F
            @test history.magnitude_N ≈ 10 .* norm.(eachcol(F))
            @test length(history.elapsed_s) == 5
            @test all(>(0),diff(history.elapsed_s))
            @test history.mass_used_kg ≈ history.predicted_mass_used_kg atol=1e-10
            @test z.x_all[7,end] < z.x_all[7,1]
            if form == native
                @test history.mass_used_kg[[1,3]] == [0.,0.]
                @test history.flow_equivalent_N ≈ controls[1,:]
                @test history.flow_equivalent_N[2] ≈ 2*history.magnitude_N[2]
                @test all(diff(z.x_all[7,:]) .<= 0)
                @test all(isfinite,z.x_all)
            else
                @test all(>(0),history.mass_used_kg)
            end
            if C == TwoBodyProblem
                @test history.elapsed_s ≈ 5000 .* (0:4)
            else
                @test !isapprox(diff(history.elapsed_s), fill(5000.,4))
            end
        end
        # For a tight direction both laws agree when Cartesian smoothing
        # is explicitly disabled for nonzero thrust.
        for P in (D.TwoBodyPropagator,D.TwoBodySundmanPropagator)
            u = [.4,.6,.8,0.]
            a = P([x;u],(0.,.1); μ=1.,g0=980.,isp=.02,max_thrust=.1,control_formulation=native)
            b = P([x;.1*u[1]*u[2:4]],(0.,.1); μ=1.,g0=980.,isp=.02,eps_mass_leak=0.)
            @test D.propagate(a)[2][1:7,end] ≈ D.propagate(b)[2][1:7,end] atol=1e-11
            @test_throws ArgumentError P([x;zeros(3)],(0.,.1);eps_mass_leak=0.)
            @test_throws DimensionMismatch P([x;zeros(3)],(0.,.1);control_formulation=native,max_thrust=.1)
        end
    end

    @testset "Sundman time of flight on a coasting ellipse" begin
        # a=1, e=0.6, μ=1. Start at periapsis. At ν=π/2, cos(E)=e.
        # Kepler's equation gives the exact time to each quarter turn.
        e = 0.6
        quarter = acos(e) - e*sqrt(1-e^2)
        start = [1-e,0.,0.,0.,sqrt((1+e)/(1-e)),0.,1.]
        m = TwoBodySundman(;params...,Δν=π/2,control_formulation=native)
        p = thrust_problem(m,start,zeros(4,4))
        _,_,z = solve(p;max_minor_iter=0,is_silent=true)
        original = copy(z.x_all)
        t = thrust_history(m,z)
        exact = [0.,quarter,π,2π-quarter,2π] .* m.params.tsf
        @test maximum(abs,t.elapsed_s-exact) < 1e-5
        @test all(iszero,t.mass_used_kg)
        @test all(iszero,t.predicted_mass_used_kg)
        @test z.x_all == original
        # The clock is independent of intermediate output rounding.
        z.x_all[1,2] += 1e-6
        @test thrust_history(m,z).elapsed_s == t.elapsed_s
    end

    @testset "Variational equations at coast and under power" begin
        for (P,rhs!,augmented!) in
                ((D.TwoBodyPropagator,D.eom_tbp!,D.eom_tbp_with_stm!),
                 (D.TwoBodySundmanPropagator,D.eom_tbp_sundman!,D.eom_tbp_with_stm_sundman!))
            for u in (zeros(3), [.01,-.02,.03], [0.,.3,.2,.1], [.5,.2,.1,.5])
                y = [x;u]
                n = length(y)
                form = n == 11 ? native : "cartesian"
                arc = P(y,(0.,.05); μ=1., g0=980., isp=.02, max_thrust=.1, control_formulation=form)
                vectorfield = function (a)
                    dy = similar(a)
                    rhs!(dy,a,arc.kwargs,0.)
                    return dy
                end
                y0 = [y; vec(Matrix{Float64}(I,n,n)); zeros(n^3)]
                v = similar(y0)
                augmented!(v,y0,arc.kwargs,0.)
                J = ForwardDiff.jacobian(vectorfield,y)
                Q = ForwardDiff.jacobian(w -> ForwardDiff.jacobian(vectorfield,w),y)
                @test v[1:n] ≈ vectorfield(y)
                @test v[n+1:n+n^2] ≈ vec(J) atol=1e-13
                @test v[n+n^2+1:end] ≈ vec(Q) atol=1e-12
                ts,X,A,B = D.propagate(arc)
                @test size(A) == (n,n,length(ts))
                @test size(B) == (n,n,n,length(ts))
                @test all(isfinite,B)
                @test X[8:end,end] == u
                if n == 11 && u[1] == 0
                    @test all(==(x[7]),X[7,:])
                end
            end
        end
        for C in (TwoBodyProblem, TwoBodySundman, DestinySpiral)
            m = C(;params..., control_formulation=native)
            for q in ([0.,.3,.5,.2],[.6,.3,.5,.2],[1.,0.,1.,0.])
                f = dynamics_func_diff(m,x,q,0,[],H.DiffFxup(7,4,0,1))
                @test f.duu[:,1,2:4,1] ≈ f.duu[:,2:4,1,1] atol=1e-11
                if q[1] == .6
                    # Finite differences of the integrated mixed derivatives.
                    h = 1e-3
                    E = Matrix{Float64}(I,4,4)
                    for j in 2:4
                        eval_at(a,b) = dynamics_func(m,x,q + a*h*E[:,1] + b*h*E[:,j],0,[])
                        mixed = (eval_at(1,1)-eval_at(1,-1)-eval_at(-1,1)+eval_at(-1,-1))/(4h^2)
                        @test mixed ≈ f.duu[:,1,j,1] atol=1e-8
                    end
                end
            end
        end
    end

    @testset "Bounded step for a nearly singular trust-region problem" begin
        # Numerically positive Cholesky factors can still give an almost
        # singular normal matrix. The trust-region step must stay bounded.
        opt = (; κ_easy=1e-3, λ_max=1e25, max_iter=1000)
        A = [1. 0.; 0. 1e-32]
        B,st,step = H.trustregion_quadprog(A,[0.,1.],1.,opt)
        @test st == :optimal
        @test norm(step) ≈ 1.
        @test B*step ≈ [0.,-1.]
    end

    @testset "Zero initial thrust and invalid solver settings" begin
        m = TwoBodyProblem(control_formulation=native)
        path = joinpath(@__DIR__,"../..","data","twobody_traj_iniguess001.toml")
        p = HDDP(m,load_trjdata_from_toml(path))
        @test p.nᵤ == 4 && all(iszero,p.u_all_guess[1,:])
        @test_throws ArgumentError solve(p;is_silent=true,throttle_step="typo")
        @test_throws ArgumentError solve(p;is_silent=true,trust_region=(Δ_ini=0.,))
        @test_throws ArgumentError solve(p;is_silent=true,trust_region=(Δ_ini=-1.,))
        st,t,z = solve(p;is_silent=true,max_minor_iter=1)
        @test st == :max_iterations
        @test length(t[:update]) == 1
        @test last(t,:phase_constraint)[2] > 1e-10
    end
end
