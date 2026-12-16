@testset "Propagation guards, linear input shapes and solver tolerances" begin
    H=HybridDifferentialDynamicProgramming
    D=H.Dynamics
    root=joinpath(@__DIR__,"../..","data")
    ini=load_trjdata_from_toml(joinpath(root,"lqr_traj_iniguess001.toml"))
    p=HDDP(LQR(),ini)
    for opt in ((;max_minor_iter=true),(;tol_feasible=Inf),(;tol_optimal=-1.),
                (;tol_optimal=NaN),(;forward=(;safe_guard_param=0.)),(;trust_region=(;Δ_ini=0.)),
                (;trust_region=(;Δ_min=0.)),(;trust_region=(;Δ_min=1.,Δ_max=.1)))
        @test_throws ArgumentError solve(p;is_silent=true,opt...)
    end
    for C in (LQR,DoubleIntegrator)
        for key in ("state_node","static_param","lagrange_multiplier")
            data=deepcopy(ini)
            only(data["phase"])[key][1]=Inf
            @test_throws ArgumentError HDDP(C(),data)
        end
        data=deepcopy(ini)
        only(data["phase"])["control_fwd"]=[zeros(1),zeros(1)]
        @test_throws DimensionMismatch HDDP(C(),data)
        @test_throws ArgumentError C(max_thrust=true)
        @test_throws ArgumentError ShootingPhase(C(),fill(true,1,2))
        a=ShootingPhase(C(),ones(1,2))
        f=MultiPhaseProblem([a],zeros(2,2);equalities=b->[true])
        @test_throws ArgumentError solve_shooting(f;is_silent=true)
        for B in ([-.1,.2],reshape([-.1,.2],2,1))
            model=C(b_mat=B)
            x=[1. 2. 3.;.5 -.6 .7]
            u=[.2 -.3]
            expected=model.params.a_mat*x[:,1:2]+vec(B)*u
            @test dynamics_func(model,x,u,0.,[])==expected
            @test dynamics_func(model,view(x,:,1:2),u,0.,[])==expected
            @test dynamics_func(model,view(x,:,2),view(u,:,2),0.,[])==expected[:,2]
            @test_throws DimensionMismatch dynamics_func(model,x[:,1],u[:],0.,[])
            @test_throws DimensionMismatch dynamics_func(model,x,zeros(2,3),0.,[])
            @test vec(stage_cost_func(model,x,u,0.,[]))==[H.stage_value(model,x,u,k,[]) for k in 1:2]
        end
    end
    for e in (NaN,Inf,0.,-1.,true)
        @test_throws ArgumentError DoubleIntegrator(eps=e)
    end
    @testset "Constant mass flow, singularity and reverse time" begin
        x=[1.,0.,0.,0.,.01,0.,1.]
        for stm in (true,false),native in (true,false)
            form=native ? :magnitude_relaxed_direction : :cartesian
            u=native ? [.5,1.,0.,0.] : [.5,0.,0.]
            prop=t->D.TwoBodyPropagator([x;u],(0.,t);μ=0.,g0=1.,isp=1.,max_thrust=1.,
                eps_mass_leak=0.,need_stm=stm,control_formulation=form)
            for t in (2.,3.)
                @test_throws D.PropagationError D.propagate(prop(t))
            end
            @test D.propagate(prop(-2.))[2][7,end] ≈ 2. atol=1e-11
        end
    end
end
