@testset "Chronological controls, signed dynamics and free time" begin
    H=HybridDifferentialDynamicProgramming
    model=TwoBodyProblem(lsf=1.,tsf=1.,msf=1.,μ=0.,max_thrust=.001,
        control_formulation=:magnitude_relaxed_direction,isp=10.,g0=1.)
    # Noncommuting commands catch accidental reversal of the stored columns.
    commands=[.5 .6; 1. -.8; 0. .6; 0. 0.]
    epoch=StaticParameter(:launch,99.;scale=2.)
    T=StaticParameter(:duration,1.2;lower=.01)
    m0=StaticParameter(:m0,9.9;scale=.1,lower=1.)
    mf=StaticParameter(:mf,9.8;scale=.1,lower=1.)
    x0=[1.,0.,0.,1.,0.,0.,m0]
    xf=[StaticParameter(:x,4.;scale=.1),StaticParameter(:y,0.;scale=.01),0.,
        StaticParameter(:vx,1.;scale=.001),StaticParameter(:vy,0.;scale=.001),0.,mf]
    runs=MultiPhaseTrajectory[]
    for dir in (:forward,:backward)
        arc=ShootingPhase(model,commands;direction=dir,duration_s=T,optimize_controls=false)
        f=MultiPhaseProblem([arc],[x0,xf];epoch_s=epoch,
            equalities=b->[b.epoch_s[end]-103.,b.p.m0-10.,b.p.launch-100.])
        st,t,z=solve_shooting(f;is_silent=true)
        push!(runs,z)
        @test st==:solved
        @test z.epoch_s ≈ [100.,103.] atol=1e-10
        @test z.parameters.duration ≈ 3. atol=1e-10
        @test z.parameters.m0 ≈ 10. atol=1e-10
        # Each burn lasts 1.5 seconds. The velocity increment is the exact
        # rocket equation integrated in the direction of each segment.
        mass=[10.; 10 .- cumsum(1.5*.001/10 .* commands[1,:])]
        dv=10 .* commands[2:4,:] * log.(mass[1:2]./mass[2:3])
        @test z.parameters.mf ≈ mass[end] atol=1e-11
        @test z.nodes[4:6,2] ≈ [1.,0.,0.]+dv atol=1e-11
        @test z.phases[1].x_all[7,:] ≈ mass atol=1e-11
        @test z.phases[1].u_all == commands
        @test z.phases[1].policy.direction == dir
        @test reference_control(model,z.phases[1].policy,1,ones(7)) == commands[:,1]
        @test z.cost ≈ model.params.cmf*(10. - mass[end]) atol=1e-12
        h=thrust_history(arc,z,1)
        @test h.elapsed_s ≈ [0.,1.5,3.]
        @test h.components_N ≈ [.5 -.48; 0. .36; 0. 0.]
        @test h.magnitude_N ≈ [.5,.6]
        @test h.mass_used_kg ≈ h.predicted_mass_used_kg atol=1e-12
        @test all(>(0),h.mass_used_kg)
        s0,t0,z0=solve_shooting(f;max_minor_iter=0,is_silent=true)
        @test s0==:max_minor_iter && !haskey(t0,:cost) && isnothing(z0.phases[1].policy)
        @test z0.epoch_s ≈ [99.,100.2]
        @test norm(z0.residual,Inf)>norm(z.residual,Inf)
    end
    @test runs[1].phases[1].x_all ≈ runs[2].phases[1].x_all atol=2e-11
    @test runs[1].p ≈ runs[2].p atol=2e-11
    for bad in (() -> ShootingPhase(model,commands;duration_s=0.),
                () -> ShootingPhase(model,commands;duration_s=StaticParameter(:T,1.)),
                () -> ShootingPhase(model,commands;direction=:sideways),
                () -> ShootingPhase(LQR(a_mat=zeros(2,2)),zeros(1,2);direction=:backward),
                () -> ShootingPhase(model,commands*2),
                () -> MultiPhaseProblem([ShootingPhase(model,commands)],[x0,zeros(7)]),
                () -> MultiPhaseProblem([ShootingPhase(model,commands)],[x0,[1.,0.,0.,0.,0.,0.,StaticParameter(:bad,1.)]]))
        @test_throws ArgumentError bad()
    end
    @test_throws DimensionMismatch ShootingPhase(model,zeros(3,1))
end

@testset "Joint optimization of initial mass, terminal mass and duration" begin
    # Exact constant-flow solution with v_f=log(4/3). Thus mf=3m0/4
    # and m0=2T for a loss rate of 1/2 kg/s. The reduced objective
    # 0.5T + (T-4)^2 + (T-5)^2 is minimized at T=35/8.
    model=TwoBodyProblem(μ=0.,lsf=1.,tsf=1.,msf=1.,g0=1.,isp=1.,max_thrust=1.,
        cmf=1.,control_formulation=:magnitude_relaxed_direction)
    for direction in (:forward,:backward), bound in (4.1,6.)
        T=StaticParameter(:T,4.;lower=3.,upper=bound,scale=1.)
        mi=StaticParameter(:mi,8.5;lower=6.,upper=11.,scale=2.)
        mf=StaticParameter(:mf,6.2;lower=3.,upper=10.,scale=1.5)
        xf=StaticParameter(:xf,1.6;scale=.2)
        a=ShootingPhase(model,repeat([.5,1.,0.,0.],1,3);direction,duration_s=T,optimize_controls=false)
        f=MultiPhaseProblem([a],[[1.,0.,0.,0.,0.,0.,mi],[xf,0.,0.,log(4/3),0.,0.,mf]];
            objective=b->(b.p.T-4.)^2+((b.p.mi-10.)/2.)^2)
        st,t,z=solve_shooting(f;is_silent=true)
        tstar=min(35/8,bound)
        @test st==:solved
        @test z.parameters.T ≈ tstar atol=1e-8
        @test z.parameters.mi ≈ 2tstar atol=1e-8
        @test z.parameters.mf ≈ 1.5tstar atol=1e-8
        @test z.parameters.xf ≈ 1+tstar*(1-3log(4/3)) atol=1e-8
        @test z.cost ≈ .5tstar+(tstar-4)^2+(tstar-5)^2 atol=1e-8
        @test z.parameters.T <= bound
        @test norm(z.residual,Inf)<1e-9
        @test last(t,:stationarity_gap)[2]<1e-8
    end
end
