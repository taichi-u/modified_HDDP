# Rebuild the signed transfer and controls from the repository root.
# An absent output directory is required to avoid mixing verification runs.
module PhaseReview
using HybridDifferentialDynamicProgramming, LinearAlgebra, Printf, Test, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const H=HybridDifferentialDynamicProgramming
const root=normpath(joinpath(@__DIR__,"..","..",".."))
const data=joinpath(root,"data")
include(joinpath(@__DIR__,"..","2026-12-12-thrust","check-time.jl"))

function dumpfile(path,value)
    open(io->TOML.print(io,value;sorted=true),path,"w")
end

function basic_cases(out)
    results=Dict{String,Any}()
    @testset "User-facing MSJL files and policy reuse" begin
        for suffix in ("","-native")
            dir=joinpath(@__DIR__, "../../../examples/missions/two_arc_rendezvous")
            cfg=joinpath(dir,"config"*suffix*"001.toml")
            c=load_msjl_case(cfg,joinpath(dir,"iniguess001.toml"),isempty(suffix) ? joinpath(dir,"hddp001.toml") :
                joinpath(@__DIR__,"..","..","..","comparison","hddp-native001.toml"))
            status,trace,z=solve_reference(c.problem;c.options...)
            label=isempty(suffix) ? "result" : "result-native"
            path=joinpath(out,label)
            files=save_reference(c,status,trace,z,path)
            @test status==:solved
            @test basename(files.guess)=="iniguess001.toml"
            check=load_msjl_case(cfg,files.guess,files.supplement)
            again,tt,zz=solve_reference(check.problem;check.options...)
            @test again==:solved
            @test check.problem.λ==z.λ
            # A new trust region may lead to additional accepted steps. Verify
            # serialization without updates before comparing the new solve.
            _,_,replay=solve_reference(check.problem;max_minor_iter=0,is_silent=true)
            replay_delta=maximum(abs,replay.x_all-z.x_all)
            @test replay_delta<1e-13
            @test maximum(abs,replay.u_all-z.u_all)<1e-13
            @test last(tt,:phase_constraint)[2] <= last(trace,:phase_constraint)[2]+1e-14
            units=Comparison.state_units(c.problem.model)
            target=c.problem.model.params.xf_target
            position_error(x)=1e3*maximum(abs,(x.x_all[1:3,end]-target[1:3]).*units[1:3])
            status3,t3,z3=solve_reference(HDDP(check.problem.model,generate_trjdata(zz));check.options...)
            @test status3==:solved && !any(Base.values(t3,:update))
            @test maximum(abs,z3.x_all-zz.x_all)<1e-12
            s=load_policy_from_toml(joinpath(path,"hddp-policy.toml"))
            @test s.method==(isempty(suffix) ? :hddp : :linearized)
            @test all(getfield(z.policy,key)==getfield(s,key) for key in fieldnames(PolicySnapshot))
            results[label]=Dict("status"=>string(status),"method"=>string(s.method),
                "residual"=>last(trace,:phase_constraint)[2],
                "iterations"=>length(trace[:cost]),"restart_iterations"=>length(tt[:cost]),
                "replay_max_delta"=>replay_delta,"max_position_error_m"=>position_error(z),
                "restart_max_position_error_m"=>position_error(zz),
                "restart_mass_delta_kg"=>(zz.x_all[7,end]-z.x_all[7,end])*units[7],
                "restart_residual"=>last(tt,:phase_constraint)[2],
                "third_iterations"=>length(t3[:cost]),
                "restart_max_delta"=>maximum(abs,z.x_all-zz.x_all),"gamma_shape"=>collect(size(s.γ_all)))
            if isempty(suffix)
                st4,t4,z4=solve_reference(c.problem;c.options...,tol_feasible=1e-11)
                @test st4==:solved
                @test position_error(z4)<1e-4
                @test abs(z4.x_all[7,end]-zz.x_all[7,end])*units[7]<1e-7
                results["tight"]=Dict("tol_feasible"=>1e-11,"residual"=>last(t4,:phase_constraint)[2],
                    "max_position_error_m"=>position_error(z4),"iterations"=>length(t4[:cost]),
                    "mass_kg"=>z4.x_all[7,end]*units[7])
            end
        end
    end
    results
end

function analytic_tests(out)
    checks=Dict{String,Any}()
    @testset "Free velocities and three-phase optimum" begin
        model=LQR(a_mat=Matrix{Float64}(I,2,2),b_mat=[0.,1.])
        for hi in (1.,.2)
            v0=StaticParameter(:v0,0.;lower=-1.,upper=hi)
            vf=StaticParameter(:vf,0.;lower=-2.,upper=2.)
            f=MultiPhaseProblem([ShootingPhase(model,zeros(1,2))],[[0.,v0],[0.,vf]];
                objective=b->b.p.v0^2+(b.p.vf-2)^2)
            st,t,z=solve_reference(f;is_silent=true,tol_optimal=1e-10)
            @test st==:solved
            u=vec(only(z.phases).u_all)
            s=min(.5,hi)
            @test z.parameters.v0 ≈ s atol=1e-9
            @test z.parameters.vf ≈ (s+4)/3 atol=1e-9
            @test u ≈ fill((2-s)/3,2) atol=1e-9
            checks[hi==1 ? "velocities" : "bounded-velocities"]=Dict(
                "initial_velocity"=>z.parameters.v0,"terminal_velocity"=>z.parameters.vf,
                "controls"=>u,"cost"=>z.cost,"residual_inf"=>norm(z.residual,Inf),
                "iterations"=>length(t[:cost]))
        end
        phases=[ShootingPhase(LQR(cu=w,a_mat=Matrix{Float64}(I,2,2),b_mat=[0.,1.]),
            zeros(1,1);direction=d) for (w,d) in zip((1.,2.,4.),(:forward,:backward,:forward))]
        f=MultiPhaseProblem(phases,[[0.,0.],[0.,StaticParameter(:v1,0.)],
            [0.,StaticParameter(:v2,0.)],[0.,1.]])
        status,t,z=solve_reference(f;is_silent=true)
        u=[only(q.u_all) for q in z.phases]
        @test status==:solved
        @test u ≈ [4/7,2/7,1/7] atol=1e-7
        @test z.cost ≈ 4/7 atol=1e-10
        checks["three-phase"]=Dict("controls"=>u,"interface_velocities"=>z.p,
            "cost"=>z.cost,"iterations"=>length(t[:cost]),"residual_inf"=>norm(z.residual,Inf))
    end
    @testset "Mass and free duration" begin
        Q=TwoBodyProblem(μ=0.,lsf=1.,tsf=1.,msf=1.,g0=1.,isp=1.,max_thrust=1.,cmf=1.,
                         control_formulation=:magnitude_relaxed_direction)
        for direction in (:forward,:backward), bound in (4.1,6.)
            T=StaticParameter(:T,4.;lower=3.,upper=bound,scale=1.)
            mi=StaticParameter(:mi,8.5;lower=6.,upper=11.,scale=2.)
            mf=StaticParameter(:mf,6.2;lower=3.,upper=10.,scale=1.5)
            xf=StaticParameter(:xf,1.6;scale=.2)
            a=ShootingPhase(Q,repeat([.5,1.,0.,0.],1,3);direction,duration_s=T,optimize_controls=false)
            f=MultiPhaseProblem([a],[[1.,0.,0.,0.,0.,0.,mi],[xf,0.,0.,log(4/3),0.,0.,mf]];
                objective=b->(b.p.T-4.)^2+((b.p.mi-10.)/2.)^2)
            st,t,z=solve_reference(f;is_silent=true)
            time=min(35/8,bound)
            @test st==:solved
            @test z.parameters.T ≈ time atol=1e-8
            @test z.parameters.mi ≈ 2time atol=1e-8
            @test z.parameters.mf ≈ 1.5time atol=1e-8
            @test z.cost ≈ .5time+(time-4)^2+(time-5)^2 atol=1e-8
            checks["duration-$direction-$(bound==6 ? "free" : "bounded")"]=Dict(
                "initial_kg"=>z.parameters.mi,"final_kg"=>z.parameters.mf,
                "time_s"=>z.parameters.T,"upper_s"=>bound,"x_km"=>z.parameters.xf,
                "cost"=>z.cost,"residual_inf"=>norm(z.residual,Inf),
                "iterations"=>length(t[:cost]),"stationarity"=>last(t,:stationarity_gap)[2])
        end
    end
    @testset "Original LQR, 39 intervals, and gain replay" begin
        p=HDDP(LQR(),load_trjdata_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/iniguess001.toml")))
        opts=load_config_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/hddp001.toml"))
        st,t,z=solve_reference(p;opts...,is_silent=true)
        @test st==:solved
        @test last(t,:cost)[2] ≈ 14.393071762466771 atol=1e-12
        checks["lqr-legacy"]=Dict("cost"=>last(t,:cost)[2],"residual_inf"=>norm(z.x_all[:,end],Inf))
        s1,t1,step=solve_reference(p;opts...,is_silent=true,max_minor_iter=1)
        snap=load_policy_from_toml(save_policy_to_toml(step,joinpath(out,"lqr-policy.toml")))
        @test s1==:max_minor_iter && snap.outcome==:accepted
        X=similar(step.x_all)
        U=similar(step.u_all)
        X[:,1]=p.x0
        for k in axes(U,2)
            U[:,k]=reference_control(p.model,snap,k,X[:,k])
            X[:,k+1]=dynamics_func(p.model,X[:,k],U[:,k],NaN,snap.p)
        end
        @test maximum(abs,X-step.x_all)<1e-11
        @test maximum(abs,U-step.u_all)<1e-11
        checks["policy"]=Dict("state_delta"=>maximum(abs,X-step.x_all),
              "control_delta"=>maximum(abs,U-step.u_all),"dlambda"=>snap.Δλ,
              "alpha_norm"=>norm(snap.α_all),"beta_norm"=>norm(snap.β_all),
              "gamma_norm"=>norm(snap.γ_all))
        st2,t2,ref=solve_reference(p;is_silent=true,tol_feasible=1e-12,trust_region=(;Δ_ini=1e5))
        @test st2==:solved
        @test sum(abs2,ref.u_all) ≈ 14.394961763382803 atol=1e-11
        checks["lqr-tight"]=Dict("cost"=>last(t2,:cost)[2],"residual_inf"=>norm(ref.x_all[:,end],Inf))
        for dir in (:forward,:backward,:split)
            a=dir==:split ? [ShootingPhase(p.model,zeros(1,20)),
                 ShootingPhase(p.model,zeros(1,19);direction=:backward)] :
                 [ShootingPhase(p;direction=dir)]
            nodes=dir==:split ? [p.x0,[StaticParameter(:x,-4.),StaticParameter(:v,1.)],zeros(2)] : [p.x0,zeros(2)]
            f=MultiPhaseProblem(a,nodes)
            st,t,z=solve_reference(f;is_silent=true,tol_optimal=1e-10)
            u=hcat((q.u_all for q in z.phases)...)
            @test st==:solved
            @test maximum(abs,u-ref.u_all)<1e-9
            @test z.cost ≈ sum(abs2,ref.u_all) atol=1e-10
            checks["lqr-$dir"]=Dict("cost"=>z.cost,"iterations"=>length(t[:cost]),
                "max_delta_control"=>maximum(abs,u-ref.u_all),
                "residual_inf"=>norm(z.residual,Inf),"stationarity"=>last(t,:stationarity_gap)[2],
                "interface"=>z.p)
        end
    end
    @testset "Smoothed double integrator, 39 intervals" begin
        p=HDDP(DoubleIntegrator(),load_trjdata_from_toml(joinpath(@__DIR__, "../../../examples/analytical/double_integrator/iniguess001.toml")))
        st,t,ref=solve_reference(p;max_minor_iter=1000,is_silent=true)
        @test st==:solved
        @test last(t,:cost)[2] ≈ 17.714080848623343 atol=1e-10
        checks["integrator-legacy"]=Dict("cost"=>last(t,:cost)[2],"iterations"=>length(t[:cost]),
            "residual_inf"=>norm(ref.x_all[:,end],Inf))
        for dir in (:forward,:backward,:split)
            arcs=dir==:split ? [ShootingPhase(p.model,zeros(1,20)),
                    ShootingPhase(p.model,zeros(1,19);direction=:backward)] : [ShootingPhase(p;direction=dir)]
            nodes=dir==:split ? [p.x0,[StaticParameter(:x,-4.),StaticParameter(:v,1.)],zeros(2)] :
                    [p.x0,zeros(2)]
            st,t,z=solve_reference(MultiPhaseProblem(arcs,nodes);is_silent=true)
            diff=maximum(abs,hcat((a.u_all for a in z.phases)...)-ref.u_all)
            @test st==:solved
            @test diff<1e-5
            @test abs(z.cost-checks["integrator-legacy"]["cost"])<1e-9
            checks["integrator-$dir"]=Dict("cost"=>z.cost,"iterations"=>length(t[:cost]),
                "max_delta_control"=>diff,"residual_inf"=>norm(z.residual,Inf),
                "stationarity"=>last(t,:stationarity_gap)[2])
        end
    end
    return checks
end

function signed_sweep()
    report=Dict{String,Any}()
    native=:magnitude_relaxed_direction
    m=TwoBodyProblem(control_formulation=native)
    p=HDDP(m,load_trjdata_from_toml(joinpath(data,"twobody_traj_iniguess001.toml")))
    st,t,ref=solve_reference(p;is_silent=true,record_policy=false)
    @test st==:solved
    units=Comparison.state_units(m)
    force=thrust_history(m,ref).components_N
    x=p.x0.*units
    target=m.params.xf_target.*units[1:6]
    ref_mass=ref.x_all[7,end]*m.params.msf
    guess=load_trjdata_from_toml(joinpath(data,"twobody_traj_optimal001.toml"))
    _,_,seed=solve_reference(HDDP(m,guess);max_minor_iter=0,is_silent=true)
    scale=[units[1:6];100.]
    mid=seed.x_all[:,21].*units + .05scale
    function trial(arcs,nodes,key)
        f=MultiPhaseProblem(arcs,nodes)
        status,tr,z=solve_reference(f;is_silent=true,max_minor_iter=200)
        h=thrust_history(f,z)
        deltaF=maximum(abs,h.components_N-force)
        dmass=abs(z.parameters.mf-ref_mass)
        report[key]=Dict("status"=>string(status),"iterations"=>length(tr[:cost]),
            "final_kg"=>z.parameters.mf,"residual_inf"=>norm(z.residual,Inf),
            "stationarity"=>last(tr,:stationarity_gap)[2],"max_force_delta_N"=>deltaF,
            "mass_delta_kg"=>dmass,"cost"=>z.cost)
        println(key," ",status," ",z.parameters.mf," kg  ΔF ",deltaF," N")
        flush(stdout)
        @test status==:solved
        @test norm(z.residual,Inf)<=1e-9
        @test last(tr,:stationarity_gap)[2]<=1e-8
        @test dmass<1e-6
        @test deltaF<1e-5
        @test maximum(h.magnitude_N)<=.5+1e-13
        @test abs(sum(h.mass_used_kg)-sum(h.predicted_mass_used_kg))<1e-8
        @test iszero(sum(h.mass_used_kg[iszero.(h.magnitude_N)]))
    end
    @testset "Initial terminal mass and integration direction" begin
        for dir in (:forward,:backward), initial in (700.,1000.)
            mf=StaticParameter(:mf,initial;lower=100.,upper=2000.,scale=100.)
            trial([ShootingPhase(p;direction=dir)],[x,[target;mf]],"$dir-$(Int(initial))")
        end
    end
    @testset "All two-arc direction pairs from two control guesses" begin
        for d1 in (:forward,:backward), d2 in (:forward,:backward), init in (:zero,:warm)
            dirs=(d1,d2)
            u=init==:zero ? p.u_all_guess : seed.u_all
            mf=StaticParameter(:mf,init==:zero ? 1000. : 600.;lower=100.,upper=1100.,scale=100.)
            node=[StaticParameter(Symbol("x",k),mid[k];scale=scale[k],lower=k==7 ? 100. : -Inf)
                  for k in 1:7]
            arcs=[ShootingPhase(m,u[:,20i-19:20i];direction=dirs[i]) for i in 1:2]
            trial(arcs,[x,node,[target;mf]],"$d1-$d2-$init")
        end
    end
    return report
end

function phase_case(out)
    d=joinpath(@__DIR__, "../../../examples/missions/phases")
    cfg,ini,sup=[joinpath(d,f) for f in ("config.toml","iniguess.toml","hddp.toml")]
    c=load_msjl_phases(cfg,ini,sup)
    p=c.problem
    _,_,start=solve_reference(p;max_minor_iter=0,is_silent=true)
    st,t,z=solve_reference(p;c.options...)
    dir=joinpath(out,"transfer")
    files=save_msjl_phases(c,st,t,z,dir)
    reload=load_msjl_phases(cfg,files.guess,files.supplement)
    st2,t2,z2=solve_reference(reload.problem;reload.options...)
    delta=maximum(maximum(abs,a.x_all-b.x_all) for (a,b) in zip(z.phases,z2.phases))
    h=thrust_history(p,z)
    X1,X2=[phase.x_all .* Comparison.state_units(arc.model) for (phase,arc) in zip(z.phases,p.phases)]
    X=hcat(X1,X2[:,2:end])
    error=X1[:,end]-X2[:,1]
    error0=(start.phases[1].x_all[:,end]-start.phases[2].x_all[:,1]) .* Comparison.state_units(first(p.phases).model)
    open(joinpath(dir,"states.csv"),"w") do io
        println(io,"elapsed_s,x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s,mass_kg")
        for k in axes(X,2)
            println(io,join([h.elapsed_s[k];X[:,k]],','))
        end
    end
    @testset "MSJL output, replay and both operating points" begin
        @test st==st2==:solved
        @test reload.options.initial_multipliers==z.λ
        @test !any(Base.values(t2,:update))
        @test delta<1e-6
        @test maximum(abs,error[1:3])<1e-3
        @test maximum(abs,error[4:6])<1e-8
        @test abs(error[7])<1e-7
        for i in eachindex(z.phases)
            law=load_policy_from_toml(joinpath(dir,"hddp-policy-$i.toml"))
            @test law.method==:linearized
            @test law.direction==p.phases[i].direction
            @test law.p==z.p
            @test law.λ_ref==z.λ
            @test law.x_ref==z.phases[i].x_all && law.u_ref==z.phases[i].u_all
            @test norm(law.γ_all)>0
        end
    end
    replay=Dict{String,Any}()
    @testset "Independent integration in km, s, kg and N" begin
        lines=readlines(files.thrust)[2:end]
        values=permutedims(reduce(hcat,[parse.(Float64,split(row,',')) for row in lines]))
        @test size(values)==(40,9)
        @test values[:,1]==h.elapsed_s[1:end-1] && values[:,2]==h.elapsed_s[2:end]
        @test maximum(abs,values[:,6]-norm.(eachrow(values[:,3:5])))<1e-14
        for sub in (1,4,16,64,256)
            V=TimeReplay.time_propagate(values,X[:,1],132712440041.9393,9.8*2000,sub)
            diff=V-X
            replay[string(sub)]=Dict("final_position_km"=>norm(diff[1:3,end]),
                "final_velocity_km_s"=>norm(diff[4:6,end]),
                "max_position_km"=>maximum(norm,eachcol(diff[1:3,:])),
                "max_mass_kg"=>maximum(abs,diff[7,:]))
            @test maximum(abs,diff[7,:]) < 1e-7
            println("RK4/$sub ",replay[string(sub)])
        end
        @test replay["256"]["final_position_km"]<.05
        @test replay["256"]["final_velocity_km_s"]<1e-7
        @test replay["64"]["final_position_km"]<replay["4"]["final_position_km"]
    end
    return Dict("status"=>string(st),"iterations"=>length(t[:cost]),
        "accepted"=>count(Base.values(t,:update)),"restart_iterations"=>length(t2[:cost]),
        "restart_state_delta"=>delta,"time_days"=>last(h.elapsed_s)/86400,
        "launch_s"=>z.epoch_s[1],"match_s"=>z.epoch_s[2],"arrival_s"=>z.epoch_s[3],
        "coasts"=>count(iszero,h.magnitude_N),"coast_loss_kg"=>sum(h.mass_used_kg[iszero.(h.magnitude_N)]),
        "peak_N"=>maximum(h.magnitude_N),"mass_used_kg"=>sum(h.mass_used_kg),
        "mass_balance_error_kg"=>sum(h.mass_used_kg-h.predicted_mass_used_kg),
        "interface_error"=>error,"initial_interface_error"=>error0,
        "duration_s"=>z.durations_s,"node_mass_kg"=>z.nodes[7,:],
        "residual_inf"=>norm(z.residual,Inf),"stationarity"=>last(t,:stationarity_gap)[2],
        "rk4"=>replay)
end

function run(out)
    BLAS.set_num_threads(1)
    mkdir(out)
    @testset "Phase examples and persisted outputs" verbose=true begin
        dumpfile(joinpath(out,"single.toml"),basic_cases(out))
        dumpfile(joinpath(out,"analytic.toml"),analytic_tests(out))
        dumpfile(joinpath(out,"directions.toml"),signed_sweep())
        dumpfile(joinpath(out,"transfer.toml"),phase_case(out))
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
