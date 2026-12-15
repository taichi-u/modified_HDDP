# Independent invariants for an inclined, eccentric two-body orbit without thrust.
# Units: km, km/s, seconds and kg.
module OrbitCheck
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const HO=HybridDifferentialDynamicProgramming
const μ=398600.4354360959
const a=10000.
const e=.2
const m0=765.
const period=2π*sqrt(a^3/μ)
const rp=a*(1-e)
const ra=a*(1+e)
const vp=sqrt(μ*(2/rp-1/a))
const va=sqrt(μ*(2/ra-1/a))
const departure=[rp,0.,0.,0.,.8vp,.6vp,m0]
const arrival=[-ra,0.,0.,0.,-.8va,-.6va,m0]
const h0=sqrt(μ*a*(1-e^2))*[0.,-.6,.8]
const E0=-μ/(2a)
const native=:magnitude_relaxed_direction

function invariants(X)
    energy(x)=sum(abs2,x[4:6])/2-μ/norm(x[1:3])
    momentum(x)=cross(x[1:3],x[4:6])
    de=maximum(abs(energy(x)/E0-1.) for x in eachcol(X))
    dh=maximum(norm(momentum(x)-h0)/norm(h0) for x in eachcol(X))
    dm=maximum(abs,X[7,:].-m0)
    @test de<1e-10
    @test dh<1e-10
    @test dm<1e-8
    Dict{String,Any}("relative_energy_error"=>de,"relative_momentum_error"=>dh,"mass_change_kg"=>dm)
end

# Solve Kepler's equation at the same fraction of the reference orbit.
# Using fixed analytic times exposes timing errors as well as shape errors.
function position_error(X,times_s)
    function at(M)
        E=M
        for _ in 1:12
            step=(E-e*sin(E)-M)/(1-e*cos(E))
            E-=step
            abs(step) <= 4eps()*max(1.,abs(E)) && break
        end
        abs(E-e*sin(E)-M)<1e-13 || error("Kepler equation did not converge")
        q=a*sqrt(1-e^2)*sin(E)
        return [a*(cos(E)-e),.8q,.6q]
    end
    @assert size(X,2)==length(times_s)
    return [1e3*norm(X[1:3,k]-at(2π*t/period)) for (k,t) in enumerate(times_s)]
end

# Equal true-anomaly steps are not equal time steps on an ellipse.
function reference_times(C,n)
    C==TwoBodyProblem && return range(0,period;length=n+1)
    E=[2atan(sqrt(1-e)*sinpi(k/n),sqrt(1+e)*cospi(k/n)) for k in 0:n]
    E[end]=2π
    return (E.-e.*sin.(E)).*(period/(2π))
end

function scaled_model(C,ls,ts,ms,n)
    step=C==TwoBodyProblem ? (;Δt=period/(n*ts)) : (;Δν=2π/n)
    C(;lsf=ls,tsf=ts,msf=ms,μ=μ*ts^2/ls^3,isp=2000/ts,g0=.00981,
        max_thrust=.5*ts^2/(1000*ms*ls),control_formulation=native,step...)
end

function coast(C,n)
    model=scaled_model(C,1e4,1e3,1000.,n)
    scale=Comparison.state_units(model)
    X=zeros(7,n+1)
    X[:,1]=departure./scale
    U=repeat([0.,1.,0.,0.],1,n)
    for k in 1:n
        X[:,k+1]=dynamics_func(model,X[:,k],U[:,k],NaN,Float64[])
    end
    t=Trajectory(X,U,zeros(model.num_phase_constraints),Float64[])
    elapsed=thrust_history(model,t).elapsed_s
    target=reference_times(C,n)
    physical=X.*scale
    report=invariants(physical)
    report["period_error_s"]=abs(last(elapsed)-period)
    report["max_time_error_s"]=norm(elapsed-target,Inf)
    @test report["max_time_error_s"]<1e-6
    report["return_position_error_m"]=1e3*norm(physical[1:3,end]-departure[1:3])
    report["apoapsis_position_error_m"]=1e3*norm(physical[1:3,n÷2+1]-arrival[1:3])
    report["max_position_error_m"]=maximum(position_error(physical,target))
    @test report["max_position_error_m"]<.001
    @test report["return_position_error_m"]<.001
    @test report["apoapsis_position_error_m"]<.001
    @test report["period_error_s"]<1e-6
    @test maximum(abs,physical[4:6,end]-departure[4:6])<1e-6
    return report
end

function optimize(dir,n)
    model=scaled_model(TwoBodyProblem,1e4,1e3,1000.,n)
    T=StaticParameter(:T,period*.48;lower=.42period,upper=.58period,scale=1000.)
    r=StaticParameter(:rp,rp-80.;lower=7500.,upper=8500.,scale=1000.)
    vy=StaticParameter(:vy,.8vp+.03;scale=1.)
    mi=StaticParameter(:mi,m0-5.;lower=500.,upper=850.,scale=100.)
    mf=StaticParameter(:mf,m0+2.;lower=500.,upper=850.,scale=100.)
    y=StaticParameter(:yf,110.;scale=1000.)
    vx=StaticParameter(:vxf,-.02;scale=1.)
    q=StaticParameter(:launch,15.;scale=10.)
    u=repeat([0.,1.,0.,0.],1,n)
    arc=ShootingPhase(model,u;direction=dir,duration_s=T,optimize_controls=false)
    X=[[r,0.,0.,0.,vy,.6vp,mi],[-ra,y,0.,vx,-.8va,-.6va,mf]]
    prob=MultiPhaseProblem([arc],X;epoch_s=q,
        equalities=b->[(b.p.mi-m0)/100,(b.p.launch-10.)/10])
    st,t,z=solve_reference(prob;is_silent=true,tol_feasible=1e-10,tol_optimal=1e-9)
    @test st==:solved
    @test norm(z.residual,Inf) <= 1e-10
    @test last(t,:stationarity_gap)[2] <= 1e-9
    @test abs(z.parameters.T-period/2)<1e-6
    @test abs(z.epoch_s[1]-10.)<1e-7
    @test z.nodes[7,:] ≈ [m0,m0] atol=1e-8
    @test iszero(z.cost)
    @test all(iszero,thrust_history(prob,z).mass_used_kg)
    X=z.phases[1].x_all.*Comparison.state_units(model)
    details=invariants(X)
    details["position_errors_m"]=position_error(X,range(0,period/2;length=n+1))
    details["max_position_error_m"]=maximum(details["position_errors_m"])
    @test details["max_position_error_m"] < .001
    details["time_error_s"]=abs(z.parameters.T-period/2)
    details["residual_inf"]=norm(z.residual,Inf)
    details["stationarity"]=last(t,:stationarity_gap)[2]
    details["iterations"]=length(t[:cost])
    details["node_position_error_m"]=1e3*max(norm(z.nodes[1:3,1]-departure[1:3]),norm(z.nodes[1:3,2]-arrival[1:3]))
    details["node_velocity_error_km_s"]=max(norm(z.nodes[4:6,1]-departure[4:6]),norm(z.nodes[4:6,2]-arrival[4:6]))
    @test details["node_position_error_m"]<.001
    @test details["node_velocity_error_km_s"]<1e-8
    return details,X
end

function run(output)
    BLAS.set_num_threads(1)
    ispath(output) && error("choose a new report file")
    report=Dict{String,Any}("period_s"=>period,"inclination_deg"=>acosd(.8),
        "mu_km3_s2"=>μ,"eccentricity"=>e,"a_km"=>a,"mass_kg"=>m0)
    @testset "Energy, angular momentum and independently known free boundaries" verbose=true begin
        @testset "One full coast orbit" begin
            for C in (TwoBodyProblem,TwoBodySundman,DestinySpiral), n in (40,120)
                report["$(nameof(C))-$n"]=coast(C,n)
            end
        end
        @testset "Half orbit with free initial and terminal states, masses and time" begin
            left,x=optimize(:forward,40)
            right,y=optimize(:backward,40)
            report["forward"]=left
            report["backward"]=right
            report["max_position_delta_m"]=1e3*maximum(norm,eachcol(x[1:3,:]-y[1:3,:]))
            report["max_velocity_delta_km_s"]=maximum(norm,eachcol(x[4:6,:]-y[4:6,:]))
            @test report["max_position_delta_m"]<.001
            @test report["max_velocity_delta_km_s"]<1e-8
        end
    end
    open(io->TOML.print(io,report;sorted=true),output,"w")
end

if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
