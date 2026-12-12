# The two 40-step angular inputs are stress tests, not nominal missions.
# Bound their radii using only the initial state, model constants and
# control limits. The integration code is used separately to check samples.
module AngularBounds
using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Test, Random
const root=normpath(joinpath(@__DIR__,"..","..","..","data"))

# Physical units: km, km/s, kg, kN, seconds.
# H=|r×v|, s=H/|r|, u=dr/dt, D=dt/dν=r²/H. For radial and
# transverse components of thrust acceleration, s'=-u+D*a_t and
# u'=s-μ/H+D*a_r. The unperturbed linear part is skew symmetric.
# A bound on the norm of the forcing integrates to a bound on |s-s_ref|.
function enclose(problem,substeps)
    p=problem.model.params
    x=BigFloat.(problem.x0)
    r=x[1:3].*p.lsf
    v=x[4:6].*(BigFloat(p.lsf)/p.tsf)
    m=x[7]*p.msf
    μ=BigFloat(p.μ)*BigFloat(p.lsf)^3/BigFloat(p.tsf)^2
    h=norm(cross(r,v))
    q=h/norm(r)
    u=dot(r,v)/norm(r)
    B=μ/h
    ref(ν)=B+(q-B)*cos(ν)-u*sin(ν)
    lip=hypot(q-B,u)
    d=BigFloat(p.Δν)/substeps
    # Extra force margin also covers the last ulp in the relaxed direction.
    F=BigFloat(p.max_thrust)*p.msf*p.lsf/BigFloat(p.tsf)^2*(1+big"1e-10")
    mdot=F/(BigFloat(p.g0)*p.isp*p.tsf)
    hmin,mmin=big".975"*h,big".98"*m
    acc=F/mmin
    dh=err=elapsed=zero(h)
    upper,lower=[Float64(norm(r))],[Float64(norm(r))]
    margin=Inf
    for k in 1:problem.n_stage*substeps
        # The midpoint value minus a Lipschitz correction bounds the
        # reference transverse speed over the entire angular interval.
        smin=ref((k-big".5")*d)-lip*d/2
        smin>err || error("reference speed bound exhausted")
        R=ceil(big"1.02"*(h+dh)/(smin-err)/50)*50
        t=d*R^2/hmin
        elapsed+=t
        dh+=R*acc*t
        err+=d*μ*dh/(h*hmin)+acc*t
        # First-exit test: under the provisional radius, H and mass
        # limits, all three calculated bounds are strictly interior.
        # Abort if even one enclosure cannot be justified.
        smin>err || error("transverse speed could vanish")
        rbound=(h+dh)/(smin-err)
        margin=min(margin,Float64(min((R-rbound)/R,(h-dh-hmin)/h,(m-mdot*elapsed-mmin)/m)))
        margin>1e-5 || error("inconclusive at interval $k")
        if k%substeps==0
            s=ref(k*d)
            push!(upper,Float64((h+dh)/(s-err)))
            push!(lower,Float64((h-dh)/(s+err)))
        end
    end
    return (;lower,upper,margin,time_upper_s=Float64(elapsed),mass_lower_kg=Float64(m-mdot*elapsed))
end

function sample(problem,kind)
    model=problem.model
    p=model.params
    x=copy(problem.x0)
    rng=Xoshiro(843)
    radii=[p.lsf*norm(x[1:3])]
    for k in 1:problem.n_stage
        v=normalize(x[4:6])
        q=kind==:coast ? [0.,1.,0.,0.] : kind==:along ? [1.;v] :
            kind==:opposite ? [1.;-v] : [rand(rng);normalize(randn(rng,3))]
        x=dynamics_func(model,x,q,NaN,problem.p)
        push!(radii,p.lsf*norm(x[1:3]))
    end
    return radii
end

function run(output)
    ispath(output) && error("choose a new report file")
    reports=Dict{String,Any}()
    @testset "Forty-step angular input limits" verbose=true begin
        @testset "$name" for (C,name) in ((TwoBodySundman,"twobodysundman_traj_iniguess001"),
                                        (DestinySpiral,"destiny_spiral_iniguess001"))
            model=C(control_formulation=:magnitude_relaxed_direction)
            problem=HDDP(model,load_trjdata_from_toml(joinpath(root,name*".toml")))
            p=model.params
            @test problem.n_stage==40
            @test p.Δν ≈ 2π/100
            cases=[sample(problem,k) for k in (:coast,:along,:opposite,:random)]
            table=Dict{String,Any}()
            for n in (1,2,4)
                box=setprecision(BigFloat,256) do
                    enclose(problem,n)
                end
                fine=setprecision(BigFloat,384) do
                    enclose(problem,n)
                end
                @test box.upper==fine.upper && box.lower==fine.lower
                @test box.margin>1e-5
                for x in cases
                    @test all(box.lower[2:end] .<= x[2:end] .<= box.upper[2:end])
                end
                k= C==TwoBodySundman ? problem.n_stage : 34
                limit=ceil(Int,box.upper[k+1])
                item=Dict{String,Any}("radius_upper_km"=>limit,"completed_intervals"=>k,
                    "max_duration_s"=>box.time_upper_s,"min_mass_kg"=>box.mass_lower_kg,
                    "relative_margin"=>box.margin,"sample_radii_km"=>[x[k+1] for x in cases])
                if n==4
                    item["radius_envelope_km"]=ceil.(Int,box.upper)
                    item["coast_radius_km"]=first(cases)
                    @test item["radius_envelope_km"][k+1]==limit
                end
                if C==TwoBodySundman
                    target=p.xf_target[1]*p.lsf
                    @test limit<29000<target
                    item["target_radius_km"]=target
                    item["squared_radius_residual_lower"]=p.xf_target[1]^2-(limit/p.lsf)^2
                    @test item["squared_radius_residual_lower"]>.09
                else
                    # The stage beginning at column 35 enters the objective.
                    exponent=(p.r_min-limit/p.lsf)/p.barrier_param
                    @test k<problem.n_stage
                    @test exponent>log(floatmax(Float64))
                    @test isinf(exp(exponent))
                    item["minimum_radius_km"]=p.r_min*p.lsf
                    item["barrier_exponent_lower"]=exponent
                end
                table[string(n)]=item
            end
            reports[name]=table
        end
    end
    open(io->TOML.print(io,reports;sorted=true),output,"w")
end
if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
