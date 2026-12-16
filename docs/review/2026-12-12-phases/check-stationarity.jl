# Check the saved 20+20 example from TOML. No solver or ODE package is
# loaded here. Reuse only the separate fixed-step complex RK4 integrator.
module SignedStationarity
using LinearAlgebra, Test, TOML
include(joinpath(@__DIR__,"..","2026-12-12-thrust","check-stationarity.jl"))
const scales=[1e8,1e8,1e8,100.,100.,100.,1.]
const fixed_names=("rx","ry","rz","ux","uy","uz","mass_match","mass_final","launch","leg_one")

const free_names=(fixed_names...,"mass_initial","vx_initial","vy_final","leg_two")

function read_problem(dir)
    a,b=TOML.parsefile(joinpath(dir,"iniguess.toml"))["phase"]
    d=TOML.parsefile(joinpath(dir,"hddp-result.toml"))
    physical=d["diagnostics"]["parameters"]
    free=haskey(physical,"leg_two")
    names=free ? free_names : fixed_names
    steps=[d["parameter"][name]["scale"] for name in names]
    x=[physical[name] for name in names]
    lo=[get(d["parameter"][name],"lower",-Inf) for name in names]
    hi=[get(d["parameter"][name],"upper", Inf) for name in names]
    if free
        @test all(lo .<= x .<= hi)
        @test x[11]==a["state_node"][7] && x[12]==a["state_node"][4] && x[13]==b["state_node"][5]
        @test x[10]==hi[10] && x[11]==lo[11] && x[12:14]==hi[12:14]
    else
        @test all(lo .< x .< hi)
    end
    @test length(d["lagrange_multiplier"])==(free ? 15 : 16)
    @test x[1:7]==d["node"][2]["state"]
    @test x[8]==b["state_node"][7] && x[9]==a["et_node"] && x[10]==a["tof_fwd"]
    @test b["tof_back"]==(free ? -x[14] : -15067728.0) && length(a["control_fwd"])==length(b["control_back"])==60
    q=reshape([a["native_control_fwd"];b["native_control_back"]],4,40)
    z=vcat(q[1:1,:],q[2:4,:].*q[1:1,:])
    @test all(v->0<=v[1]<=1 && norm(v[2:4])<=v[1]+1e-14,eachcol(z))
    return (; left=a["state_node"]./scales, right=b["state_node"]./scales,
            x,steps,free,lo,hi,z,λ=d["lagrange_multiplier"],step2=b["tof_back"],
            saved=last(d["history"]["stationarity_gap"]["value"]),
            cost=d["diagnostics"]["objective"])
end

# The variable order is 10 or 14 static scalars, 20 chronological controls,
# then 20 controls marching backward. The infinity norm is invariant to
# the permutation of complete control columns.
function evaluation(p, n, j, h)
    x=ComplexF64.(p.x)
    count=length(x)
    if 1<=j<=count
        x[j]+=im*h*p.steps[j]
    end
    target=x[1:7]./scales
    initial=ComplexF64.(p.left)
    right=ComplexF64.(p.right)
    right[7]=x[8]
    step2=p.step2
    if p.free
        initial[7]=x[11]
        initial[4]=x[12]/scales[4]
        right[5]=x[13]/scales[5]
        step2=-x[14]
    end
    left=(; x=initial,z=view(p.z,:,1:20),duration=x[10]/2e7,force=5.,exhaust=.196)
    back=(; x=right,z=view(p.z,:,21:40),duration=step2/2e7,force=5.,exhaust=.196)
    f=StationarityCheck.terminal(left,n,j-count,h)
    b=StationarityCheck.terminal(back,n,j-count-80,h)
    d=[collect(f)-target;collect(b)-target;(x[9]-8e8)/1e5]
    p.free || push!(d,(x[9]+x[10]-p.step2-830135456)/1e6)
    J=.05*(initial[7]-f[7]+b[7]-x[8])
    return J,d
end

# Minimize (t-t0)^2+max(0,||v0||-t)^2 over 0<=t<=1, then project
# the direction vector onto the ball of radius t at the minimizing t.
function gaps(p,g)
    # Project the scaled descent direction against distances to each
    # physical bound. At an active bound the raw gradient may be nonzero.
    count=length(p.x)
    lower=(p.lo-p.x)./p.steps
    upper=(p.hi-p.x)./p.steps
    static=norm(clamp.(-g[1:count],lower,upper),Inf)
    control=0.
    for (z,grad) in zip(eachcol(p.z),eachcol(reshape(g[count+1:end],4,40)))
        s=z-grad
        v=s[2:4]
        r=norm(v)
        t=clamp(max(s[1],(s[1]+r)/2),0.,1.)
        w=r>t ? (t/r).*v : v
        control=max(control,norm(z-[t;w],Inf))
    end
    return max(static,control),static,control
end

function assess(p,n,h)
    D=zeros(1+length(p.λ),length(p.x)+length(p.z))
    for j in axes(D,2)
        J,r=evaluation(p,n,j,h)
        D[:,j] .= imag.([J;r])./h
    end
    J,r=evaluation(p,n,0,0.)
    g=D'*[1.;p.λ]
    wrong=D'*[1.;-p.λ]
    gap,static,control=gaps(p,g)
    return (; gradient=g, gap, static,control, wrong=first(gaps(p,wrong)),
            objective=real(J),residual=norm(real.(r),Inf))
end

function run(dir,out)
    ispath(out) && error("choose a new output path")
    @testset "Independent signed KKT test" begin
        p=read_problem(dir)
        a=assess(p,128,1e-20)
        b=assess(p,256,1e-20)
        c=assess(p,256,1e-16)
        delta=norm(b.gradient-a.gradient,Inf)
        roundoff=norm(b.gradient-c.gradient,Inf)
        report=Dict{String,Any}("variables"=>length(b.gradient),"constraints"=>length(p.λ),"rk4_subdivisions"=>256,
            "objective"=>b.objective,"residual_inf"=>b.residual,"saved_gap"=>p.saved,
            "independent_gap"=>b.gap,"static_gap"=>b.static,"control_gap"=>b.control,
            "reversed_multiplier_gap"=>b.wrong,"gradient_refinement"=>delta,
            "gradient_perturbation"=>roundoff)
        if p.free
            # First duration, launch mass, departure vx, arrival vy, second duration.
            active=b.gradient[10:14]
            @test active[2]>0 && all(<(0),active[[1,3,4,5]])
            report["active_gradients"]=Dict(zip(free_names[10:14],active))
        end
        println(report)
        flush(stdout)
        @test b.residual<1e-9
        @test b.gap<1e-8
        @test abs(b.gap-p.saved)<1e-9
        @test abs(p.cost-b.objective)<1e-9
        @test b.wrong>1.
        @test delta<1e-8
        @test roundoff<1e-11
        open(io->TOML.print(io,report;sorted=true),out,"w")
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("pass the transfer directory and a new report path")
    run(ARGS...)
end
end
