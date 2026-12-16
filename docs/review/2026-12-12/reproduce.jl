# Reproduce the observations in the December review on the referenced revision.
# Run with julia --project=. --compiled-modules=no --pkgimages=no docs/review/2026-12-12/reproduce.jl
module HDDPReview
using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Test
const H = HybridDifferentialDynamicProgramming
const D = H.Dynamics
const root = normpath(joinpath(@__DIR__, "..", "..", ".."))
const lqr = load_trjdata_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/iniguess001.toml"))
const cfg = load_config_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/hddp001.toml"))
const report = Dict{String, Any}("runtime"=>string(VERSION), "base"=>"d4c3f39b46ebbae1fe200df75eb555cbf0e2043c")
const opt = (; λ₁⁺=1e-3, λ_max=1e25, κ_easy=1e-3, nearly_zero=1e-15, max_iter=1000)
function record(id; kwargs...)
    report[id] = Dict(string(k)=>v for (k,v) in kwargs)
    println(id, "  ", report[id]); flush(stdout)
end

# Instrument a copy of solve in memory. The original solver and source files stay intact.
# Only compile the reviewed solve body, after checking the source lines used as anchors.
function instrument()
    src = readlines(joinpath(root, "src","HybridDifferentialDynamicProgramming.jl"))
    @assert occursin("function solve(",src[149]) && strip(src[382])=="end"
    @assert strip(src[322])=="traj.x_all .= traj_new.x_all"
    @assert strip(src[323])=="Δx_all .= traj_new.x_all .- traj.x_all"
    src[149] = "function audit_solve(observations, prob::HDDP; kwargs...)"
    src[322] = "before = copy(traj.x_all)\n" * src[322]
    src[323] *= "\npush!(observations, (old=before,new=copy(traj.x_all),saved=copy(Δx_all)))"
    Base.include_string(H, join(src[149:382],"\n"), "audit_solve.jl")
    # One-factor comparison: only change the feasibility predicate. Keep trace
    # fields unchanged and independently measure the returned terminal state.
    fix = readlines(joinpath(root,"src","HybridDifferentialDynamicProgramming.jl"))
    fix[149] = "function audit_feasible(prob::HDDP; kwargs...)"
    fix[272] = replace(fix[272], "sum(costs.ψ_constr)" => "norm(costs.ψ_constr, Inf)")
    Base.include_string(H, join(fix[149:382],"\n"), "audit_feasible.jl")
    # Observe the scale that would act on the same unscaled gains when
    # supplied with the actual previous trajectory increment.
    bs = readlines(joinpath(root,"src","backward_sweep.jl"))
    @assert occursin("β_k = option.backward.safe_guard_param",bs[135])
    bs[44] = replace(bs[44],"backward_sweep("=>"audit_backward(scales, realdx, ")
    bs[135] = """
        cap = option.backward.safe_guard_param * norm(α_k .+ option.backward.near_zero_s)
        scales[k] = cap / max(cap, norm(β_k * realdx[:,k]))
    """ * bs[135]
    Base.include_string(H,join(bs[44:173],"\n"),"audit_backward.jl")
    src[149] = "function audit_guard(scales, prob::HDDP; kwargs...)"
    src[268] = replace(src[268], "backward_sweep("=>"audit_backward(scales, realdx, ")
    src[210] *= "\nrealdx = copy(Δx_all)"
    src[323] = "Δx_all .= traj_new.x_all .- traj.x_all\nrealdx .= traj.x_all .- before"
    Base.include_string(H,join(src[149:382],"\n"),"audit_guard.jl")
end
instrument()

@testset "HDDP current behavior" begin
    @testset "F01" begin
        o = Any[]
        prob = HDDP(LQR(),deepcopy(lqr))
        st, _, tr = H.audit_solve(o,prob; cfg...,is_silent=true)
        st0, _, tr0 = solve(prob; cfg...,is_silent=true)
        a = first(o)
        Δ = a.new - a.old
        record("F01", status=string(st), updates=length(o), real_norm=norm(Δ), saved_norm=norm(a.saved),
               real_max=maximum(abs,Δ), sample=Δ[:,end], same=tr.x_all==tr0.x_all && st==st0,
               dx1=Δ[1,:], dx2=Δ[2,:], stored1=a.saved[1,:])
        @test st==st0==:solved && tr.x_all==tr0.x_all
        @test norm(Δ)>0 && iszero(a.saved)
        scales=ones(prob.n_stage)
        stg,_,zg=H.audit_guard(scales,prob;cfg...,is_silent=true)
        record("F01_guard",min_scale=minimum(scales),n_reduced=count(<(1.),scales),
               scales=scales,same=stg==st0 && zg.x_all==tr0.x_all)
        @test stg==st0 && zg.x_all==tr0.x_all
    end
    @testset "F02" begin
        g = deepcopy(lqr)
        for (sign,amp,m,id) in ((-1,1e-6,LQR(cxf=[0.,0.]),"F02"), (1,1e-6,LQR(cxf=[0.,0.]),"F02_positive"),
                                (-1,1e-8,LQR(),"F02_default"), (1,1e-8,LQR(),"F02_default_positive"))
            g["phase"][1]["state_node"] = [sign*amp, 0.]
            st,t,z = solve(HDDP(m,deepcopy(g)); is_silent=true)
            ψ = phase_constraint_func(m,z.x_all[:,end],z.p)
            record(id,status=string(st), residual=ψ,
                   steps=length(t[:cost]), infinity=norm(ψ,Inf), logged=last(t,:phase_constraint)[2],
                   predicted=last(t,:dj_exp)[2])
            if sign<0
                @test st==:solved && norm(ψ,Inf)>1e-10
            else
                @test st==:solved && norm(ψ,Inf)<1e-10
            end
        end
        g["phase"][1]["state_node"]=[(1+39*.15)*1.e-8,-1.e-8]
        sc,tc,zc=solve(HDDP(LQR(),g); is_silent=true)
        record("F02_cancel",status=string(sc),residual=zc.x_all[:,end],logged=last(tc,:phase_constraint)[2],steps=length(tc[:cost]))
        @test sc==:solved && norm(zc.x_all[:,end],Inf)>1e-10
        for (tag,state) in (("negative",[-1e-8,0.]),("positive",[1e-8,0.]),("cancel",[(1+39*.15)*1e-8,-1e-8]))
            g["phase"][1]["state_node"]=state
            sf,tf,zf=H.audit_feasible(HDDP(LQR(),g);is_silent=true)
            record("F02_norm_"*tag,status=string(sf),residual=zf.x_all[:,end],steps=length(tf[:cost]))
            @test sf==:solved && norm(zf.x_all[:,end],Inf)<1e-10
        end
    end
    @testset "F03" begin
        m = LQR(cxf=[0.1,0.1],max_thrust=0.8)
        st,t,z = solve(HDDP(m,deepcopy(lqr)), max_minor_iter=1000, trust_region=(; Δ_ini=1e5),forward=(;is_saturated=false),is_silent=true)
        peak = maximum(abs,z.u_all)
        record("F03",status=string(st),peak=peak,excess_percent=100*(peak/0.8-1),
               violations=count(>(0.8),abs.(z.u_all)),control=vec(z.u_all),cost=last(t,:cost)[2],
               max_g=maximum(stage_constraint_func(m,z.x_all,z.u_all,NaN,z.p)))
        @test st==:solved && peak>0.8
    end
    @testset "F04 to F05" begin
        _,st4,s4 = H.trustregion_quadprog(zeros(1,1),[1.],1.,opt)
        record("F04",status=string(st4),step=string(s4))
        @test st4==:cholesky_fail
        reg,st5,s5 = H.trustregion_quadprog(fill(-1.,1,1),[0.],1.,opt)
        # One stage with negative curvature. Read the actual policy even if the
        # subsequent (separate) multiplier subproblem fails.
        g=deepcopy(lqr)
        g["phase"][1]["state_node"]=[0.,0.]
        g["phase"][1]["control_fwd"]=[[0.]]
        p=HDDP(LQR(cu=-0.5,cxf=[0.,0.]),g)
        z=Trajectory(zeros(2,2),zeros(1,1),zeros(2),[10.])
        pol=ControlPolicy(zeros(1,1),zeros(1,2,1),zeros(1,2,1))
        dif=Differentials(H.DiffFxup(2,1,1,1),H.DiffLxup(2,1,1,1),H.Diffϕx(2),H.DiffGxup(2,1,1,1,1),H.Diffψx(2,2))
        options=(;trust_region=merge(opt,(;ϵ_svd=1e-8,scaling_for_λ=10.)),
                 backward=(;near_zero_s=1e-20,near_zero_l=1e-15,is_silent_quadprog=true,safe_guard_param=1e3))
        H.forward_sweep_diff(p,z,dif,options)
        bst,_,_,pol,_=H.backward_sweep(p,H.OSQP.Model(),z,zeros(2,2),dif,1.,zeros(2,2),H.DiffVxλ(2,2,1),pol,zeros(2),options)
        record("F05", status=string(st5), step=only(s5), alpha=only(pol.α_all), modified=reg[1,1],
               subsequent_status=string(bst),curvature=only(dif.dl.duu))
        @test abs(only(s5))==1 && iszero(pol.α_all) && only(dif.dl.duu)==-1.
    end
    @testset "F06" begin
        y = [1.,0.,0.,0.,1.,0.,1.,0.,0.,0.]
        it = D.TwoBodySundmanPropagator(y,(0.,.01);μ=1.,need_stm=true)
        lens = [length(y)]
        for i in 1:2
            D.propagate(it)
            push!(lens,length(y))
        end
        record("F06", lengths=lens, same_object=y===it.x0)
        @test lens==[10,1110,2210]
    end
    @testset "F07" begin
        _,_,z = solve(HDDP(LQR(),deepcopy(lqr)); cfg...,is_silent=true)
        err = try generate_trjdata(z); nothing catch e; e end
        data = generate_trjdata(z;title="demo")
        record("F07",exception=string(typeof(err)), title=data["title"])
        @test err isa UndefVarError && err.var==:file_trjdata
        @test data["title"]=="demo"
    end
    @testset "F08" begin
        m=DestinySpiral(μ=1.)
        f=phase_constraint_func(m,[1.,0.,0.,0.,1.,0.,1.],NaN)
        record("F08",residual=string(only(f)))
        @test isnan(only(f))
    end
    @testset "F09" begin
        g=deepcopy(lqr)
        push!(g["phase"],deepcopy(first(g["phase"])))
        g["phase"][2]["state_node"]=[23.,45.]
        p=HDDP(LQR(),g)
        s,t,z=solve(p;cfg...,is_silent=true)
        s0,t0,z0=solve(HDDP(LQR(),deepcopy(lqr));cfg...,is_silent=true)
        nout=length(generate_trjdata(z;title="test")["phase"])
        record("F09",phases=p.m_phase,stages=p.n_stage,out=nout,same=z.x_all==z0.x_all && z.u_all==z0.u_all)
        @test p.m_phase==2 && s==s0 && z.x_all==z0.x_all && z.u_all==z0.u_all && nout==1
    end
    @testset "F10" begin
        s,t,z=solve(HDDP(LQR(),deepcopy(lqr));cfg...,max_minor_iter=1)
        record("F10",status=string(s), trace=length(t[:cost]), printed=length(t[:cost])-1,accepted=last(t,:update)[2])
        @test s==:forward_success && length(t[:cost])==1
    end
    @testset "F11" begin
        y = [1.,0.,0.,0.,1.,0.,1.,0.,0.,0.]
        tb=D.TwoBodyPropagator(y,(0.,1.);μ=1.,need_stm=false)
        t,x=D.propagate(tb;maxiters=1,dt=0.01,adaptive=false)
        record("F11",requested=1.,reached=last(t),position=x[1:3,end],returned_samples=length(t))
        @test last(t)<1. && all(isfinite,x)
    end
    @testset "F12" begin
        _,st,s = H.trustregion_quadprog(ones(1,1),[NaN],1.,opt)
        record("F12",status=string(st),step=string(s))
        @test st==:optimal && !all(isfinite,s)
    end
    @testset "F13" begin
        g = deepcopy(lqr)
        m = LQR(max_thrust=0.)
        prob=HDDP(m,g)
        n=prob.n_stage
        tr=Trajectory(zeros(2,n+1),zeros(1,n),zeros(2),[10.])
        pol=ControlPolicy(zeros(1,n),zeros(1,2,n),zeros(1,2,n))
        cc=CostConstraints(zeros(n),0.,zeros(2))
        z,_=H.forward_sweep_propagate(prob,tr,pol,.1,deepcopy(tr),cc,(;forward=(;is_saturated=true,safe_guard_param=1000.)))
        record("F13",control=string(z.u_all[1,1]),state=string(z.x_all[:,2]))
        @test isnan(z.u_all[1,1])
    end
    @testset "F14" begin
        # An empty trace must not mask a failure when the solver prints its summary.
        p=HDDP(LQR(cu=0.,cxf=[0.,0.]),deepcopy(lqr))
        kwargs=(;trust_region=(;Δ_ini=1e-8,Δ_min=1e-8),max_minor_iter=1)
        st,t,_=solve(p; kwargs...,is_silent=true)
        err=try solve(p;kwargs...,is_silent=false); nothing catch e; e end
        record("F14",silent_status=string(st),verbose_error=string(typeof(err)))
        @test st==:trust_region_failed && err isa KeyError
    end
    open(joinpath(@__DIR__,"observations.toml"),"w") do io
        TOML.print(io,report;sorted=true)
    end
end
end
