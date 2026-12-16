@testset "Signed MSJL two-phase transfer and restart" begin
    H=HybridDifferentialDynamicProgramming
    data=joinpath(@__DIR__,"../..","examples", "missions", "phases")
    cfg,ini,sup=[joinpath(data,f) for f in ("config.toml","iniguess.toml","hddp.toml")]
    c=load_msjl_phases(cfg,ini,sup)
    p=c.problem
    @test length(p.phases)==2
    @test length(p.parameters)==10
    @test p.phases[1].direction==:forward && p.phases[2].direction==:backward
    @test c.anchors == Dict(1=>1,2=>3)
    @test all(a -> iszero(a.controls[1,:]),p.phases)
    st,t,z=solve_shooting(p;c.options...)
    @test st == :solved
    @test z.parameters.mass_final ≈ 603.26413072963 atol=1e-6
    @test z.parameters.mass_match ≈ 733.35497 atol=2e-4
    @test z.epoch_s ≈ [800000000.,815067728.,830135456.] atol=1e-5 rtol=0.
    @test z.durations_s ≈ fill(15067728.,2) atol=1e-5 rtol=0.
    @test z.nodes[:,1]==c.guess["phase"][1]["state_node"]
    @test z.nodes[1:6,3]==c.guess["phase"][2]["state_node"][1:6]
    @test z.cost ≈ .05*(1000-z.parameters.mass_final) atol=5e-9
    @test last(t,:phase_constraint)[2]==norm(z.residual,Inf)<1e-9
    @test last(t,:stationarity_gap)[2]<1e-8
    @test norm(z.phases[1].x_all[:,end]-z.phases[2].x_all[:,1],Inf)<2e-9
    @test all(q->all(diff(q.x_all[7,:]).<=1e-10),z.phases)
    hist=thrust_history(p,z)
    @test length(hist.elapsed_s)==41
    @test norm(hist.elapsed_s-collect(0:40)*753386.4,Inf) <= 1e-6
    @test maximum(abs,diff(hist.elapsed_s).-753386.4) <= 1e-7
    @test maximum(hist.magnitude_N)<=.5+1e-13
    @test hist.magnitude_N ≈ norm.(eachcol(hist.components_N)) atol=1e-14
    @test hist.mass_used_kg ≈ hist.predicted_mass_used_kg atol=1e-9
    @test sum(hist.mass_used_kg) ≈ 1000-z.parameters.mass_final atol=1e-7
    @test all(iszero,hist.mass_used_kg[iszero.(hist.magnitude_N)])
    # Same orbital transfer as the original single-arc code.
    orig=HDDP(TwoBodyProblem(control_formulation=:magnitude_relaxed_direction),
        load_trjdata_from_toml(joinpath(@__DIR__, "../../data/twobody_traj_iniguess001.toml")))
    old,_,reference=solve_projected(orig;is_silent=true,record_policy=false)
    @test old==:solved
    @test abs(reference.x_all[7,end]-z.parameters.mass_final)<1e-6
    @test maximum(abs,hist.components_N-thrust_history(orig.model,reference).components_N)<1e-5
    @test maximum(abs,hcat(z.phases[1].x_all,z.phases[2].x_all[:,2:end])-reference.x_all)<1e-3
    mktempdir() do dir
        out=joinpath(dir,"signed")
        before=deepcopy(c.extra)
        files=save_msjl_phases(c,st,t,z,out)
        @test isequal(c.extra,before)
        @test_throws ArgumentError save_msjl_phases(c,st,t,z,out)
        @test length(readlines(files.thrust))==41
        @test basename(files.guess)==basename(ini)
        guess=TOML.parsefile(files.guess)
        arcs=guess["phase"]
        extra=TOML.parsefile(files.supplement)
        @test extra["diagnostics"]["status"]=="solved"
        @test abs(extra["diagnostics"]["mass_balance_error_kg"]) < 1e-9
        d=extra["diagnostics"]
        @test d["accepted_updates"]==count(Base.values(t,:update))
        @test d["last_checked_gap"]==last(t,:stationarity_gap)[2]
        @test d["predicted_mass_used_kg"]==sum(hist.predicted_mass_used_kg)
        @test d["coast_mass_loss_kg"]==0.
        @test d["relaxation_gap_kg"]<1e-9
        @test arcs[1]["tof_fwd"]>0 && arcs[2]["tof_back"]<0
        @test arcs[1]["et_node"]+arcs[1]["tof_fwd"] ≈
              arcs[2]["et_node"]+arcs[2]["tof_back"] atol=1e-6 rtol=0.
        @test arcs[2]["native_control_back"]==vec(reverse(z.phases[2].u_all;dims=2))
        for (i,a) in enumerate(z.phases)
            r=extra["trajectory"][i]
            @test all(diff(r["et_s"]).>0.)
            @test length(r["state_by_node"])==21
            snap=load_policy_from_toml(joinpath(out,r["policy_file"]))
            @test snap.x_ref==a.x_all && snap.u_ref==a.u_all && snap.λ_ref==z.λ
            @test snap.direction==p.phases[i].direction && snap.p==z.p
            @test snap.method==:linearized && snap.coordinates==:cone
            @test size(snap.γ_all)==(4,16,20)
            @test snap.β_all==a.policy.β_all && snap.γ_all==a.policy.γ_all
        end
        again=load_msjl_phases(cfg,files.guess,files.supplement)
        st2,t2,z2=solve_shooting(again.problem;again.options...)
        @test st2==:solved
        @test z2.nodes ≈ z.nodes atol=1e-6 rtol=1e-12
        @test z2.cost ≈ z.cost atol=1e-7
        @test all(norm(a.x_all-b.x_all,Inf)<1e-6 for (a,b) in zip(z.phases,z2.phases))
        @test norm(thrust_history(again.problem,z2).components_N-hist.components_N,Inf)<1e-7
        @test z2.parameters.mass_final ≈ z.parameters.mass_final atol=1e-7
        bad=deepcopy(z)
        bad.phases[2].x_all[7,end]*=.95
        @test_throws ArgumentError save_msjl_phases(c,st,t,bad,joinpath(dir,"invalid"))
        @test !isdir(joinpath(dir,"invalid"))
        for edit in (v->(v.nodes[1,2]+=1.),v->(v.epoch_s[2]-=1.),v->(v.durations_s[2]+=1.),
                     v->(v.residual[2]+=1.),v->(v.residual[end]=NaN),v->(v.residual[end]+=1.),
                     v->(v.p[1]+=1.),
                     v->(v.phases[1].policy.u_ref[2,1]+=.1),v->(v.phases[1].λ[1]+=1.))
            other=deepcopy(z)
            edit(other)
            @test_throws ArgumentError save_msjl_phases(c,st,t,other,joinpath(dir,"invalid"))
            @test !isdir(joinpath(dir,"invalid"))
        end
        function trial(change)
            docs=deepcopy.((H.msjl_toml(cfg),H.msjl_toml(ini),TOML.parsefile(sup)))
            change(docs...)
            paths=[joinpath(dir,"input-$k.toml") for k in 1:3]
            for (path,doc) in zip(paths,docs)
                open(io->TOML.print(io,doc),path,"w")
            end
            return load_msjl_phases(paths...)
        end
        for change in ((a,b,d)->(d["format"]="other"),
                       (a,b,d)->(b["phase"][2]["tof_back"]*= -1),
                       (a,b,d)->(b["phase"][2]["et_node"]+=1),
                       (a,b,d)->(b["phase"][2]["tau_back"][3]+=.01),
                       (a,b,d)->(d["node"][2]["free"]["vx"]="unknown"),
                       (a,b,d)->(d["node"][2]["free"]["speed"]="ux"),
                       (a,b,d)->(d["parameter"]["leg_one"]["lower"]=0.),
                       (a,b,d)->(d["parameter"]["mass_match"]["lower"]=0.),
                       (a,b,d)->(d["target_frame"]="J2000"),
                       (a,b,d)->(d["solver"]["other"]=3),
                       (a,b,d)->(d["arc"][2]=d["arc"][1]),
                       (a,b,d)->(d["arc"][2]["optimize_control"]=false),
                       (a,b,d)->(d["node"][2]["fre"]=Dict("mass"=>"mass_match")),
                       (a,b,d)->(d["epoch_target"][1]["scales_s"]=1.),
                       (a,b,d)->(d["node"][2]["free"]["x"]=true),
                       (a,b,d)->(b["phase"][1]["tof_back"]=-1.),
                       (a,b,d)->(d["epoch_target"][1]["node"]=0))
            @test_throws ArgumentError trial(change)
        end
        @test_throws DimensionMismatch trial((a,b,d)->pop!(d["node"]))
        muted=trial((a,b,d)->(d["solver"]["record_policy"]=false))
        st3,t3,z3=solve_shooting(muted.problem;muted.options...)
        @test st3==st && all(isnothing(a.policy) for a in z3.phases)
        @test z3.p==z.p && z3.cost==z.cost
        h=save_msjl_phases(muted,st3,t3,z3,joinpath(dir,"no-feedback"))
        @test !isfile(joinpath(dirname(h.guess),"hddp-policy-1.toml"))

        # A single MSJL phase can use both time directions from one interior
        # anchor. Give the arcs different grids and nonuniform commands.
        both=trial() do a,b,d
            pop!(a["phase"])
            firstarc,lastarc=b["phase"]
            d["node"]=[Dict("state"=>firstarc["state_node"]),Dict{String,Any}(),
                       Dict("state"=>lastarc["state_node"])]
            d["arc"]=[Dict("phase_index"=>1,"direction"=>dir,"optimize_controls"=>false)
                       for dir in ("backward","forward")]
            for k in ("epoch_target","epoch_parameter","parameter")
                delete!(d,k)
            end
            ph=Dict{String,Any}("state_node"=>z.nodes[:,2],"et_node"=>d["epoch_s"]+3600.,
                "tof_back"=>-3600.,"tof_fwd"=>1800.,"tau_back"=>[0.,.5,1.],
                "tau_fwd"=>[0.,1.],"control_back"=>[.1,.2,0.,0.,0.,0.],
                "control_fwd"=>[0.,.3,0.])
            b["phase"]=[ph]
        end
        @test both.anchors==Dict(1=>2)
        @test both.problem.phases[1].controls[1,:] ≈ [.4,.2]
        @test isempty(both.problem.parameters)
        sb,tb,zb=solve_shooting(both.problem;both.options...,max_minor_iter=0)
        @test sb==:max_minor_iter
        @test zb.epoch_s==[800100000.,800103600.,800105400.]
        @test zb.phases[1].x_all[:,end]==zb.phases[2].x_all[:,1]
        hb=thrust_history(both.problem,zb)
        @test hb.magnitude_N ≈ [.2,.1,.3]
        @test hb.elapsed_s ≈ [0.,1800.,3600.,5400.]
        dest=save_msjl_phases(both,sb,tb,zb,joinpath(dir,"bidirectional"))
        @test TOML.parsefile(dest.guess)["phase"][1]["control_back"] ≈ [.1,.2,0.,0.,0.,0.]
        @test !haskey(TOML.parsefile(dest.supplement)["diagnostics"],"last_checked_gap")
        check=load_msjl_phases(joinpath(dir,"input-1.toml"),dest.guess,dest.supplement)
        @test all(x.controls==y.controls for (x,y) in zip(check.problem.phases,both.problem.phases))

        # A commanded throttle with a shorter direction still consumes
        # propellant. The other zero-throttle samples are actual coasts.
        relaxed=trial() do a,b,d
            ph=b["phase"][2]
            ph["control_formulation"]="magnitude_relaxed_direction"
            ph["native_control_back"]=zeros(80)
            ph["native_control_back"][1:4]=[.4,.5,0.,0.]
            ph["control_back"][1]=.1
        end
        sr,tr,zr=solve_shooting(relaxed.problem;relaxed.options...,max_minor_iter=0)
        fr=save_msjl_phases(relaxed,sr,tr,zr,joinpath(dir,"relaxed"))
        dr=TOML.parsefile(fr.supplement)["diagnostics"]
        @test dr["coast_mass_loss_kg"]==0.
        @test dr["relaxation_gap_kg"] ≈ .1*753386.4/(9.8*2000)
        @test dr["mass_used_kg"] ≈ 2dr["relaxation_gap_kg"] atol=1e-10
        @test dr["accepted_updates"]==0

        # Do not silently re-scale a variable from its new initial value.
        inferred=trial((a,b,d)->delete!(d["parameter"]["mass_final"],"scale"))
        si,ti,zi=solve_shooting(inferred.problem;inferred.options...,max_minor_iter=2)
        fout=save_msjl_phases(inferred,si,ti,zi,joinpath(dir,"scale"))
        reread=load_msjl_phases(cfg,fout.guess,fout.supplement)
        @test zi.parameters.mass_final!=inferred.guess["phase"][2]["state_node"][7]
        @test [v.scale for v in inferred.problem.parameters]==[v.scale for v in reread.problem.parameters]
        @test !haskey(inferred.extra["parameter"]["mass_final"],"scale")
    end
end
