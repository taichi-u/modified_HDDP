@testset "Use shooting multipliers as a warm start" begin
    base=joinpath(@__DIR__,"../..","examples", "missions", "phases")
    cfg,ini,sup=[joinpath(base,f) for f in ("config.toml","iniguess.toml","hddp.toml")]
    c=load_msjl_phases(cfg,ini,sup)
    @test !haskey(c.options,:initial_multipliers)
    st,t,z=solve_shooting(c.problem;c.options...)
    @test st==:solved && length(z.λ)==16 && !iszero(z.λ)
    mktempdir() do tmp
        files=save_msjl_phases(c,st,t,z,joinpath(tmp,"first"))
        extra=TOML.parsefile(files.supplement)
        @test extra["lagrange_multiplier"]==z.λ
        @test all(q->q["state_units"]==["km","km","km","km/s","km/s","km/s","kg"],extra["trajectory"])
        again=load_msjl_phases(cfg,files.guess,files.supplement)
        @test again.options.initial_multipliers==z.λ
        _,_,seed=solve_shooting(again.problem;again.options...,max_minor_iter=0)
        @test seed.λ==z.λ && all(q->q.λ==z.λ,seed.phases)
        seed.λ[1]+=1.
        @test again.options.initial_multipliers==z.λ
        @test seed.phases[1].λ==z.λ
        ss,tt,zz=solve_shooting(again.problem;again.options...)
        @test ss==:solved && !any(Base.values(tt,:update))
        @test zz.nodes ≈ z.nodes atol=1e-6 rtol=0.
        @test zz.λ ≈ z.λ atol=1e-7 rtol=1e-7
        @test all(a->a.λ==zz.λ==a.policy.λ_ref,zz.phases)
        @test again.options.initial_multipliers==z.λ
        for bad in (z.λ[2:end],fill(NaN,16),fill(true,16),"bad")
            @test_throws ArgumentError solve_shooting(again.problem;again.options...,initial_multipliers=bad,max_minor_iter=0)
            extra["lagrange_multiplier"]=bad
            path=joinpath(tmp,"bad.toml")
            open(io->TOML.print(io,extra),path,"w")
            @test_throws ArgumentError load_msjl_phases(cfg,files.guess,path)
        end
        zz.λ[1]=Inf
        @test_throws ArgumentError save_msjl_phases(again,ss,tt,zz,joinpath(tmp,"invalid"))
        @test !isdir(joinpath(tmp,"invalid"))
    end
    for opt in ((;max_minor_iter=true),(;initial_weight=true),(;tol_optimal=NaN),(;tol_feasible=Inf))
        @test_throws ArgumentError solve_shooting(c.problem;opt...)
    end
end
