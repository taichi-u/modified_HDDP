# Optional cross-check using the pinned reader from a local MSJL checkout.
# This reuses the digest checks and legacy round-trip regression suite.
include(joinpath(@__DIR__,"..","2026-12-12-thrust","check-msjl-reader.jl"))
module PhaseReaderCheck
using Test, TOML, LinearAlgebra, HybridDifferentialDynamicProgramming
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
import ..MSJLReaderCheck
const MS=MSJLReaderCheck.MultipleShooting
const dir=normpath(joinpath(@__DIR__,"..","..","..","examples", "missions", "phases"))

@testset "MSJL f978752 reads the signed two-phase restart, $name" for name in ("hddp.toml","hddp-free.toml")
    cfg,ini,sup=[joinpath(dir,f) for f in ("config.toml","iniguess.toml",name)]
    c=load_msjl_phases(cfg,ini,sup)
    status,trace,z=solve_shooting(c.problem;c.options...)
    @test status==:solved
    mktempdir() do out
        f=save_msjl_phases(c,status,trace,z,joinpath(out,"run"))
        config=HybridDifferentialDynamicProgramming.msjl_toml(cfg)
        aux=MS.initialize_auxdata(config,Vector{Dict{String,Any}}(config["phase"]))
        parsed=TOML.parsefile(f.guess)
        phases=MS.build_phase_variables(parsed,aux)
        MS.validate_phase_variables(phases)
        @test length(phases)==2
        for (i,key,anchor) in ((1,"fwd",1),(2,"back",3))
            a=phases[i]
            @test a["state_node"] ≈ z.nodes[:,anchor]
            @test a["et_node"] ≈ z.epoch_s[anchor]
            @test a["tof_"*key] ≈ (i==1 ? 1 : -1)*z.durations_s[i]
            @test a["et_node"]+a["tof_"*key] ≈ z.epoch_s[2]
            q=a["control_"*key]
            expected=z.phases[i].u_all
            @test q == (i==1 ? expected : reverse(expected;dims=2))
            force=MS.physical_thrust(q,aux[i])
            h=thrust_history(c.problem.phases[i],z,i)
            @test force ≈ (i==1 ? h.components_N : reverse(h.components_N;dims=2))
            @test maximum(norm,eachcol(force)) <= .5+eps()
        end
    end
end
end
