# Reuse the two MSJL input files. Only the HDDP boundary conditions change.
module FreeBoundaries
using HybridDifferentialDynamicProgramming, TOML, Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const root=normpath(joinpath(@__DIR__,"..","..","..","examples", "missions", "phases"))
const config=joinpath(root,"config.toml")
const guess=joinpath(root,"iniguess.toml")

function evaluate(supplement,target)
    c=load_msjl_phases(config,guess,supplement)
    st,t,z=solve_reference(c.problem;c.options...)
    @test st==:solved
    @test norm(z.residual,Inf)<=c.options.tol_feasible
    @test last(t,:stationarity_gap)[2]<=c.options.tol_optimal
    @test z.epoch_s[1] ≈ 8e8 atol=1e-5 rtol=0.
    @test length(z.λ)==14+length(c.extra["epoch_target"])
    @test all(p->p.lower<=z.parameters[p.name]<=p.upper,c.problem.parameters)
    @test all(>(0),z.durations_s)
    @test diff(z.epoch_s) ≈ z.durations_s atol=1e-6 rtol=0.
    @test all(<(0),diff(z.nodes[7,:]))
    h=thrust_history(c.problem,z)
    @test maximum(h.magnitude_N)<=.5+1e-14
    @test all(iszero,h.mass_used_kg[iszero.(h.flow_equivalent_N)])
    @test h.mass_used_kg ≈ h.predicted_mass_used_kg atol=1e-9 rtol=0.
    mass=sum(h.mass_used_kg)
    @test mass ≈ z.nodes[7,1]-z.nodes[7,end] atol=1e-8 rtol=0.
    @test z.cost ≈ .05mass atol=1e-10
    files=save_msjl_phases(c,st,t,z,target)
    restart=load_msjl_phases(config,files.guess,files.supplement)
    @test restart.options.initial_multipliers==z.λ
    st2,t2,z2=solve_reference(restart.problem;restart.options...)
    @test st2==:solved
    @test length(t2[:cost])==1 && !last(t2,:update)[2]
    @test z.nodes==z2.nodes && z.epoch_s==z2.epoch_s
    @test all(a.x_all==b.x_all && a.u_all==b.u_all for (a,b) in zip(z.phases,z2.phases))
    for (j,phase) in enumerate(z.phases)
        law=load_policy_from_toml(joinpath(target,"hddp-policy-$j.toml"))
        @test law.λ_ref==z.λ && law.p==z.p
        @test law.α_all==phase.policy.α_all && law.β_all==phase.policy.β_all && law.γ_all==phase.policy.γ_all
        @test size(law.γ_all)==(4,length(z.λ),20)
    end
    return Dict("launch_mass_kg"=>z.nodes[7,1],"match_mass_kg"=>z.nodes[7,2],
        "final_mass_kg"=>z.nodes[7,3],"fuel_kg"=>mass,"flight_s"=>z.durations_s,
        "initial_vx_km_s"=>z.nodes[4,1],"final_vy_km_s"=>z.nodes[5,3],
        "arrival_s"=>last(z.epoch_s),"iterations"=>length(t[:cost]),"coasts"=>count(iszero,h.flow_equivalent_N),
        "decision_count"=>length(z.p)+160,"equalities"=>length(z.λ),"restart_iterations"=>length(t2[:cost]),
        "residual_inf"=>norm(z.residual,Inf),"stationarity"=>last(t,:stationarity_gap)[2])
end

function run(out)
    BLAS.set_num_threads(1)
    isdir(out) || mkdir(out)
    report=joinpath(out,"boundaries.toml")
    saved=joinpath(out,"free")
    (ispath(report)||ispath(saved)) && error("choose a new output directory")
    baseline=TOML.parsefile(joinpath(root,"hddp.toml"))
    free=joinpath(root,"hddp-free.toml")
    full=TOML.parsefile(free)
    cases=Dict{String,Any}()
    @testset "Boundary decisions in the same two-arc transfer" begin
        # Add each freedom without changing the scale, seed or force limits.
        # The two timing alternatives also use the original endpoint states.
        for (name,nfree,times) in (("mass",1,0),("departure",2,0),("both",3,0),
                ("endpoints_and_first",3,1),("first",0,1),("durations",0,2))
            mktempdir() do tmp
                d=deepcopy(baseline)
                for (j,k,id) in ((1,"mass","mass_initial"),(1,"vx","vx_initial"),(3,"vy","vy_final"))[1:nfree]
                    d["parameter"][id]=full["parameter"][id]
                    get!(d["node"][j],"free",Dict{String,Any}())[k]=id
                end
                times>0 && pop!(d["epoch_target"])
                if times==2
                    d["parameter"]["leg_two"]=full["parameter"]["leg_two"]
                    d["arc"][2]=full["arc"][2]
                end
                f=joinpath(tmp,"conditions.toml")
                open(io->TOML.print(io,d;sorted=true),f,"w")
                cases[name]=evaluate(f,joinpath(tmp,"run"))
            end
        end
        c=cases["free"]=evaluate(free,saved)
        @test c["decision_count"]==174 && c["equalities"]==15
        @test c["flight_s"]==[16574500.8,16500000.]
        @test c["launch_mass_kg"]==950. && c["initial_vx_km_s"]==9.9 && c["final_vy_km_s"]==-14.8
        @test c["fuel_kg"] ≈ 264.634795984 atol=1e-6
        @test c["final_mass_kg"] ≈ 685.365204016 atol=1e-6
        for names in (("mass","departure","both","endpoints_and_first","free"),("first","durations","free"))
            @test all(<(0),diff([cases[k]["fuel_kg"] for k in names]))
        end
    end
    open(io->TOML.print(io,cases;sorted=true),report,"w")
end

if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
