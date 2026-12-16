# Additional stress cases. This script records diagnostic exits separately
# from the optimized trajectories, and never replaces any input file.
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const data = normpath(joinpath(@__DIR__,"..","..","..","data"))

function coast_example()
    report = Dict{String,Any}()
    for suffix in ("","-native")
        base = joinpath(@__DIR__, "../../../examples/missions/two_arc_rendezvous")
        c = load_msjl_case(joinpath(base,"config"*suffix*"001.toml"),
            joinpath(base,"iniguess001.toml"),joinpath(base,"hddp"*suffix*"001.toml"))
        c.problem.u_all_guess .= 0.0
        st,t,z = solve_reference(c.problem; max_minor_iter=0,is_silent=true)
        h = thrust_history(c.problem.model,z)
        @test all(iszero,h.magnitude_N)
        @test all(iszero,h.mass_used_kg) == !isempty(suffix)
        @test h.predicted_mass_used_kg ≈ h.mass_used_kg atol=1e-11
        report[c.problem.model.params.control_formulation] = Dict(
            "seconds"=>last(h.elapsed_s), "coast_loss_kg"=>sum(h.mass_used_kg),
            "flow_equivalent_N"=>first(h.flow_equivalent_N))
    end
    return report
end

function stress_case(C, name; full=false, archived=false)
    m = C(control_formulation=:magnitude_relaxed_direction)
    raw = load_trjdata_from_toml(joinpath(data, name*".toml"))
    if full
        # Reproduce the long zero-thrust start in the original example.
        only(raw["phase"])["control_fwd"] = [zeros(12000) for _ in 1:3]
    end
    p = HDDP(m,raw)
    _,_,start = solve_reference(p;is_silent=true,max_minor_iter=0)
    start_cost = sum(stage_cost_func(m,start.x_all[:,1:end-1],start.u_all,NaN,p.p)) +
        phase_cost_func(m,start.x_all[:,end],p.p)
    initial = norm(phase_constraint_func(m,start.x_all[:,end],p.p),Inf)
    # Seven iterations suffice to catch the first runaway barrier step.
    settings = archived ? load_config_from_toml(joinpath(data,"destiny_spiral_config001.toml")) :
        (; max_minor_iter=full ? 7 : 300, tol_feasible=1e-10)
    st,t,z = solve_reference(p;settings...,is_silent=true)
    r = norm(phase_constraint_func(m,z.x_all[:,end],p.p),Inf)
    @test last(t,:phase_constraint)[2] == r
    @test st != :solved || r < settings.tol_feasible
    @test all(isfinite,z.x_all)
    @test all(diff(z.x_all[7,:]) .<= 0)
    if full
        barrier = sum(stage_cost_func(m,z.x_all[:,1:end-1],z.u_all,NaN,p.p))
        @test barrier <= start_cost + m.params.cmf*p.x0[7] + 1e-10
        @test isfinite(last(t,:cost)[2])
        @test r < initial
        @test maximum(stage_constraint_func(m,z.x_all,z.u_all,NaN,z.p)) < 1e-12
    elseif !isfinite(start_cost)
        @test st == :nonfinite_model
        @test z.u_all == p.u_all_guess
    end
    return Dict("status"=>string(st), "initial_residual_inf_scaled"=>initial,
        "iteration_budget"=>settings.max_minor_iter, "tol_feasible"=>settings.tol_feasible,
        "initial_trust_radius"=>archived ? settings.trust_region.Δ_ini : 0.1,
        "residual_inf_scaled"=>r, "initial_cost"=>start_cost,"cost"=>last(t,:cost)[2],
        "minimum_initial_radius_km"=>m.params.lsf*minimum(norm,eachcol(start.x_all[1:3,:])),
        "iterations"=>length(t[:update]), "intervals"=>p.n_stage)
end

function check_limits(output)
    ispath(output) && throw(ArgumentError("choose a new output file"))
    report = Dict{String,Any}()
    @testset "Identical zero thrust and nonconverged examples" begin
        report["coast"] = coast_example()
        for (C,name,full) in ((TwoBodySundman,"twobodysundman_traj_iniguess001",false),
                (DestinySpiral,"destiny_spiral_iniguess001",false),
                (DestinySpiral,"destiny_spiral_iniguess203",true))
            report[name] = stress_case(C,name;full)
            println(name,"   ",report[name])
            flush(stdout)
        end
        report["spiral203_archived_settings"] = stress_case(DestinySpiral,
            "destiny_spiral_iniguess203";full=true,archived=true)
        println("203, archived settings   ", report["spiral203_archived_settings"])
    end
    open(io->TOML.print(io,report;sorted=true),output,"w")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==1 || throw(ArgumentError("pass a new TOML file"))
    check_limits(only(ARGS))
end
