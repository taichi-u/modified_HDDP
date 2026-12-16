# The thrust law stays fixed. Only the search step and initial controls change.
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML

include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))

function quadratic_test(p, tolerance, iterations; restart)
    # Reproduce the pre-recursion HDDP sweep used in this historical table.
    st,t,z = Comparison.solve_legacy(p; max_minor_iter=iterations,
                   tol_feasible=tolerance,is_silent=true)
    m = p.model
    r = norm(phase_constraint_func(m,z.x_all[:,end],z.p),Inf)
    h = thrust_history(m,z)
    @test all(isfinite,z.x_all)
    @test maximum(stage_constraint_func(m,z.x_all,z.u_all,NaN,z.p)) < 1e-12
    @test all(iszero,h.mass_used_kg[iszero.(z.u_all[1,:])])
    @test maximum(abs,h.mass_used_kg-h.predicted_mass_used_kg) < 1e-9
    @test !is_converged(st) || r < tolerance
    @test last(t,:phase_constraint)[2] == r
    if restart
        @test is_converged(st)
        @test !any(values(t,:update))
        @test z.u_all ≈ p.u_all_guess atol=1e-14
    end
    return Dict("status"=>string(st), "accepted"=>count(values(t,:update)),
        "iterations"=>length(t[:update]), "residual_inf_scaled"=>r,
        "mass_used_kg"=>sum(h.mass_used_kg), "tol_feasible"=>tolerance)
end

function check_methods(root, output)
    ispath(output) && throw(ArgumentError("choose a new report path"))
    data = joinpath(@__DIR__,"..","..","..","examples", "missions", "two_arc_rendezvous")
    config = joinpath(data,"config-native001.toml")
    report = Dict{String,Any}()
    @testset "Quadratic HDDP on four-control problems" begin
        for restart in (true,false)
            base = restart ? joinpath(root,"msjl-native") : data
            sup = restart ? "hddp-result.toml" : "hddp-native001.toml"
            c = load_msjl_case(config,joinpath(base,"iniguess001.toml"),joinpath(base,sup))
            check = quadratic_test(c.problem,c.options.tol_feasible,250;restart)
            report[restart ? "msjl-restart" : "msjl-initial"] = check
        end
        saved = load_trjdata_from_toml(joinpath(root,"transfer-native","restart.toml"))
        m = TwoBodyProblem(control_formulation=:magnitude_relaxed_direction)
        report["transfer-restart"] = quadratic_test(HDDP(m,saved),1e-7,30;restart=true)
    end
    open(io->TOML.print(io,report;sorted=true),output,"w")
    println(report)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || throw(ArgumentError("pass the results directory and a new TOML path"))
    check_methods(ARGS...)
end
