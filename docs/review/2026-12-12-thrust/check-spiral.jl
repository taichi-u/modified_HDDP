# Hold the archived solver settings fixed and change only the initial controls.
# The all-zero reference is generated in check-limits.jl.
module SpiralComparison
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
include("check-starts.jl")

function compare_initial_controls(root, output)
    ispath(output) && throw(ArgumentError("choose a new report path"))
    opts = load_config_from_toml(joinpath(input_dir,"destiny_spiral_config001.toml"))
    zero = TOML.parsefile(joinpath(root,"limits.toml"))["spiral203_archived_settings"]
    result = Dict{String,Any}("zero"=>zero)
    @testset "Same spiral configuration, two initial controls" begin
        p,extra = prepare_spiral()
        @test p.n_stage == zero["intervals"]
        @test opts.max_minor_iter == zero["iteration_budget"]
        @test opts.tol_feasible == zero["tol_feasible"]
        @test opts.trust_region.Δ_ini == zero["initial_trust_radius"]
        st,t,z = solve(p;opts...,is_silent=true)
        m = p.model
        r = norm(phase_constraint_func(m,z.x_all[:,end],z.p),Inf)
        h = thrust_history(m,z)
        off = iszero.(z.u_all[1,:])
        @test all(isfinite,z.x_all)
        @test maximum(stage_constraint_func(m,z.x_all,z.u_all,NaN,z.p)) < 1e-12
        @test all(iszero,h.mass_used_kg[off])
        @test maximum(abs,h.mass_used_kg-h.predicted_mass_used_kg) < 1e-9
        @test st == :solved
        @test r == last(t,:phase_constraint)[2] < opts.tol_feasible
        @test last(t,:stationarity_gap)[2] < 1e-10
        reference = TOML.parsefile(joinpath(root,"long-checks.toml"))["destiny_spiral_optimal203"]["optimized"]
        @test sum(h.mass_used_kg) ≈ reference["mass_used_kg"] atol=1e-6
        result["prograde"] = merge(Dict{String,Any}("status"=>string(st),
            "residual_inf_scaled"=>r,"iterations"=>length(t[:update]),
            "accepted"=>count(values(t,:update)), "cost"=>last(t,:cost)[2],
            "stationarity_gap"=>last(t,:stationarity_gap)[2],
            "intervals"=>p.n_stage,"initial_trust_radius"=>opts.trust_region.Δ_ini,
            "tol_feasible"=>opts.tol_feasible,"iteration_budget"=>opts.max_minor_iter,
            "coast_intervals"=>count(off),"coast_loss_kg"=>sum(h.mass_used_kg[off]),
            "mass_used_kg"=>sum(h.mass_used_kg)),extra)
    end
    open(io->TOML.print(io,result;sorted=true),output,"w")
    println(result)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==2 || throw(ArgumentError("pass the results directory and a new report path"))
    compare_initial_controls(ARGS...)
end
end
