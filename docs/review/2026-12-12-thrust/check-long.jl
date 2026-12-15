# Check both saved control histories and solve again with the four-variable law.
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const long_cases = (("twobodysundman_traj_optimal103", TwoBodySundman, .07),
                    ("destiny_spiral_optimal203", DestinySpiral, .04))
const data_dir = normpath(joinpath(@__DIR__,"..","..","..","data"))

function assess_long(p, status, trace, z; optimized)
    m = p.model
    history = thrust_history(m,z)
    off = iszero.(history.magnitude_N)
    error = history.mass_used_kg-history.predicted_mass_used_kg
    peak = maximum(history.magnitude_N)
    r = norm(phase_constraint_func(m,z.x_all[:,end],p.p),Inf)
    obj = sum(stage_cost_func(m,z.x_all[:,1:end-1],z.u_all,NaN,z.p)) +
        phase_cost_func(m,z.x_all[:,end],z.p)
    @test all(isfinite,z.x_all)
    @test all(>=(0),history.mass_used_kg)
    @test all(>(0),diff(history.elapsed_s))
    @test maximum(abs,error) < 1e-9
    @test abs(sum(error)) < 1e-8
    @test peak <= m.params.max_thrust * 1000*m.params.msf*m.params.lsf/m.params.tsf^2 + 1e-12
    @test maximum(stage_constraint_func(m,z.x_all,z.u_all,NaN,z.p)) < 1e-12
    d = Dict{String,Any}("intervals"=>p.n_stage, "mass_used_kg"=>sum(history.mass_used_kg),
        "mass_balance_error_kg"=>sum(error), "peak_N"=>peak,
        "days"=>last(history.elapsed_s)/86400, "coast_intervals"=>count(off),
        "residual_inf_scaled"=>r,"objective"=>obj, "status"=>optimized ? string(status) : "replay")
    if optimized
        @test status == :solved
        @test r == last(trace,:phase_constraint)[2] < 1e-5
        @test obj ≈ last(trace,:cost)[2] atol=1e-10
        @test last(trace,:stationarity_gap)[2] < 1e-10
        @test maximum(abs,history.flow_equivalent_N-history.magnitude_N) < 1e-11
        @test all(iszero,history.mass_used_kg[off])
        @test count(off)>0
        d["iterations"] = length(trace[:update])
        d["stationarity_gap"] = last(trace,:stationarity_gap)[2]
        d["coast_loss_kg"] = sum(history.mass_used_kg[off])
    end
    return d
end

function check_long(directory, name, C, T)
    ini = load_trjdata_from_toml(joinpath(data_dir,name*".toml"))
    dir = joinpath(directory,name)
    mkdir(dir)
    d = Dict{String,Any}()
    for form in ("cartesian","magnitude_relaxed_direction")
        model = C(;control_formulation=form,max_thrust=T)
        p = HDDP(model,ini)
        st,t,z = solve_reference(p;max_minor_iter=0,is_silent=true)
        d[form] = assess_long(p,st,t,z;optimized=false)
        if form != "cartesian"
            st,t,z = solve_reference(p;max_minor_iter=1000,tol_feasible=1e-5,is_silent=true)
            d["optimized"] = assess_long(p,st,t,z;optimized=true)
            @test d["optimized"]["residual_inf_scaled"] < d[form]["residual_inf_scaled"]
            @test d["optimized"]["mass_used_kg"] < d[form]["mass_used_kg"]
            save_thrust_history(model,z,joinpath(dir,"thrust.csv"))
            path = joinpath(dir,"restart.toml")
            save_trjdata_to_toml(z,path;title=name,comment=form)
            restart = HDDP(model,load_trjdata_from_toml(path))
            @test restart.u_all_guess == z.u_all
            @test restart.λ == z.λ
            _,_,again = solve_reference(restart;max_minor_iter=0,is_silent=true)
            @test maximum(abs,again.x_all-z.x_all)<1e-8
            d["optimized"]["restart_state_error_scaled"] = maximum(abs,again.x_all-z.x_all)
        end
    end
    return d
end

function check_long_cases(directory; extend=false)
    if extend
        isfile(joinpath(directory,"checks.toml")) || throw(ArgumentError("expected the short cases first"))
        ispath(joinpath(directory,"long-checks.toml")) && throw(ArgumentError("long report already exists"))
    else
        mkdir(directory)
    end
    results = Dict{String,Any}()
    @testset "Sundman and spiral, original commands and re-optimization" begin
        for (name,C,T) in long_cases
            println("Checking ",name)
            flush(stdout)
            results[name] = check_long(directory,name,C,T)
            println(results[name]["optimized"])
            flush(stdout)
        end
    end
    open(io->TOML.print(io,results;sorted=true),joinpath(directory,"long-checks.toml"),"w")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || throw(ArgumentError("specify a new output directory"))
    check_long_cases(only(ARGS))
end
