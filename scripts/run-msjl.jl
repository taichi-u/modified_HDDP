using HybridDifferentialDynamicProgramming
using TOML

function main(args)
    plots = length(args) == 5 && args[5] == "--plot"
    length(args) == 4 || plots || throw(ArgumentError(
        "usage: julia --project=. scripts/run-msjl.jl CONFIG GUESS HDDP NEW_DIRECTORY [--plot]"))
    cfg, ini, sup, directory = args[1:4]
    ispath(directory) && throw(ArgumentError("output directory already exists: $directory"))
    c = load_msjl_case(cfg, ini, sup)
    println("Propagation   ", c.problem.model.params.propagation, "   grid=fixed_seconds")
    status, trace, trajectory = solve(c.problem; c.options...)
    println("Stop=", trajectory.termination_reason, "   quality=", trajectory.quality,
            "   detail=", trajectory.failure_reason)
    if isempty(trajectory.x_all)
        println("No trajectory available, status=", status)
        return status
    end
    files = save_msjl_result(c, status, trace, trajectory, directory)
    d = TOML.parsefile(files.supplement)["diagnostics"]
    println("Forward phase ", c.i, "   status=", status, "   residual=", d["residual_inf_scaled"])
    println("Thrust law    ", d["hddp_control_formulation"], "   step=", d["step_method"])
    println("Mass used     ", d["mass_used_kg"], " kg   coast loss=", d["coast_mass_loss_kg"], " kg")
    println("MSJL guess    ", files.guess)
    println("HDDP result   ", files.supplement)
    haskey(d, "policy_file") && println("Policy        ", joinpath(directory,d["policy_file"]), " (", d["policy_method"], ")")
    csv = joinpath(directory, "thrust.csv")
    println("Thrust CSV    ", csv)
    if plots
        # Load CairoMakie only on demand. The CSV is useful on headless nodes.
        include(joinpath(@__DIR__, "plot-thrust.jl"))
        dest = Base.invokelatest() do
            plot_thrust_history(csv, joinpath(directory, "figures"))
        end
        println("Figures       ", dest)
    end
    return status
end

if abspath(PROGRAM_FILE) == @__FILE__
    is_converged(main(ARGS)) || exit(2)
end
