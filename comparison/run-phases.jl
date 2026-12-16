using HybridDifferentialDynamicProgramming, TOML, LinearAlgebra
include("Comparison.jl")
using .Comparison

function run_phases(args)
    # traj.nodes (7 × nodes) — physical boundary states [km, km/s, kg] / 物理単位の境界状態
    # traj.epoch_s — chronological epochs [s] / 時刻順の節点時刻 [秒]
    plots = length(args) == 5 && args[5] == "--plot"
    length(args) == 4 || plots || throw(ArgumentError(
        "usage: julia --project=. comparison/run-phases.jl CONFIG GUESS HDDP NEW_DIRECTORY [--plot]"))
    config, guess, supplement, directory = args[1:4]
    ispath(directory) && throw(ArgumentError("output directory already exists: $directory"))
    case_data = load_msjl_phases(config, guess, supplement)
    status, trace, traj = solve_shooting(case_data.problem; case_data.options...)
    files = save_msjl_phases(case_data, status, trace, traj, directory)
    println("Comparison    projected multiple shooting")
    println("Status        ", status)
    println("Residual      ", norm(traj.residual, Inf))
    println("Parameters    ", traj.parameters)
    println("Epochs [s]    ", traj.epoch_s)
    println("Mass [kg]     ", traj.nodes[7, :])
    println("MSJL guess    ", files.guess)
    println("HDDP result   ", files.supplement)
    println("Thrust CSV    ", files.thrust)
    if plots
        include(joinpath(@__DIR__, "..", "scripts", "plot-thrust.jl"))
        Base.invokelatest(plot_thrust_history, files.thrust, joinpath(directory, "figures"))
    end
    return status
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_phases(ARGS) == :solved || exit(2)
end
