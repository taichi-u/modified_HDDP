using HybridDifferentialDynamicProgramming
using TOML
isdefined(@__MODULE__, :MSJLExamples) || include("msjl-examples.jl")
using .MSJLExamples

# Keep all three files for reproducible restarts / 入力3ファイルをまとめて再現・再開に使う。
function prepare_example(id, directory)
    content = read.(example_paths(id), String)
    paths = joinpath.(directory, ("config001.toml", "iniguess001.toml", "hddp001.toml"))
    mkdir(directory)
    write.(paths, content)
    return paths
end

function main(args)
    if args == ["--list"]
        for e in example_catalog
            println(rpad(e.id, 30), e.title)
        end
        return :listed
    end
    plots = !isempty(args) && last(args) == "--plot"
    positional = plots ? args[1:end-1] : args
    if !isempty(positional) && first(positional) == "--example"
        length(positional) == 3 || throw(ArgumentError("expected --example ID NEW_DIRECTORY [--plot]"))
        cfg, ini, sup = prepare_example(positional[2], positional[3])
        directory = joinpath(positional[3], "result")
    else
        length(positional) == 4 || throw(ArgumentError(
            "usage: scripts/run-msjl.jl CONFIG GUESS HDDP NEW_DIRECTORY [--plot] or --list"))
        cfg, ini, sup, directory = positional
    end
    ispath(directory) && throw(ArgumentError("output directory already exists: $directory"))
    c = load_msjl_case(cfg, ini, sup)
    recursive = c.problem isa RecursiveHDDP
    if recursive
        for a in c.arcs
            println("Phase ", a.i, "   ", a.direction, "   ", a.model.params.propagation, "   w=", a.names)
        end
    else
        model = c.problem.model
        grid = model isa TwoBodyProblem ? "fixed_seconds" : "fixed_angle"
        println("Propagation   ", HybridDifferentialDynamicProgramming.propagation_mode(model), "   grid=", grid)
    end
    status, trace, trajectory = solve(c.problem; c.options...)
    println("Stop=", trajectory.termination_reason, "   quality=", trajectory.quality,
            "   detail=", trajectory.failure_reason)
    if isempty(recursive ? trajectory.phases : trajectory.x_all)
        println("No trajectory available, status=", status)
        return status
    end
    files = save_msjl_result(c, status, trace, trajectory, directory)
    d = TOML.parsefile(files.supplement)["diagnostics"]
    println("Status        ", status, "   residual=", d["residual_inf_scaled"])
    println("Mass used     ", d["mass_used_kg"], " kg   balance error=", d["mass_balance_error_kg"], " kg")
    if !recursive
        println("Forward phase ", c.i, "   ", d["hddp_control_formulation"], "   step=", d["step_method"])
        println("Coast loss    ", d["coast_mass_loss_kg"], " kg")
    end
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
    status = main(ARGS)
    status == :listed || is_converged(status) || exit(2)
end
