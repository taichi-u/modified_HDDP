using HybridDifferentialDynamicProgramming
using TOML

function main(args)
    length(args) == 4 || throw(ArgumentError(
        "usage: julia --project=. scripts/run-msjl.jl CONFIG GUESS HDDP NEW_DIRECTORY"))
    cfg, ini, sup, directory = args
    ispath(directory) && throw(ArgumentError("output directory already exists: $directory"))
    c = load_msjl_case(cfg, ini, sup)
    status, trace, trajectory = solve(c.problem; c.options...)
    files = save_msjl_result(c, status, trace, trajectory, directory)
    d = TOML.parsefile(files.supplement)["diagnostics"]
    println("Forward phase ", c.i, "   status=", status, "   residual=", d["residual_inf_scaled"])
    println("MSJL guess    ", files.guess)
    println("HDDP result   ", files.supplement)
    return status
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS) == :solved || exit(2)
end
