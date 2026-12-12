using HybridDifferentialDynamicProgramming, TOML, LinearAlgebra

function run_phases(args)
    plots=length(args)==5 && args[5]=="--plot"
    length(args)==4 || plots || throw(ArgumentError(
        "usage: julia --project=. scripts/run-phases.jl CONFIG GUESS HDDP NEW_DIRECTORY [--plot]"))
    cfg,guess,supplement,out=args[1:4]
    ispath(out) && throw(ArgumentError("output directory already exists: $out"))
    c=load_msjl_phases(cfg,guess,supplement)
    st,t,z=solve(c.problem;c.options...)
    files=save_msjl_phases(c,st,t,z,out)
    println("Status        ",st)
    println("Residual      ",norm(z.residual,Inf))
    println("Parameters    ",z.parameters)
    println("Epochs [s]    ",z.epoch_s)
    println("Mass [kg]     ",z.nodes[7,:])
    println("MSJL guess    ",files.guess)
    println("HDDP result   ",files.supplement)
    println("Thrust CSV    ",files.thrust)
    if plots
        include(joinpath(@__DIR__,"plot-thrust.jl"))
        Base.invokelatest(plot_thrust_history,files.thrust,joinpath(out,"figures"))
    end
    return st
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_phases(ARGS)==:solved || exit(2)
end
