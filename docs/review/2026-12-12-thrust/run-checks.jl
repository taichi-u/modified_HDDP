# Run from the project root, with a fresh output directory as the only argument.
# Each module also provides a standalone command for a smaller investigation.
module ThrustReview
using LinearAlgebra, Test
println("Loading the model and plotting dependencies")
flush(stdout)
module Cartesian
include("check-cartesian.jl")
end
module Transfers
include("check.jl")
end
module LongArcs
include("check-long.jl")
end
module Starts
include("check-starts.jl")
end
module Limits
include("check-limits.jl")
end
module Methods
include("check-methods.jl")
end
module Plots
include("figures.jl")
end
include("check-figures.jl")
include("check-outputs.jl")
include("check-time.jl")
include("check-spiral.jl")

function run_checks(directory)
    ispath(directory) && throw(ArgumentError("choose a new output directory"))
    BLAS.set_num_threads(1)
    @testset "Low-thrust numerical examples and files" verbose=true begin
        println("Checking previous model and the 2- and 40-stage examples")
        flush(stdout)
        Cartesian.compare_cartesian()
        Transfers.main(directory)
        Methods.check_methods(directory,joinpath(directory,"methods.toml"))
        LongArcs.check_long_cases(directory;extend=true)
        Starts.check_initialization(directory,joinpath(directory,"initial-checks.toml"))
        Limits.check_limits(joinpath(directory,"limits.toml"))
        SpiralComparison.compare_initial_controls(directory,joinpath(directory,"spiral-starts.toml"))
        TimeReplay.run_replay(directory,joinpath(directory,"time-replay.toml"))
        println("Rendering and checking thrust plots")
        flush(stdout)
        Plots.make_figures(directory)
        CSVReport.check_figures(directory)
        OutputReport.check_outputs(directory)
    end
    println("Checked numerical results, figures and tables in ", abspath(directory))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || throw(ArgumentError("pass a new output directory"))
    run_checks(only(ARGS))
end

end
