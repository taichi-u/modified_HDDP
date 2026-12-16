using Dates
using Random
using Test

println("[", Dates.now(), "] Julia ", VERSION, "; loading HDDP without package caches")
flush(stdout)
using HybridDifferentialDynamicProgramming
println("[", Dates.now(), "] HDDP loaded; running test/runtests.jl")
flush(stdout)

# A fixed seed makes the original random differentiation checks reproducible.
Random.seed!(20261005)
# An outer testset lets Julia report all top-level groups even if one fails.
@testset "HDDP tests (Windows, no package caches)" begin
    include(joinpath(@__DIR__, "..", "test", "runtests.jl"))
end
println("[", Dates.now(), "] All tests passed")
