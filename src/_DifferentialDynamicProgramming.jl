module DifferentialDynamicProgramming
using LinearTimeVaryingModelsBase, Requires, ValueHistories, LinearAlgebra, Statistics, Printf

export iLQG, GaussianPolicy


eye(n) = Matrix{Float64}(I, n, n)

function __init__()
    @require Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80" begin
        @eval LinearAlgebra.adjoint(x::String) = x
    end
end

dir(paths...) = joinpath(@__DIR__, "..", paths...)
include("iLQG.jl")
include("forward_pass.jl")
include("backward_pass.jl")

end # module
