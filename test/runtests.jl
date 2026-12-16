using HybridDifferentialDynamicProgramming
using Test
using LinearAlgebra
using TOML
using ForwardDiff

include(joinpath(@__DIR__, "..", "comparison", "Comparison.jl"))
using .Comparison
include("regression/original.jl")
include("regression/regressions.jl")
include("integration/msjl.jl")
include("integration/msjl_recursive.jl")
include("integration/msjl_examples.jl")
include("physics/thrust.jl")
include("integration/msjl_thrust.jl")
include("physics/physics.jl")
include("integration/policy.jl")
include("comparison/static_parameters.jl")
include("comparison/reverse_time.jl")
include("comparison/multiphase.jl")
include("comparison/shooting_derivatives.jl")
include("comparison/msjl_phases.jl")
include("comparison/restart.jl")
include("comparison/smooth_controls.jl")
include("comparison/guards.jl")
include("integration/recursive.jl")
include("unit/paper_audit.jl")
include("unit/termination.jl")
include("unit/acceptance.jl")
include("unit/workspace.jl")
include("integration/unified.jl")
include("comparison/legacy_hddp.jl")
include("regression/paper_orbits.jl")
include("physics/propagation.jl")
