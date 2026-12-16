using HybridDifferentialDynamicProgramming
using Test
using LinearAlgebra
using TOML
using ForwardDiff

isdefined(@__MODULE__, :AnalyticalExamples) || include(joinpath(@__DIR__, "../examples/analytical/cases.jl"))
using .AnalyticalExamples

module TestProblems
using HybridDifferentialDynamicProgramming
export chain, thrust_problem, thrust_parameters

# Three stages with one scalar state per phase / 各相が1状態・1区間の3相問題
function chain()
    return RecursiveHDDP([HDDPPhase(zeros(1, 1);
        w = i == 1 ? Float64[] : [0.], λ = [0.], initial = w -> i == 1 ? [0.] : w,
        dynamics = (x, u, w, k) -> x + u, stage_cost = (x, u, w, k) -> 2.0^(i - 1) * u[1]^2,
        equalities = (x, w, xn, wn) -> i == 3 ? x .- 1 : x - xn) for i in 1:3])
end

# Scaled two-body cases / 無次元化した二体問題の検査条件
const thrust_parameters = (; μ = 1., lsf = 1e5, tsf = 1e5, msf = 1000., isp = .02,
                           Δt = .05, Δν = .05, max_thrust = .1)
function thrust_problem(m, x0, u)
    z = Trajectory(repeat(x0, 1, size(u, 2) + 1), u, zeros(m.num_phase_constraints), Float64[])
    return HDDP(m, generate_trjdata(z))
end
end
using .TestProblems
