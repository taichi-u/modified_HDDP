"""
Historical reference calculations. Load explicitly outside the HDDP package.
比較用の旧手法。HDDP 本体からは読み込まない。
"""
module Comparison

using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Printf, ValueHistories
using HybridDifferentialDynamicProgramming: Dynamics, LowThrustModel, LinearModel, uses_throttle,
    independent_step, terminal_cost_diff, Diffϕx, Diffψx, add_barrier_gradient!, controls_feasible,
    forward_sweep_propagate, check_control_size, low_thrust_step, msjl_flat, msjl_forces,
    msjl_grid, msjl_model, msjl_positive, msjl_thrust, msjl_toml, msjl_vector, dict2namedtuple,
    validate_policy, msjl_diagnostics, write_msjl_result, write_msjl_outputs, write_thrust_history
import HybridDifferentialDynamicProgramming: thrust_history, save_thrust_history

export solve_projected, solve_shooting, reference_control, solve_reference, save_reference

include("feedback.jl")
include("projected/throttle_sweep.jl")
include("multiple_shooting/problem.jl")
include("multiple_shooting/rollout.jl")
include("multiple_shooting/optimizer.jl")
include("multiple_shooting/msjl_phases.jl")

function solve_projected(prob::HDDP; max_minor_iter = 300, tol_optimal = 1e-10,
                         tol_feasible = 1e-10, is_silent = false, record_policy = true,
                         trust_region = (;), forward = (;), throttle_step = :projected)
    uses_throttle(prob.model) && throttle_step in (:projected, "projected") ||
        throw(ArgumentError("comparison requires a projected four-control case"))
    trust = merge((; Δ_ini = 0.1, Δ_min = 1e-8, Δ_max = 10.), trust_region)
    options = (; max_minor_iter, tol_optimal, tol_feasible, is_silent, trust_region = trust,
               forward = merge((; is_saturated = true, safe_guard_param = 1e3), forward))
    traj = Trajectory(zeros(prob.nₓ, prob.n_stage + 1), copy(prob.u_all_guess), copy(prob.λ), copy(prob.p))
    costs = CostConstraints(zeros(prob.n_stage), 0., zeros(prob.n_λ))
    forward_sweep_propagate(prob, traj, nothing, trust.Δ_ini, traj, costs, options)
    trace = MVHistory()
    max_minor_iter == 0 && return :max_minor_iter, trace, traj
    return solve_throttle(prob, traj, deepcopy(traj), costs, deepcopy(costs), trace, options, record_policy)
end

function reference_diagnostics(c, status, trace, traj, history)
    out = msjl_diagnostics(c, status, trace, traj, history)
    if uses_throttle(c.problem.model)
        out["diagnostics"]["step_method"] = isempty(keys(trace)) ? "none" : "projected"
        if haskey(trace, :stationarity_gap)
            out["diagnostics"]["last_checked_gap"] = last(trace, :stationarity_gap)[2]
        end
    end
    return out
end

function save_reference(c, status, trace, traj::Trajectory, directory)
    uses_throttle(c.problem.model) && !isempty(keys(trace)) &&
        !haskey(trace, :stationarity_gap) && status != :nonfinite_model &&
        throw(ArgumentError("expected a comparison trace"))
    return write_msjl_result(reference_diagnostics, c, status, trace, traj, directory)
end

# Reproduce the historical mixed benchmark only / 過去の比較実験の再実行専用
solve_reference(p::HDDP; kwargs...) =
    uses_throttle(p.model) ? solve_projected(p; kwargs...) : solve(p; kwargs...)
solve_reference(p::MultiPhaseProblem; kwargs...) = solve_shooting(p; kwargs...)

end
