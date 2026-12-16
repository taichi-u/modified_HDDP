"""
    solve(prob::ModelHDDP; recursive=(;), trust_region=(;), record_policy=true, ...)

Convert a model and guess to one HDDPPhase and run the common phase solver.
Returns (status, MVHistory, Trajectory). Explicit HDDP([phase, ...]) inputs
return the original per-phase trace and result. Use is_converged(status) and
inspect termination_reason, quality and optimality on the returned solution.

The single-phase input accepts the phase solver's keywords, including workspace,
optimality, quality, acceptance_rule and on_iteration. The callback receives
(iteration, cost, residual_inf, accepted) at the point after each decision.
The optional recursive table sets u_scale, lambda_scale and solver options.
Pass policy_file to write the single-phase policy at its own reference point.
"""
function solve(prob::ModelHDDP; record_policy::Bool = true, policy_file = nothing,
               throttle_step = :hddp, trust_region = (;), recursive = (;), is_silent = false,
               forward = (;), backward = (;), max_minor_iter = 300, tol_feasible = 1e-10,
               title = nothing, datetime = nothing, comment = nothing, kwargs...)
    throttle_step in (:hddp, "hddp") || throw(ArgumentError("only throttle_step = hddp is supported"))
    any(k -> k in (:dynamics, :propagation), keys(kwargs)) &&
        throw(ArgumentError("set propagation on the model before solving"))
    any(k -> k in (:method, :algorithm, :solver), keys(kwargs)) &&
        throw(ArgumentError("solve(HDDP) only runs HDDP"))
    max_minor_iter isa Integer || throw(ArgumentError("invalid max_minor_iter"))
    check_policy_destination(record_policy, policy_file)
    phase, options = single_options(prob, recursive, trust_region, forward, backward, (; kwargs...))
    status, rows, result = solve(HDDP(phase); record_policy, max_minor_iter, tol_feasible, options...)
    traj = single_trajectory(prob, result)
    if !isnothing(policy_file) && !isnothing(traj.policy)
        save_policy_to_toml(traj, policy_file)
    end
    is_silent || @printf("HDDP %s, Iterations: %d, ‖ψ‖∞ %.3e\n", status, length(rows), result.residual_inf)
    return status, single_history(rows, result), traj
end
