module HybridDifferentialDynamicProgramming
using ValueHistories
using Printf
using OSQP
using TensorOperations
using Dates
using TOML
using NamedTupleTools

export HDDP
export solve, cartesian_thrust, throttle_controls
export dynamics_func, dynamics_func_diff
export stage_cost_func, stage_cost_func_diff
export phase_cost_func, phase_cost_func_diff
export stage_constraint_func, stage_constraint_func_diff
export phase_constraint_func, phase_constraint_func_diff

abstract type HDDPModel end

include("dynamics/Dynamics.jl")
include("util/util_diff.jl")
include("util/util_type.jl")
include("util/util_io.jl")
include("forward_sweep.jl")
include("backward_sweep.jl")
include("trustregion_quadprog.jl")
include("model/model_lqr.jl")
include("model/model_double_integrator.jl")
include("model/model_twobody.jl")
include("model/model_twobody_sundman.jl")
include("model/model_destiny_spiral.jl")
include("model/low_thrust.jl")
include("util/thrust_history.jl")
include("throttle_sweep.jl")
include("util/policy.jl")

initial_controls(model, x0, controls, λ) = controls

function initial_controls(::Union{LQR,DoubleIntegrator}, x0, controls, λ)
    length(x0)==length(λ)==2 && size(controls,1)==1 && size(controls,2)>0 ||
        throw(DimensionMismatch("expected two states, one control per interval and two multipliers"))
    all(isfinite,x0) && all(isfinite,controls) && all(isfinite,λ) ||
        throw(ArgumentError("initial state, controls and multipliers must be finite"))
    return controls
end

"""
# Hybrid Differential Dynamic Programming

# Arguments
- `nₓ` : Dimension of the state vector
- `nᵤ` : Dimension of the control vector
- `nₚ` : Dimension of the static parameter vector
- `n_g` : Number of stage constraints
- `n_λ` : Number of phase constraints
- `n_stage` : Number of stages
- `m_phase` : Number of phases
- `x0` : Initial state
- `u_all_guess` : Initial guess of control inputs
- `λ` : Lagrange multiplier
- `p` : Static parameters
"""
struct HDDP
    # Fields
    model # Model of the problem
    nₓ::Integer # Dimension of the state vector
    nᵤ::Integer # Dimension of the control vector
    nₚ::Integer # Dimension of the static parameter vector
    n_g::Integer # Number of stage constraints
    n_λ::Integer # Number of phase constraints
    n_stage::Integer # Number of stages
    m_phase::Integer # Number of phases
    x0::Array{Float64,1} # Initial state
    u_all_guess::Array{Float64,2} # Initial guess of control inputs
    λ::Array{Float64,1} # Lagrange multiplier
    p::Array{Float64,1} # Static parameters

    # Constructor of the Struct
    function HDDP(model::T, iniguess) where {T<:HDDPModel}
        length(iniguess["phase"]) == 1 || throw(ArgumentError("HDDP requires exactly one phase"))
        # Getting Initial Guess Data
        x0_ = iniguess["phase"][1]["state_node"]
        u_all_guess_ = reduce(hcat, iniguess["phase"][1]["control_fwd"])'
        λ_ = iniguess["phase"][1]["lagrange_multiplier"]
        p_ = iniguess["phase"][1]["static_param"]
        u_all_guess_ = initial_controls(model, x0_, u_all_guess_, λ_)
        all(isfinite,p_) || throw(ArgumentError("static parameters must be finite"))

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0_)
        nᵤ_ = size(u_all_guess_, 1)
        nₚ_ = length(p_)
        n_λ_ = length(λ_)
        n_stage_ = size(u_all_guess_, 2)

        # Substitute the value to the fields
        new(
            model,
            nₓ_,
            nᵤ_,
            nₚ_,
            model.num_stage_constraints, # n_g
            model.num_phase_constraints, # n_λ
            n_stage_,
            length(iniguess["phase"]),            #= m_phase_ =#
            x0_,
            u_all_guess_,
            λ_,
            p_,)
    end
end

# Compute the increment before overwriting the reference used by the next sweep.
function accept_states!(reference, candidate, delta)
    delta .= candidate .- reference
    reference .= candidate
    return nothing
end

"""
Solve Hybrid Differential Dynamic Programming (HDDP) problem.

# Arguments
- `prob`: HDDP definition

# Keyword Arguments
- `throttle_step`: `"projected"` for a cone-constrained first-order sweep in
  four-control models, or `"hddp"` for the quadratic HDDP policy.
- `record_policy`: attach the last accepted or converged HDDP sweep or a
  post-solve linearized feedback for projected controls (default true).
- `policy_file`: optional new TOML path. Written if a policy is available.
- `max_minor_iter`: maximum minor iterations (default value is 300)
- `tol_optimal` : Tolerance of optimality (default value is 1.0e-10)
- `tol_feasible` : Tolerance of feasibility (default value is 1.0e-10)
- `is_silent`: Silent mode (default value is false)
- `trust_region.Δ_ini` : Initial value of trust region radius (default value is 1.0e-1)
- `trust_region.Δ_max` : Maximum value of trust region radius (default value is 1.0e+1)
- `trust_region.Δ_min` : Minimum value of trust region radius (default value is 1.0e-8)
- `trust_region.scaling_for_λ` : Scaling parameter of trust-region raduis for λ (default value is 1.0e+1)
- `trust_region.ϵ1` : Tolerance of trust region (p.34, Eq.(56) of HDDP paper) (default value is 1.0e-2)
- `trust_region.ϵ2` : Tolerance of trust region (p.34, Eq.(56) of HDDP paper) (default value is 1.0e-1)
- `trust_region.κ` : Trust region parameter (p.34, Eq.(56) of HDDP paper) (default value is 0.25)
- `trust_region.ϵ_svd` : Tolerance to compute inverse in trust region computation (p.26, Eq.(39) of HDDP paper) (default value is 1.0e-8)
- `trust_region.κ_easy` : Value for termination, κ_easy∈(0,1) (default value is 1.0e-3)
- `trust_region.λ₁⁺` : legacy keyword, ignored by the spectral solver
- `trust_region.nearly_zero` : Value to consider as zero (default value is 1.0e-15)
- `trust_region.λ_max` : Maximum Value of λ (return status = :max_lambda) (default value is 1.0e+25)
- `trust_region.max_iter` : maximum iterations (default value is 1000)
- `backward.is_silent_quadprog` : Verbose mode of quadprog (print output) (default value is true)
- `backward.near_zero_s` : Near zero value smaller (quadprog) (default value is 1.0e-20)
- `backward.near_zero_l` : Near zero value larger (quadprog) (default value is 1.0e-15)
- `backward.safe_guard_param` : Safe guarding parameter 1 (default value is 1.0e+3)
- `forward.safe_guard_param` : Safe guarding parameter 2 (default value is 1.0e+3)

# Return
- `hddp_status`: `:solved`, `:max_minor_iter`, `:trust_region_failed`, or
  `:nonfinite_model` if the projected sweep finds nonfinite data
- `trace`: `:phase_constraint` is the infinity norm, `:update` marks accepted steps,
  and `:state_step` records the Frobenius norm of each accepted state change.
- `Trajectory`: HDDP results including
    - `x_all`: State trajectory
    - `u_all`: Control on trajectory
    - `λ`: Lagrange multiplier
    - `p`: Static parameters
    - `policy`: Coefficients and their reference, including the step limit.

"""
function solve(prob::HDDP; record_policy::Bool=true, policy_file=nothing, kwargs...)
    check_policy_destination(record_policy, policy_file)
    status, trace, z = solve_hddp(prob, record_policy; kwargs...)
    if !isnothing(policy_file) && !isnothing(z.policy)
        save_policy_to_toml(z, policy_file)
    end
    return status, trace, z
end

function solve_hddp(prob, record_policy; kwargs...)

    # Merge keyword argments
    defaults = (;
        throttle_step="projected",
        max_minor_iter=300, # maximum minor iterations
        tol_optimal=1.0e-10, # Tolerance of optimality
        tol_feasible=1.0e-10, # Tolerance of feasibility
        is_silent=false, # Silent mode
        trust_region=(;
            Δ_ini=1.0e-1, # Initial value of trust region radius
            Δ_max=1.0e+1, # Maximum value of trust region radius
            Δ_min=1.0e-8, # Minimum value of trust region radius
            scaling_for_λ=1.0e+1, # Scaling parameter of trust-region raduis for λ
            ϵ1=1.0e-2, # Tolerance of trust region (p.34, Eq.(56) of HDDP paper)
            ϵ2=1.0e-1, # Tolerance of trust region (p.34, Eq.(56) of HDDP paper)
            κ=0.25, # Trust region parameter (p.34, Eq.(56) of HDDP paper)
            ϵ_svd=1.0e-8, # Tolerance to compute inverse in trust region computation (p.26, Eq.(39) of HDDP paper)
            # For Trust Regions Quadratic Programming
            κ_easy=1.0e-3, # Value for termination, κ_easy∈(0,1)
            nearly_zero=1.0e-15, # Value to consider as zero
            λ_max=1.0e+25, # Maximum Value of λ (return status = :max_lambda)
            max_iter=1000 # maximum iterations
        ),
        backward=(;
            is_silent_quadprog=true, # Verbose mode of quadprog (print output)
            near_zero_s=1.0e-20, # Near zero value smaller (quadprog)
            near_zero_l=1.0e-15, # Near zero value larger (quadprog)
            safe_guard_param=1.0e+3 # Safe guarding parameter 1
        ),
        forward=(;
            is_saturated=true, # Saturate control input in forward sweep
            safe_guard_param=1.0e+3 # Safe guarding parameter 2
        )
    )
    option = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

    option.max_minor_iter isa Integer && !(option.max_minor_iter isa Bool) && option.max_minor_iter >= 0 ||
        throw(ArgumentError("max_minor_iter must be a nonnegative integer"))
    trust=option.trust_region
    all(x->x isa Real && !(x isa Bool) && 0<x<Inf,
        (option.tol_optimal, option.tol_feasible, trust.Δ_ini, trust.Δ_min, trust.Δ_max,
         option.forward.safe_guard_param)) || throw(ArgumentError("invalid solver tolerance, radius or step cap"))
    # Some legacy examples explicitly start above Δ_max on their first sweep.
    trust.Δ_min <= min(trust.Δ_ini,trust.Δ_max) || throw(ArgumentError("invalid trust region bounds"))
    if !option.is_silent
        @printf("======================================================================================\n")
        @printf("               Hybrid Differential Dynamic Programming (HDDP) - v0.0.0                \n")
        @printf("======================================================================================\n")
    end

    # Initialization
    trace = MVHistory() # Trace of optimization steps
    if uses_throttle(prob.model)
        option.throttle_step in ("projected", :projected, "hddp", :hddp) ||
            throw(ArgumentError("throttle_step must be projected or hddp"))
    end
    new_trajectory() = Trajectory(zeros(prob.nₓ,prob.n_stage+1),copy(prob.u_all_guess),
                                  copy(prob.λ),copy(prob.p))
    new_costs() = CostConstraints(zeros(prob.n_stage),0.,zeros(prob.n_λ))
    traj, costs = new_trajectory(), new_costs()
    # The initial rollout has no feedback. It can write directly to the
    # nominal arrays, and replay-only runs never need trial buffers.
    forward_sweep_propagate(prob, traj, nothing, option.trust_region.Δ_ini, traj, costs, option)
    option.max_minor_iter == 0 && return :max_minor_iter, trace, traj
    traj_new, costs_new = new_trajectory(), new_costs()
    if uses_throttle(prob.model) && option.throttle_step in ("projected", :projected)
        return solve_throttle(prob, traj, traj_new, costs, costs_new, trace, option, record_policy)
    end

    Δx_all = zeros(prob.nₓ, prob.n_stage + 1) # Change in state trajectory
    Δλ = zeros(prob.n_λ) # Change in Lagrange multiplier
    policy = ControlPolicy(prob.nᵤ, prob.nₓ, prob.n_λ, prob.n_stage)
    diffs = Differentials(
        DiffFxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_stage), # df, Derivative of dynamics along trajectory
        DiffLxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_stage), # dl, Derivative of stage cost along trajectory
        Diffϕx(prob.nₓ), # dϕ, Derivative of phase cost
        DiffGxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_g, prob.n_stage), # dg, Derivative of terminal cost
        Diffψx(prob.n_λ, prob.nₓ), # dψ, Derivative of phase constraint
    )

    expected_reduction = zeros(2, prob.n_stage + 1)
    dv = DiffVxλ(prob.nₓ, prob.n_λ, prob.n_stage) # Derivative of cost-to-go function

    is_updated = true # Update flag
    hddp_status = :initial # HDDP initial status
    Δ_trust_region = option.trust_region.Δ_ini # Trust region radius

    attempts = 0
    accepted = 0
    elapsed_time = @elapsed for iter = 1:option.max_minor_iter

        ΔJ_actual = NaN # No actual reduction until a trial has been propagated.

        if !option.is_silent
            if ((iter - 1) % 10) == 0
                @printf("+--------+---------+-----------+-----------+-----------+-----------+-----------+-----+\n")
                @printf("|  iter  | update  |  cost J   |  exp. ΔJ  |  act. ΔJ  | ψ_constr  | log10(Δ)  | aux |\n")
                @printf("+--------+---------+-----------+-----------+-----------+-----------+-----------+-----+\n")
            end
        end

        # Step 1: Forward sweep = Differentiate dynamics and cost along new trajectory
        if is_updated
            diffs = forward_sweep_diff(prob, traj, diffs, option) #=t_all=#
            is_updated = false
        end

        # Step 2: Backward sweep = Compute optimal control law and cost-to-go function
        hddp_status, expected_reduction, dv, policy, Δλ = backward_sweep(prob, nothing, traj, Δx_all, diffs, Δ_trust_region, expected_reduction, dv, policy, Δλ, option)

        step_limit = option.forward.safe_guard_param * Δ_trust_region
        # Step 3: Convergence test
        ΔJ_expected = sum(expected_reduction[1, :] + expected_reduction[2, :])
        residual = norm(costs.ψ_constr, Inf)
        if hddp_status == :backward_success && abs(ΔJ_expected) < option.tol_optimal &&
                isfinite(residual) && residual < option.tol_feasible &&
                controls_feasible(prob.model, traj.u_all, option.tol_feasible)
            hddp_status = :solved
            record_policy && record_sweep!(traj, policy, Δλ, iter, :converged, step_limit, option)

            # Update Trace
            push!(trace, :update, iter, false) # Convergence check only
            push!(trace, :cost, iter, sum(costs.l_cost_all) + costs.ϕ_cost)
            push!(trace, :phase_constraint, iter, residual)
            push!(trace, :dj_exp, iter, ΔJ_expected)
            push!(trace, :dj_act, iter, NaN)
            push!(trace, :trust_region_Δ, iter, Δ_trust_region)

            break
        end
        attempts += 1

        # Step 4: Forward-sweep and trust-region update
        if hddp_status == :backward_success

            @tensor traj_new.u_all[i, k] = traj.u_all[i, k] + policy.α_all[i, k] + policy.γ_all[i, j, k] * Δλ[j]
            try
                traj_new, costs_new = forward_sweep_propagate(prob, traj, policy, Δ_trust_region, traj_new, costs_new, option)
                ΔJ_actual = sum(costs_new.l_cost_all) + costs_new.ϕ_cost + (traj.λ + Δλ)' * costs_new.ψ_constr - sum(costs.l_cost_all) - costs.ϕ_cost - traj.λ' * costs.ψ_constr
                ρ_rate = ΔJ_actual / ΔJ_expected

                # Trust Region Update
                if isfinite(ρ_rate) && ρ_rate >= 1.0 - option.trust_region.ϵ1
                    Δ_trust_region = minimum([(1.0 + option.trust_region.κ) * Δ_trust_region, option.trust_region.Δ_max])
                end
                if isfinite(ρ_rate) && ρ_rate >= 1.0 - option.trust_region.ϵ2
                    hddp_status = :forward_success
                else
                    hddp_status = :forward_failure
                end

            catch err
                # A partial integration cannot be compared to the reference.
                err isa Dynamics.PropagationError || rethrow()
                hddp_status = :forward_failure
                ΔJ_actual = NaN
            end
        end

        # Check the trust region radius
        if hddp_status != :forward_success && Δ_trust_region <= option.trust_region.Δ_min
            hddp_status = :trust_region_failed
            @warn "Trust region radius is too small (Δ_trust_region = " * string(Δ_trust_region) * ")"
            break
        end

        # Step 5: Accept (or reject) and update reference trajectory, draw graphics
        if hddp_status == :forward_success
            # Capture the operating point before acceptance overwrites it.
            record_policy && record_sweep!(traj, policy, Δλ, iter, :accepted, step_limit, option)

            accept_states!(traj.x_all, traj_new.x_all, Δx_all)
            accepted += 1
            push!(trace, :state_step, iter, norm(Δx_all))
            traj.u_all .= traj_new.u_all
            costs.l_cost_all .= costs_new.l_cost_all
            costs.ϕ_cost = costs_new.ϕ_cost
            costs.ψ_constr .= costs_new.ψ_constr
            traj.λ .+= Δλ
            is_updated = true

        else
            Δ_trust_region = max((1.0 - option.trust_region.κ) * Δ_trust_region, option.trust_region.Δ_min)
        end

        updated = hddp_status == :forward_success
        cost = sum(costs.l_cost_all) + costs.ϕ_cost
        residual = norm(costs.ψ_constr, Inf)
        if !option.is_silent
            @printf("| %6d | %s | %+.2e | %+.2e | %+.2e | %+.2e | %+.2e | %s |\n",
                    iter, updated ? "UPDATED" : "Oops...", cost, ΔJ_expected, ΔJ_actual,
                    residual, log10(Δ_trust_region), string(hddp_status)[1:3])
        end
        push!(trace, :update, iter, updated)
        push!(trace, :cost, iter, cost)
        push!(trace, :phase_constraint, iter, residual)
        push!(trace, :dj_exp, iter, ΔJ_expected)
        push!(trace, :dj_act, iter, ΔJ_actual)
        push!(trace, :trust_region_Δ, iter, Δ_trust_region)
    end

    if hddp_status != :solved && hddp_status != :trust_region_failed
        hddp_status = :max_minor_iter
    end

    # Print Final Results
    if !option.is_silent
        (minutes, seconds) = fldmod(elapsed_time, 60)
        (hours, minutes) = fldmod(minutes, 60)

        @printf("======================================================================================\n")
        @printf("* HDDP Results\n")
        @printf("- Status: %s\n", string(hddp_status))
        @printf("- Iterations: %6d\n", attempts)
        @printf("- Accepted updates: %6d\n", accepted)
        @printf("- Objective value: %12.7e\n", sum(costs.l_cost_all) + costs.ϕ_cost)
        @printf("- Phase constraint norm: %12.7e\n", norm(costs.ψ_constr, Inf))
        if haskey(trace, :dj_exp)
            @printf("- Expected cost reduction: %12.7e\n", last(trace, :dj_exp)[2])
        end
        @printf("- Elapsed time (HH:MM:ss): %02d:%02d:%06.3f\n", hours, minutes, seconds)
        @printf("======================================================================================\n")
    end

    return hddp_status, trace, traj
end

include("util/msjl.jl")
include("shooting/problem.jl")
include("shooting/rollout.jl")
include("shooting/optimizer.jl")
include("shooting/msjl_phases.jl")

end # module DifferentialDynamicProgramming
