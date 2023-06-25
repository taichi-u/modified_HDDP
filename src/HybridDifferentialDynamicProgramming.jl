module HybridDifferentialDynamicProgramming
using ValueHistories
using Printf
using OSQP
using TensorOperations
using Dates
using TOML

export HDDP
export solve
export output_toml

include("aux_diff.jl")
include("model_double_integrator.jl")
using .DoubleIntegrator
# include("model_lqr.jl")
# using .LQR

include("forward_sweep.jl")
include("backward_sweep.jl")
include("trustregion_quadprog.jl")


"""
Initialization function of the HybridDifferentialDynamicProgramming module, 
    which is called immediately after the module is loaded (e.g., by import, 
    using, or require) at runtime for the first time (i.e., __init__ is only 
    called once, and only after all statements in the module have been executed).
"""
function __init__()
    # Initialization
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
- `expected_cost` : Expected Cost
- `dv` : Derivative of cost-to-go function

# Keyword Arguments
- `Δ_trust_region_ini` : Initial value of trust region radius (default value is 1.0e-1)
- `Δ_trust_region_max` : Maximum value of trust region radius (default value is 1.0e+1)
- `Δ_trust_region_min` : Minimum value of trust region radius (default value is 1.0e-8)
- `trust_region_scaling_for_λ` : Scaling parameter of trust-region raduis for λ (default value is 1.0e+1)
- `trust_region_ϵ1` : Tolerance of trust region (p.34, Eq.(56) of HDDP paper) (default value is 1.0e-2)
- `trust_region_ϵ2` : Tolerance of trust region (p.34, Eq.(56) of HDDP paper) (default value is 1.0e-1)
- `trust_region_κ` : Trust region parameter (p.34, Eq.(56) of HDDP paper) (default value is 0.25)
- `ϵ_svd_trust_region` : Tolerance to compute inverse in trust region computation (p.26, Eq.(39) of HDDP paper) (default value is 1.0e-8)
- `near_zero_s` : Near zero value smaller (quadprog) (default value is 1.0e-20)
- `near_zero_l` : Near zero value larger (quadprog) (default value is 1.0e-15)
- `safe_guard_param_1` : Safe guarding parameter 1 (default value is 1.0e+3)
- `safe_guard_param_2` : Safe guarding parameter 2 (default value is 1.0e+3)
- `tol_optimal` : Tolerance of optimality (default value is 1.0e-10)
- `tol_feasible` : Tolerance of feasibility (default value is 1.0e-10)
- `quadprog_verbose` : Verbose mode of quadprog (print output) (default value is false)
"""
struct HDDP{K}
    # Fields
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
    kwargs::K # Keyword arguments

    # Constructor of the Struct
    function HDDP(iniguess; kwargs...)

        # Merge keyword argments
        defaults = (;
            Δ_trust_region_ini=1.0e-1, # Initial value of trust region radius
            Δ_trust_region_max=1.0e+1, # Maximum value of trust region radius
            Δ_trust_region_min=1.0e-8, # Minimum value of trust region radius
            trust_region_scaling_for_λ=1.0e+1, # Scaling parameter of trust-region raduis for λ
            trust_region_ϵ1=1.0e-2, # Tolerance of trust region (p.34, Eq.(56) of HDDP paper)
            trust_region_ϵ2=1.0e-1, # Tolerance of trust region (p.34, Eq.(56) of HDDP paper)
            trust_region_κ=0.25, # Trust region parameter (p.34, Eq.(56) of HDDP paper)
            ϵ_svd_trust_region=1.0e-8, # Tolerance to compute inverse in trust region computation (p.26, Eq.(39) of HDDP paper)
            near_zero_s=1.0e-20, # Near zero value smaller (quadprog)
            near_zero_l=1.0e-15, # Near zero value larger (quadprog)
            safe_guard_param_1=1.0e+3, # Safe guarding parameter 1
            safe_guard_param_2=1.0e+3, # Safe guarding parameter 2
            tol_optimal=1.0e-10, # Tolerance of optimality
            tol_feasible=1.0e-10, # Tolerance of feasibility
            quadprog_verbose=false # Verbose mode of quadprog (print output)
        )
        kwargs_ = merge(defaults, kwargs)

        # Getting Initial Guess Data
        x0_ = iniguess["phase"][1]["state_node"]
        u_all_guess_ = iniguess["phase"][1]["control_fwd"]'
        λ_ = iniguess["phase"][1]["lagrange_multiplier"]
        p_ = iniguess["phase"][1]["static_param"]

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0_)
        nᵤ_ = size(u_all_guess_, 1)
        nₚ_ = length(p_)
        n_λ_ = length(λ_)
        n_stage_ = size(u_all_guess_, 2)

        # Substitute the value to the fields
        new{typeof(kwargs_)}(
            nₓ_,
            nᵤ_,
            nₚ_,
            1,            #= n_g =#
            n_λ_,
            n_stage_,
            1,            #= m_phase_ =#
            x0_,
            u_all_guess_,
            λ_,
            p_,
            kwargs_)
    end
end

"""
Solve Hybrid Differential Dynamic Programming (HDDP) problem.

# Arguments
- `prob`: HDDP definition

# Keyword Arguments
- `max_major_iter`: maximum major iterations (default value is 300)
- `max_minor_iter`: maximum minor iterations (default value is 300)
- `reltol`: Relative Tolerance (default value is 1.0e-10)
- `abstol`: Absolute Tolerance (default value is 1.0e-10)
- `is_silent`: Silent mode (default value is false)
"""
function solve(prob::HDDP; kwargs...)

    # Merge keyword argments
    defaults = (;
        max_major_iter=300, # maximum major iterations
        max_minor_iter=300, # maximum minor iterations
        reltol=1.0e-10, # Relative Tolerance
        abstol=1.0e-10, # Absolute Tolerance
        is_silent=false # Silent mode
    )
    kwargs_ = merge(defaults, kwargs)

    if !kwargs_.is_silent
        @printf("======================================================================================\n")
        @printf("               Hybrid Differential Dynamic Programming (HDDP) - v0.0.0                \n")
        @printf("======================================================================================\n")
    end

    # Initialization
    trace = MVHistory() # Trace of optimization steps
    x_all = zeros(prob.nₓ, prob.n_stage + 1) # State trajectory
    x_all[:, 1] = prob.x0 # Initial state
    x_all_new = zeros(prob.nₓ, prob.n_stage + 1) # New state trajectory
    Δx_all = zeros(prob.nₓ, prob.n_stage + 1) # Change in state trajectory
    u_all = prob.u_all_guess # Control along trajectory
    u_all_new = copy(u_all) # New control along trajectory
    λ = prob.λ # Lagrange multiplier
    Δλ = zeros(prob.n_λ) # Change in Lagrange multiplier

    expected_reduction = zeros(2, prob.n_stage)
    α_all = zeros(prob.nᵤ, prob.n_stage) # Open loop control policy
    β_all = zeros(prob.nᵤ, prob.nₓ, prob.n_stage) # Linear closed loop control policy
    γ_all = zeros(prob.nᵤ, prob.n_λ, prob.n_stage) # Closed loop term to phase constraints
    l_cost_all = zeros(prob.n_stage) # Cost along trajectory
    l_cost_all_new = zeros(prob.n_stage) # New cost along trajectory

    dl = DiffLxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_stage) # Derivative of stage cost along trajectory
    df = DiffFxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_stage) # Derivative of dynamics along trajectory
    dϕ = Diffϕx(prob.nₓ) # Derivative of phase cost
    dg = DiffGxup(prob.nₓ, prob.nᵤ, prob.nₚ, prob.n_g, prob.n_stage) # Derivative of terminal cost
    dψ = Diffψx(prob.n_λ, prob.nₓ) # Derivative of phase constraint
    dv = DiffVxλ(prob.nₓ, prob.n_λ, prob.n_stage) # Derivative of cost-to-go function

    is_updated = true # Update flag
    hddp_status = :initial # HDDP initial status
    Δ_trust_region = prob.kwargs.Δ_trust_region_ini # Trust region radius

    model_quadprog = OSQP.Model() # Quadratic Programming Model

    # Step 0: Forward sweep propagate trajectory
    x_all_new, u_all_new, l_cost_all_new, ϕ_cost, ψ_constr = forward_sweep_propagate(prob, x_all, u_all, NaN, prob.p, β_all, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new) #=t_all=#
    x_all .= x_all_new
    u_all .= u_all_new
    l_cost_all .= l_cost_all_new

    elapsed_time = @elapsed for iter = 1:kwargs_.max_minor_iter

        ΔJ_expected, ΔJ_actual = 1.0e15, 1.0e15

        if !kwargs_.is_silent
            if ((iter - 1) % 10) == 0
                @printf("+--------+---------+-----------+-----------+-----------+-----------+-----------+-----+\n")
                @printf("|  iter  | update  |  cost J   |  exp. ΔJ  |  act. ΔJ  | ψ_constr  | log10(Δ)  | aux |\n")
                @printf("+--------+---------+-----------+-----------+-----------+-----------+-----------+-----+\n")
            end
        end

        # Step 1: Forward sweep = Differentiate dynamics and cost along new trajectory
        if is_updated
            df, dl, dϕ, dg, dψ = forward_sweep_diff(prob, x_all, u_all, NaN, prob.p, df, dl, dϕ, dg, dψ) #=t_all=#
            is_updated = false
        end

        # Step 2: Backward sweep = Compute optimal control law and cost-to-go function
        hddp_status, expected_reduction, dv, α_all, β_all, γ_all, Δλ = backward_sweep(prob, model_quadprog, x_all, u_all, NaN, prob.p, λ, Δx_all, df, dl, dϕ, dg, dψ, Δ_trust_region, expected_reduction, dv, α_all, β_all, γ_all, Δλ) #=t_all=#

        # Step 3: Convergence test
        ΔJ_expected = sum(expected_reduction[1, :] + expected_reduction[2, :])
        if abs(ΔJ_expected) < prob.kwargs.tol_optimal && sum(ψ_constr) < prob.kwargs.tol_feasible && hddp_status == :backward_success
            hddp_status = :solved
            break
        else
            # PsUpdate
            # staticOptimzied
        end

        # Step 4: Forward-sweep and trust-region update
        if hddp_status == :backward_success

            @tensor u_all_new[i, k] = u_all[i, k] + α_all[i, k] + γ_all[i, j, k] * Δλ[j]
            x_all_new, u_all_new, l_cost_all_new, ϕ_cost_new, ψ_constr_new = forward_sweep_propagate(prob, x_all, u_all, NaN, prob.p, β_all, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new) #=t_all=#
            ΔJ_actual = sum(l_cost_all_new) + ϕ_cost_new + (λ + Δλ)' * ψ_constr_new - sum(l_cost_all) - ϕ_cost - λ' * ψ_constr
            ρ_rate = ΔJ_actual / ΔJ_expected

            # Trust Region Update
            if (ρ_rate >= 1.0 - prob.kwargs.trust_region_ϵ1) # && (ρ_rate <= 1.0 + prob.kwargs.trust_region_ϵ1)
                Δ_trust_region = minimum([(1.0 + prob.kwargs.trust_region_κ) * Δ_trust_region, prob.kwargs.Δ_trust_region_max])
                hddp_status = :forward_success
            end
            if (ρ_rate >= 1.0 - prob.kwargs.trust_region_ϵ2) # && (ρ_rate <= 1.0 + prob.kwargs.trust_region_ϵ2)
                hddp_status = :forward_success
            else
                hddp_status = :forward_failure
            end

        end

        # Check the trust region radius
        if Δ_trust_region <= prob.kwargs.Δ_trust_region_min
            hddp_status = :trust_region_failed
            @warn "Trust region radius is too small (Δ_trust_region = " * string(Δ_trust_region) * ")"
            break
        end

        # Step 5: Accept (or reject) and update reference trajectory, draw graphics
        if hddp_status == :forward_success
            # Update Penalty (if needed)

            # Update trajectory
            x_all .= x_all_new
            Δx_all .= x_all_new .- x_all
            u_all .= u_all_new
            l_cost_all .= l_cost_all_new
            ϕ_cost = ϕ_cost_new
            ψ_constr = ψ_constr_new
            λ += Δλ
            is_updated = true

            # Print Status
            if !kwargs_.is_silent
                @printf("| %6d | %s | %+.2e | %+.2e | %+.2e | %+.2e | %+.2e | %s |\n", iter, "UPDATED", sum(l_cost_all) + ϕ_cost, ΔJ_expected, ΔJ_actual, sum(ψ_constr), log10(Δ_trust_region), string(hddp_status)[1:3])
            end

            # Update Trace
            push!(trace, :update, iter, true)
            push!(trace, :cost, iter, sum(l_cost_all) + ϕ_cost)
            push!(trace, :phase_constraint, iter, sum(ψ_constr))
            push!(trace, :dj_exp, iter, ΔJ_expected)
            push!(trace, :dj_act, iter, ΔJ_actual)
            push!(trace, :trust_region_Δ, iter, Δ_trust_region)

        else
            # Change Trust Region Radius
            Δ_trust_region = maximum([(1.0 - prob.kwargs.trust_region_κ) * Δ_trust_region, prob.kwargs.Δ_trust_region_min])

            # Print Status
            if !kwargs_.is_silent
                @printf("| %6d | %s | %+.2e | %+.2e | %+.2e | %+.2e | %+.2e | %s |\n", iter, "Oops...", sum(l_cost_all) + ϕ_cost, ΔJ_expected, ΔJ_actual, sum(ψ_constr), log10(Δ_trust_region), string(hddp_status)[1:3])
            end

            # Update Trace
            push!(trace, :update, iter, false)
            push!(trace, :cost, iter, sum(l_cost_all) + ϕ_cost)
            push!(trace, :phase_constraint, iter, sum(ψ_constr))
            push!(trace, :dj_exp, iter, ΔJ_expected)
            push!(trace, :dj_act, iter, ΔJ_actual)
            push!(trace, :trust_region_Δ, iter, Δ_trust_region)
        end


    end

    # Print Final Results
    if !kwargs_.is_silent
        (minutes, seconds) = fldmod(elapsed_time, 60)
        (hours, minutes) = fldmod(minutes, 60)

        @printf("======================================================================================\n")
        @printf("* HDDP Results\n")
        @printf("- Status: %s\n", string(hddp_status))
        @printf("- Iterations: %6d\n", ValueHistories.length(trace, :cost))
        @printf("- Objective value: %12.7e\n", last(trace, :cost)[2])
        @printf("- Phase constraints value: %12.7e\n", last(trace, :phase_constraint)[2])
        @printf("- Expected cost reduction: %12.7e\n", last(trace, :dj_exp)[2])
        @printf("- Elapsed time (HH:MM:ss): %02d:%02d:%06.3f\n", hours, minutes, seconds)
        @printf("======================================================================================\n")
    end

    return hddp_status, trace, x_all, u_all, l_cost_all, ϕ_cost, ψ_constr

end

"""
Output the results of HDDP to TOML files.

# Arguments
- `file_trjdata`: File name of trajectory data
- `file_config`: File name of configuration
"""
function output_toml(file_trjdata, file_config)
    date_now = Dates.now()

    # Data Formatting
    data = Dict(
        "title" => "Initial guess file for double integrator problem",
        "datetime" => date_now,
        "comment" => "This sample problem corresponds to used in MATLAB DDP",
        "phase" => [Dict(
            "state_node" => [-1.000000000000e+01, +0.000000000000e+00],
            "control_fwd" => [+0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00, +0.000000000000e+00],
            "lagrange_multiplier" => [+0.000000000000e+00, +0.000000000000e+00],
            "static_param" => [+1.000000000000e+01]
        ),]
    )

    open(file_trjdata, "w") do io
        TOML.print(io, data)
    end

end

# def output_toml(self, file_trjdata, file_config):
#     """Output TOML Files Used in Trajectory Optimization

#     Args:
#         file_trjdata (str): File Name of Trajectory Data
#         file_config (str): File Name of Configuration

#     Returns:
#         N/A

#     """
#     dt_now = datetime.datetime.now()

#     # SNOPT Default Options
#     trjdata_dict = self._iniguess
#     trjdata_dict['phase'] = self._vm.unpack(self.result.x)
#     self._vm.unscale(trjdata_dict['phase'], is_packed=False)

#     trjdata_dict['datetime'] = dt_now
#     toml.dump(trjdata_dict, open(file_trjdata, mode='w'),
#                 encoder=toml.TomlNumpyEncoder())
#     # Output
#     config_out = self._config
#     config_out['datetime'] = dt_now
#     toml.dump(config_out, open(file_config, mode='w'),
#                 encoder=toml.TomlNumpyEncoder())

end # module DifferentialDynamicProgramming
