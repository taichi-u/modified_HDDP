module DifferentialDynamicProgramming
using ValueHistories
using Printf

export HDDP
export solve

include("model_double_integrator.jl")
include("forward_sweep.jl")
include("backward_sweep.jl")
include("aux_diff.jl")

using .DoubleIntegrator

"""
Initialization function of the DifferentialDynamicProgramming module, 
    which is called immediately after the module is loaded (e.g., by import, 
    using, or require) at runtime for the first time (i.e., __init__ is only 
    called once, and only after all statements in the module have been executed).
"""
function __init__()
    # Initialization
end

"""
# Hybrid Differential Dynamic Programming

HDDP{K}(x0, u_guess; kwargs...) 

# Arguments
- `nₓ` : Dimension of the state vector
- `nᵤ` : Dimension of the control vector
- `nₚ` : Dimension of the static parameter vector
- `n_stage` : Number of stages
- `m_phase` : Number of phases
- `x0` : Initial state
- `u_guess` : Initial guess of control inputs
- `p` : Static parameters
- `control_policy_α` : Open loop control policy obtained by DDP backward sweep
- `control_policy_β` : Linear closed loop control policy obtained by DDP backward sweep
- `expected_cost` : Expected Cost
- `dv_dx` : 1st order derivative of cost-to-go function
- `dv_dxx` : 2nd order derivative of cost-to-go function
- `kwargs` : Keyword arguments
"""
struct HDDP{K}
    # Fields
    nₓ::Integer # Dimension of the state vector
    nᵤ::Integer # Dimension of the control vector
    nₚ::Integer # Dimension of the static parameter vector
    n_stage::Integer # Number of stages
    n_λ::Integer # Number of phase constraints
    m_phase::Integer # Number of phases
    x0::Array{Float64,1} # Initial state
    u_all::Array{Float64,2} # Initial guess of control inputs
    λ::Array{Float64, 1} # Lagrange multiplier
    p::Array{Float64,1} # Static parameters
    # control_policy_α::Array{Float64,2} # Open loop control policy obtained by DDP backward sweep
    # control_policy_β::Array{Float64,3} # Linear closed loop control policy obtained by DDP backward sweep
    expected_cost::Array{Float64,2} # Expected Cost
    dv::DiffVx # Derivatives of cost-to-go function
    kwargs::K # Keyword arguments

    # Constructor of the Struct
    function HDDP(iniguess, kwargs...)

        # Merge keyword argments
        defaults = (;
            Δ_trust_region_ini=1.0e-2, # Initial value of trust region radius
            ν_trust_region_scaling=1.0e+1, # Scaling parameter of trust-region raduis
            safe_guard_param_1=1.0e+1, # Safe guarding parameter 1
            safe_guard_param_2=1.0e+3, # Safe guarding parameter 2
        )
        kwargs_ = merge(defaults, kwargs)

        # Getting Initial Guess Data
        x0_ = iniguess["phase"][1]["state_node"]
        u_all_ = hcat(iniguess["phase"][1]["control_fwd"])
        λ_ = iniguess["phase"][1]["lagrange_multiplier"]
        p_ = iniguess["phase"][1]["static_param"]

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0_)
        nᵤ_ = size(u_all_, 2)
        nₚ_ = length(p_)
        n_λ_ = length(λ_)
        n_stage_ = size(u_all_, 1)

        # Initialization of fields
        # control_policy_α_ = zeros(n_stage_, nᵤ_)
        # control_policy_β_ = zeros(n_stage_, nᵤ_, nₓ_) # TODO: Load from initial guess
        expected_cost_ = zeros(n_stage_, 2)

        # Substitute the value to the fields
        new{typeof(kwargs_)}(
            nₓ_,
            nᵤ_,
            nₚ_,
            n_λ_,
            n_stage_,
            1,            #= m_phase_ =#
            x0_,
            u_all_,
            λ_,
            p_,
            # control_policy_α_,
            # control_policy_β_,
            expected_cost_,
            DiffVx(n_stage_, nₓ_),
            kwargs_)
    end
end

"""
   solve(prob, kwargs...)

Solve Hybrid Differential Dynamic Programming (HDDP) problem.

# Arguments
- `prob`: HDDP definition
- `kwargs`: Keyword arguments.
"""
function solve(prob::HDDP; kwargs...)

    # Merge keyword argments
    defaults = (;
        max_major_iter=100, # maximum major iterations
        max_minor_iter=100, # maximum minor iterations
        reltol=1.0e-10, # Relative Tolerance
        abstol=1.0e-10, # Absolute Tolerance
        is_silent=false, # Silent mode
    )
    kwargs_ = merge(defaults, kwargs)

    if !kwargs_.is_silent
        @printf("========================================================================\n")
        @printf("         Hybrid Differential Dynamic Programming (HDDP) - Beta          \n")
        @printf("========================================================================\n")
    end

    # Initialization
    trace = MVHistory() # Trace of optimization steps
    x_all = zeros(prob.n_stage + 1, prob.nₓ) # State trajectory
    x_all[1, :] = prob.x0' # Initial state
    x_all_new = zeros(prob.n_stage + 1, prob.nₓ) # New state trajectory
    u_all = prob.u_all # Control along trajectory
    u_all_new = zeros(prob.n_stage, prob.nᵤ) # New control along trajectory
    α_all = zeros(prob.n_stage, prob.nᵤ) # Open loop control policy
    β_all = zeros(prob.n_stage, prob.nᵤ, prob.nₓ) # Linear closed loop control policy
    l_cost_all_new = zeros(prob.n_stage) # New cost along trajectory
    dl = DiffLxup(prob.n_stage, prob.nₓ, prob.nᵤ, prob.nₚ) # Derivative of stage cost along trajectory
    df = DiffFxup(prob.n_stage, prob.nₓ, prob.nᵤ, prob.nₚ) # Derivative of dynamics along trajectory
    dϕ = Diffϕx(prob.nₓ) # Derivative of phase cost
    dψ = Diffψx(prob.n_λ, prob.nₓ) # Derivative of phase constraint
    is_converged = false # Convergence flag
    Δ_trust_region = prob.kwargs.Δ_trust_region_ini # Trust region radius

    # Step 0: Forward sweep propagate trajectory
    x_all, u_all, l_cost_all, ϕ_cost, ψ_constr = forward_sweep_propagate(prob, x_all, u_all, α_all, β_all, prob.p, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new)

    for iter = 1:kwargs_.max_minor_iter

        if !kwargs_.is_silent
            if ((iter-1)%10) == 0
                @printf("+--------+---------+----------+-----------+-----------+----------+-----+\n")
                @printf("   iter    update     cost J     exp. ΔJ     act. ΔJ    log10(Δ)   aux  \n")
                @printf("+--------+---------+----------+-----------+-----------+----------+-----+\n")
            end
        end

        # Step 1: Forward sweep = Differentiate dynamics and cost along new trajectory
        #df_dx, df_dxx, dl_dx, dl_dxx, dϕ_dx, dϕ_dxx = forward_sweep_diff(prob, x_all, u_all, prob.p, #=t_all=# NaN)

        # Step 2: Backward sweep = Compute optimal control law and cost-to-go function
        backward_sweep()

        # Step 3: Convergence test
        if is_converged
            break
        else
        end

        # Step 4: Forward-sweep and trust-region update
        x_all, u_all, l_cost_all, ϕ_cost, ψ_constr = forward_sweep_propagate(prob, x_all, u_all, α_all, β_all, prob.p, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new)

        # Step 5: Accept (or reject) and update reference trajectory, draw graphics
        if !kwargs_.is_silent
            @printf("| %6d | %s | %.2e | %.3e | %.3e | %.2e | %s\n", iter, "SUCCESS", 1.0, 0.0, 0.0, 0.0, " a ")
        end
        push!(trace, :iter, iter, iter)

    end

    return trace

end

end # module DifferentialDynamicProgramming
