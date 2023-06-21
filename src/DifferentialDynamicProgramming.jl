module DifferentialDynamicProgramming
using ValueHistories

export HDDP
export solve

include("model_double_integrator.jl")
include("forward_sweep.jl")
include("backward_sweep.jl")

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
- `x0`: Initial state.
- `u_guess`: Initial guess of the control input.
- `kwargs`: Keyword arguments.

# Keyword Arguments
- `id_center`: ID of the center body.
- `ref_frame`: Reference frame.
- `lsf`: Length scale factor.
- `tsf`: Time scale factor.
- `msf`: Mass scale factor.
- `need_stm`: Whether the STM is needed.
"""
struct HDDP{K}
    # Fields
    nₓ::Integer # Dimension of the state vector
    nᵤ::Integer # Dimension of the control vector
    n_stage::Integer # Number of stages
    m_phase::Integer # Number of phases
    x0::Array{Float64,1} # Initial state
    u_guess::Array{Float64,2} # Initial guess of control inputs
    control_policy_α::Array{Float64,2} # Open loop control policy obtained by DDP backward sweep
    control_policy_β::Array{Float64,3} # Linear closed loop control policy obtained by DDP backward sweep
    expected_cost::Array{Float64,2} # Expected Cost
    dv_dx::Array{Float64,2} # 1st order derivative of cost-to-go function
    dv_dxx::Array{Float64,3} # 2nd order derivative of cost-to-go function
    kwargs::K # Keyword arguments

    # Constructor of the Struct
    function HDDP(iniguess, kwargs...)

        # Merge keyword argments
        defaults = (;
            Δ_trust_region_ini=1.0e-2, # Initial value of trust region radius
            ν_trust_region_scaling=1.0e+1 # Scaling parameter of trust-region raduis
        )
        kwargs_ = merge(defaults, kwargs)

        # Getting Initial Guess Data
        x0 = iniguess["phase"][1]["state_node"]
        u_guess = hcat(iniguess["phase"][1]["control_fwd"])

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0)
        nᵤ_ = size(u_guess, 2)
        n_stage_ = size(u_guess, 1)

        # Initialization of fields
        control_policy_α_ = zeros(n_stage_, nᵤ_)
        control_policy_β_ = zeros(n_stage_, nᵤ_, nₓ_) # TODO: Load from initial guess
        expected_cost_ = zeros(n_stage_, 2)
        dv_dx_ = zeros(n_stage_ + 1, nₓ_)
        dv_dxx_ = zeros(n_stage_ + 1, nₓ_, nₓ_)
        # df_dx = zeros(n_stage_ + 1, nₓ_, nₓ_)
        # df_dxx = zeros(n_stage_ + 1, nₓ_, nₓ_, nₓ_)

        # Substitute the value to the fields
        new{typeof(kwargs_)}(
            nₓ_,
            nᵤ_,
            n_stage_,
            1,            #= m_phase_ =#
            x0,
            u_guess,
            control_policy_α_,
            control_policy_β_,
            expected_cost_,
            dv_dx_,
            dv_dxx_,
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
        abstol=1.0e-10 # Absolute Tolerance
    )
    kwargs_ = merge(defaults, kwargs)

    # Trace of optimization steps
    trace = MVHistory()

    # Step 0: Forward sweep propagate trajectory
    forward_sweep_propagate()

    is_converged = false
    for iter = 1:kwargs_.max_minor_iter

        # Step 1: Forward sweep = Differentiate dynamics and cost along new trajectory
        forward_sweep_diff()

        # Step 2: Backward sweep = Compute optimal control law and cost-to-go function
        backward_sweep()

        # Step 3: Convergence test
        if is_converged
            break
        else
        end

        # Step 4: Forward-sweep and trust-region update
        forward_sweep_propagate()

        # Step 5: Accept (or reject) and update reference trajectory, draw graphics
        push!(trace, :iter, iter, iter)

    end

    return trace

end

end # module
