module HybridDifferentialDynamicProgramming
using ValueHistories
using Printf
using OSQP

export HDDP
export solve

include("aux_diff.jl")
include("model_double_integrator.jl")
using .DoubleIntegrator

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

HDDP{K}(x0, u_guess; kwargs...) 

# Arguments
- `nₓ` : Dimension of the state vector
- `nᵤ` : Dimension of the control vector
- `nₚ` : Dimension of the static parameter vector
- `n_stage` : Number of stages
- `n_λ` : Number of phase constraints
- `m_phase` : Number of phases
- `x0` : Initial state
- `u_guess` : Initial guess of control inputs
- `λ` : Lagrange multiplier
- `p` : Static parameters
- `expected_cost` : Expected Cost
- `dv` : Derivative of cost-to-go function
- `kwargs` : Keyword arguments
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
    u_all::Array{Float64,2} # Initial guess of control inputs
    λ::Array{Float64,1} # Lagrange multiplier
    p::Array{Float64,1} # Static parameters
    kwargs::K # Keyword arguments

    # Constructor of the Struct
    function HDDP(iniguess, kwargs...)

        # Merge keyword argments
        defaults = (;
            Δ_trust_region_ini=1.0e-2, # Initial value of trust region radius
            trust_region_scaling_for_λ=1.0e+1, # Scaling parameter of trust-region raduis for λ
            ϵ_svd_trust_region=1.0e-8, # Tolerance to compute inverse in trust region computation (p.26, Eq.(39) of HDDP paper)
            near_zero_s=1.0e-20, # Near zero value smaller (quadprog)
            near_zero_l=1.0e-15, # Near zero value larger (quadprog)
            safe_guard_param_1=1.0e+1, # Safe guarding parameter 1
            safe_guard_param_2=1.0e+3, # Safe guarding parameter 2
            quadprog_verbose=false, # Verbose mode of quadprog (print output)
        )
        kwargs_ = merge(defaults, kwargs)

        # Getting Initial Guess Data
        x0_ = iniguess["phase"][1]["state_node"]
        u_all_ = iniguess["phase"][1]["control_fwd"]'
        λ_ = iniguess["phase"][1]["lagrange_multiplier"]
        p_ = iniguess["phase"][1]["static_param"]

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0_)
        nᵤ_ = size(u_all_, 1)
        nₚ_ = length(p_)
        n_λ_ = length(λ_)
        n_stage_ = size(u_all_, 2)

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
            u_all_,
            λ_,
            p_,
            # control_policy_α_,
            # control_policy_β_,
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
    x_all = zeros(prob.nₓ, prob.n_stage + 1) # State trajectory
    x_all[:,1] = prob.x0 # Initial state
    x_all_new = zeros(prob.nₓ, prob.n_stage + 1) # New state trajectory
    Δx_all = zeros(prob.nₓ, prob.n_stage + 1) # Change in state trajectory
    u_all = prob.u_all # Control along trajectory
    u_all_new = zeros(prob.nᵤ, prob.n_stage) # New control along trajectory
    λ = prob.λ # Lagrange multiplier
    Δλ = zeros(prob.n_λ) # Change in Lagrange multiplier

    expected_ΔJ = zeros(prob.n_stage, 2)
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
    
    is_converged = false # Convergence flag
    is_updated = true # Update flag
    is_success = false # Success flag
    Δ_trust_region = prob.kwargs.Δ_trust_region_ini # Trust region radius

    model_quadprog = OSQP.Model() # Quadratic Programming Model

    # Step 0: Forward sweep propagate trajectory
    x_all, u_all, l_cost_all, ϕ_cost, ψ_constr = forward_sweep_propagate(prob, x_all, u_all, #=t_all=# NaN,prob.p, α_all, β_all, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new)

    for iter = 1:kwargs_.max_minor_iter

        if !kwargs_.is_silent
            if ((iter-1)%10) == 0
                @printf("+--------+---------+----------+-----------+-----------+----------+-----+\n")
                @printf("   iter    update     cost J     exp. ΔJ     act. ΔJ    log10(Δ)   aux  \n")
                @printf("+--------+---------+----------+-----------+-----------+----------+-----+\n")
            end
        end

        # Step 1: Forward sweep = Differentiate dynamics and cost along new trajectory
        if is_updated
            df, dl, dϕ, dg, dψ = forward_sweep_diff(prob, x_all, u_all, #=t_all=# NaN, prob.p, df, dl, dϕ, dg, dψ)
            is_updated = false
        end

        # Step 2: Backward sweep = Compute optimal control law and cost-to-go function
        is_success, expected_ΔJ, dv, α_all, β_all, γ_all, Δλ = backward_sweep(prob,model_quadprog,x_all,u_all,#=t_all=# NaN,prob.p,λ,Δx_all,df,dl,dϕ,dg,dψ,Δ_trust_region,expected_ΔJ,dv,α_all,β_all,γ_all,Δλ)
        
        # Step 3: Convergence test
        if is_converged
            break
        else
        end

        # Step 4: Forward-sweep and trust-region update
        # x_all, u_all, l_cost_all, ϕ_cost, ψ_constr = forward_sweep_propagate(prob, x_all, u_all, α_all, β_all, prob.p, Δ_trust_region, x_all_new, u_all_new, l_cost_all_new)

        # Step 5: Accept (or reject) and update reference trajectory, draw graphics
        if !kwargs_.is_silent
            @printf("| %6d | %s | %.2e | %.3e | %.3e | %.2e | %s\n", iter, "SUCCESS", 1.0, 0.0, 0.0, 0.0, " a ")
        end
        push!(trace, :iter, iter, iter)

    end

    return trace

end

end # module DifferentialDynamicProgramming
