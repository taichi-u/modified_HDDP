using LinearAlgebra
using TensorOperations
using DifferentialEquations

export TwoBodyPropagator
export propagate

"""
TwoBodyPropagator{K}(x0, tspan; kwargs...)

Constructor of the Struct `TwoBodyPropagator{K}`.

# Arguments
- `x0`: Initial state vector.
- `tspan`: Time span.
- `kwargs`: List of bodies.

# Keyword Arguments
- `μ`: Gravitational parameter.
- `g0`: Gravitational acceleration at the surface of the Earth.
- `isp`: Specific impulse.
- `eps_mass_leak`: Mass leak parameter.
- `need_stm`: Whether the STM is needed.
"""
struct TwoBodyPropagator{K}
    # Fields
    x0 #::Array{Float64,1} NOTE: To run `ForwardDiff``, it is better not to specify the type.
    tspan #::Tuple{Float64,Float64} NOTE: To run `ForwardDiff``, it is better not to specify the type.
    stm0::Array{Float64,1}
    kwargs::K

    # Constructor of the Struct
    function TwoBodyPropagator(x0, tspan; kwargs...)

        # Merge kwargs with defaults
        defaults = (;
            μ=132712440041.9393, # GM of the Sun
            g0=9.8e-3, #= km/s^2 =#
            isp=3000.0, #= s =#
            eps_mass_leak=1.0e-6, # Mass leak parameter (Small numbers)
            need_stm=true,
            df_dy=zeros(10, 10), # Jacobian of the EOM (Templrarly set)
            d2f_dy2=zeros(10, 10, 10), # Hessian of the EOM (Templrarly set)
            δ=Matrix{Float64}(I, 3, 3) # Kronecker delta function
        )
        kwargs_ = merge(defaults, kwargs) # defaults: NamedTuple, kwargs: Dict{Symbol,Any}

        # Substitute the value to the fields
        new{typeof(kwargs_)}(x0, tspan, vec([vec(Matrix{Float64}(I, 10, 10)); zeros(1000, 1)]), kwargs_)
    end
end

"""
   eom_tbp!(dydt, y, p, t)

Computes the equation of motion for the Two body problem.

# Arguments
- `dydt`: The derivative of the state vector.
- `y`: The state and control vector.
- `params`: The parameter sets.
- `t`: The time.
"""
function eom_tbp!(dydt, y, params, t)
    # Initialize dx/dt
    dydt .= 0.0
    r = y[1:3]
    v = y[4:6]
    m = y[7]
    u = y[8:10]
    w0 = params.g0 * params.isp

    # Compute norm of r and u
    r_norm = norm(r)
    u_norm = sqrt(dot(u, u) + params.eps_mass_leak)

    # Return
    ## Calculate Gravitational Acceleration
    dydt[1:3] = v
    dydt[4:6] = -params.μ .* r ./ r_norm^3 .+ u ./ m
    dydt[7] = -u_norm ./ w0
    dydt[8:10] .= 0.0

end

"""
   eom_tbp_with_stm!(dydt, y, p, t)

Computes the equation of motion for the Two body problem.

# Arguments
- `dydt`: The derivative of the state vector.
- `y`: The state and control vector.
- `params`: The parameter sets.
- `t`: The time.
"""
function eom_tbp_with_stm!(dydt, y, params, t)
    # Initialize dx/dt
    dydt .= 0.0
    params.df_dy .= 0.0
    params.d2f_dy2 .= 0.0
    r = y[1:3]
    v = y[4:6]
    m = y[7]
    u = y[8:10]
    Φ = reshape(y[11:110], 10, 10)
    Ψ = reshape(y[111:1110], 10, 10, 10)
    w0 = params.g0 * params.isp

    # Compute norm of r and u
    r_norm = norm(r)
    u_norm = sqrt(dot(u, u) + params.eps_mass_leak)

    # Compute 1st Order Derivatives
    ## Compute df_dy
    coef_a = -params.μ / r_norm^3 
    coef_b = 3.0params.μ / r_norm^5
    @tensor da_dr[p, i] :=  coef_a * params.δ[p, i] + coef_b * r[p] * r[i]
    da_dm = reshape(-u ./ (m^2), 3, 1)
    @tensor da_du[p, i] := params.δ[p, i] / m
    dm_du = reshape(-u ./ (w0 * u_norm), 1, 3)

    ## Allocate
    params.df_dy[1:3, 4:6] = params.δ
    params.df_dy[4:6, 1:3] = da_dr
    params.df_dy[4:6, 7] = da_dm
    params.df_dy[4:6, 8:10] = da_du
    params.df_dy[7, 8:10] = dm_du

    # Compute 2nd Order Derivatives
    ## Compute func_d2f_dy2
    coef_c = 15.0params.μ / r_norm^7
    @tensor d2a_dr2[p, i, j] := coef_b * (params.δ[p, i] * r[j] + params.δ[p, j] * r[i] + params.δ[i, j] * r[p])  - coef_c * r[i] * r[j] * r[p]
    d2a_dm2 = reshape(2.0u / (m^3), 3, 1, 1)
    d2a_dmdu = reshape(-params.δ / (m^2), 3, 1, 3)
    d2m_du2 = reshape(-params.δ ./ (u_norm * w0) + (u * u') ./ (u_norm^3 * w0), 1, 3, 3)

    ## Allocate
    params.d2f_dy2[4:6, 1:3, 1:3] = d2a_dr2
    params.d2f_dy2[4:6, 7, 7] = d2a_dm2
    params.d2f_dy2[4:6, 7, 8:10] = d2a_dmdu
    params.d2f_dy2[4:6, 8:10, 7] = reshape(d2a_dmdu, 3, 3, 1)
    params.d2f_dy2[7, 8:10, 8:10] = d2m_du2


    # Return
    ## Calculate Gravitational Acceleration
    dydt[1:3] = v
    dydt[4:6] = -params.μ .* r ./ r_norm^3 .+ u ./ m
    dydt[7] = -u_norm ./ w0
    dydt[8:10] .= 0.0

    ## For STM computation
    dΦ_dt = params.df_dy * Φ
    @tensor dΨ_dt[p, q, r] := Φ[j, r] * params.d2f_dy2[p, i, j] * Φ[i, q] + params.df_dy[p, i] * Ψ[i, q, r]

    # Postprocess
    dydt[11:110] .= vec(dΦ_dt)
    dydt[111:1110] .= vec(dΨ_dt)

end


"""
   propagate(prob, kwargs...)

Throws `PropagationError` if integration fails or the last sample is not the requested endpoint.

# Arguments
- `tbp`: TwoBodyPropagator definition
- `kwargs`: Keyword arguments.
"""
function propagate(tbp::TwoBodyPropagator; kwargs...)
    # Merge keyword argments
    defaults = (;
        reltol=1.0e-10, # Relative Tolerance
        abstol=1.0e-10 # Absolute Tolerance
    )
    kwargs_ = merge(defaults, kwargs)

    if !tbp.kwargs.need_stm # State vector only (without STM)

        # Define and solve of ODEProblem
        prob = ODEProblem(eom_tbp!, tbp.x0, tbp.tspan, tbp.kwargs)
        sol_ = solve_to_endpoint(prob; kwargs_...)

        # Postprocess (Unscaling)
        t_all = sol_.t
        state_all = sol_[1:10, :]

        # Return
        return t_all, state_all

    else # State vector with STM
        ## Preprocess (Scaling and initial STM)
        # Scaling
        x0_ = [vec(tbp.x0); tbp.stm0]

        ## Define and solve of ODEProblem
        prob = ODEProblem(eom_tbp_with_stm!, x0_, tbp.tspan, tbp.kwargs)
        sol_ = solve_to_endpoint(prob; kwargs_...)

        ## Postprocess (Reshape STMs and unscaling)
        t_all = sol_.t
        state_all = sol_[1:10, :]
        Φ_all = reshape(sol_[11:110, :], 10, 10, :)
        Ψ_all = reshape(sol_[111:1110, :], 10, 10, 10, :)

        # Return 
        return t_all, state_all, Φ_all, Ψ_all
    end

end
