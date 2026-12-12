using LinearAlgebra
using TensorOperations
using DifferentialEquations

export TwoBodySundmanPropagator
export propagate

"""
TwoBodySundmanPropagator{K}(x0, tspan; kwargs...)

Constructor of the Struct `TwoBodySundmanPropagator{K}`.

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
struct TwoBodySundmanPropagator{K}
    # Fields
    x0 #::Array{Float64,1} NOTE: To run `ForwardDiff``, it is better not to specify the type.
    νspan #::Tuple{Float64,Float64} NOTE: To run `ForwardDiff``, it is better not to specify the type.
    kwargs::K

    # Constructor of the Struct
    function TwoBodySundmanPropagator(x0, νspan; kwargs...)

        # Levi-civita symbol
        levi_civita = zeros(3,3,3)
        levi_civita[1,2,3] = levi_civita[2,3,1] = levi_civita[3,1,2] = 1.0
        levi_civita[1,3,2] = levi_civita[3,2,1] = levi_civita[2,1,3] = -1.0

        # Merge kwargs with defaults
        defaults = (;
            μ = 398600.4354360959, # GM of the Sun
            g0 = 9.8e-3, #= km/s^2 =#
            isp = 3000.0, #= s =#
            eps_mass_leak=1.0e-6, # Mass leak parameter (Small numbers)
            need_stm=true,
            df_dy = zeros(10, 10), # Jacobian of the EOM (Templrarly set)
            d2f_dy2 = zeros(10, 10, 10), # Hessian of the EOM (Templrarly set)
            dη_dy = zeros(10), # 1st order partial derivatives of η (Templrarly set)
            d2η_dy2 = zeros(10, 10), # 2nd order partial derivatives of η (Templrarly set)
            δ = Matrix{Float64}(I, 3, 3), # Kronecker delta function
            ϵ = levi_civita, # Levi-civita symbol
        )
        kwargs_ = merge(defaults, kwargs) # defaults: NamedTuple, kwargs: Dict{Symbol,Any}

        # Substitute the value to the fields
        new{typeof(kwargs_)}(x0, νspan, kwargs_)
    end
end

"""
   eom_tbp_sundman!(dydν, y, p, ν)

Computes the equation of motion for the Two body problem.

# Arguments
- `dydν`: The derivative of the state vector.
- `y`: The state and control vector.
- `params`: The parameter sets.
- `t`: The time.
"""
function eom_tbp_sundman!(dydν, y, params, ν)
    # Initialize dx/dt
    dydν .= 0.0
    r = y[1:3]
    v = y[4:6]
    m = y[7]
    u = y[8:10]
    w0 = params.g0*params.isp
    h = cross(r,v)

    # Compute norm of r and u
    r_norm = norm(r)
    u_norm = sqrt(dot(u,u) + params.eps_mass_leak )
    η = r_norm^2 / norm(h)

    # Return
    ## Calculate Gravitational Acceleration
    dydν[1:3] = v
    dydν[4:6] = -params.μ * r / r_norm^3 + u / m
    dydν[7] = -u_norm./w0
    dydν[8:10] .= 0.0

    # Sundman Transformation
    dydν .*= η

end

"""
   eom_tbp_with_stm_sundman!(dydt, y, params, ν)

Computes the equation of motion for the Two body problem.

# Arguments
- `dydt`: The derivative of the state vector.
- `y`: The state and control vector.
- `params`: The parameter sets.
- `t`: The time.
"""
function eom_tbp_with_stm_sundman!(dydν, y, params, ν)
    # Initialize dx/dt
    dydν .= 0.0
    params.df_dy .= 0.0
    params.d2f_dy2 .= 0.0
    r = y[1:3]
    v = y[4:6]
    m = y[7]
    u = y[8:10]
    Φ = reshape(y[11:110], 10, 10)
    Ψ = reshape(y[111:1110], 10, 10, 10)
    w0 = params.g0*params.isp
    h = cross(r,v)

    # Compute norm of r and u
    r_norm = norm(r)
    u_norm = sqrt(dot(u,u) + params.eps_mass_leak )
    η = r_norm^2 / norm(h)

    dydt = [v; -params.μ * r / r_norm^3 + u / m; -u_norm./w0; 0.0; 0.0; 0.0]

    # Calculate Partial derivatives of η
    dη_dy, d2η_dy2 = η_diffs!(r,v,params.δ,params.ϵ,params.dη_dy,params.d2η_dy2)

    # Compute 1st Order Derivatives
    ## Compute df_dy
    coef_a = -params.μ / r_norm^3 
    coef_b = 3.0params.μ / r_norm^5
    @tensor da_dr[p, i] := coef_a * params.δ[p, i] + coef_b * r[p] * r[i]
    da_dm = reshape(-u./(m^2), 3,1)
    @tensor da_du[p, i] := params.δ[p,i] / m
    dm_du = reshape(-u./(w0*u_norm), 1,3)

    ## Allocate
    params.df_dy[1:3,4:6] = params.δ
    params.df_dy[4:6,1:3] = da_dr
    params.df_dy[4:6,7] = da_dm
    params.df_dy[4:6,8:10] = da_du
    params.df_dy[7,8:10] = dm_du

    ## Sundman Transformation
    @tensor df_dy_sundman[p,i] := dη_dy[i]*dydt[p] + η*params.df_dy[p,i]

    # Compute 2nd Order Derivatives
    ## Compute func_d2f_dy2
    coef_c = 15.0params.μ / r_norm^7
    @tensor d2a_dr2[p, i, j] := coef_b * (params.δ[p, i]*r[j] + params.δ[p, j]*r[i] + params.δ[i, j]*r[p]) - coef_c * r[i] * r[j] * r[p]
    d2a_dm2 = reshape(2.0u/(m^3), 3,1,1)
    d2a_dmdu = reshape(-params.δ/(m^2), 3,1,3)
    d2m_du2 = reshape(-params.δ./(u_norm*w0) + (u*u')./(u_norm^3*w0), 1,3,3)

    ## Allocate
    params.d2f_dy2[4:6,1:3,1:3] = d2a_dr2
    params.d2f_dy2[4:6,7,7] = d2a_dm2
    params.d2f_dy2[4:6,7,8:10] = d2a_dmdu
    params.d2f_dy2[4:6,8:10,7] = reshape(d2a_dmdu,3,3,1)
    params.d2f_dy2[7,8:10,8:10] = d2m_du2

    ## Sundman Transformation
    @tensor d2f_dy2_sundman[p,i,j] := d2η_dy2[i,j]*dydt[p] + dη_dy[i]*params.df_dy[p,j] + dη_dy[j]*params.df_dy[p,i] + η*params.d2f_dy2[p,i,j]

    ## For STM computation
    dΦ_dν = df_dy_sundman * Φ
    @tensor dΨ_dν[p,q,r] := Φ[j,r] * d2f_dy2_sundman[p,i,j] * Φ[i,q] + df_dy_sundman[p,i] * Ψ[i,q,r]

    # Postprocess
    dydν[1:10] .= η.*dydt
    dydν[11:110] .= vec(dΦ_dν)
    dydν[111:1110] .= vec(dΨ_dν)
    
end

function η_diffs!(r, v, δ, ϵ, dη_dy, d2η_dy2)
    # Precalculation
    dη_dy .= 0.0
    d2η_dy2 .= 0.0
    r_norm = norm(r)
    h = cross(r,v)
    h_norm = norm(h)

    # Compute 1st Order Derivatives
    dη_dy[1:3] = 2.0*r/h_norm - r_norm^2/h_norm^3 * cross(v,h)
    dη_dy[4:6] = -r_norm^2/h_norm^3 * cross(h,r)

    # Compute 2nd Order Derivatives
    @tensor d2η_dv2[i,j] := 3.0*r_norm^2/h_norm^5 * ϵ[i,p,a]*h[p]*r[a]*ϵ[j,q,c]*h[q]*r[c] - r_norm^2/h_norm^3*ϵ[i,p,a]*r[a]*ϵ[j,p,c]*r[c]
    @tensor d2η_dvdr[i,j] := -2.0/h_norm^3 * ϵ[i,p,a]*h[p]*r[a]*r[j] + 3.0*r_norm^2/h_norm^5 * ϵ[i,p,a]*h[p]*r[a]*ϵ[j,d,q]*v[d]*h[q] - r_norm^2/h_norm^3 * ϵ[i,p,a]*r[a]*ϵ[j,d,p]*v[d] - r_norm^2/h_norm^3*ϵ[i,p,j]*h[p]
    @tensor d2η_dr2[i,j] := 2.0/h_norm * δ[i,j] - 2.0/h_norm^3 * ϵ[j,d,q]*v[d]*h[q]*r[i] - 2.0/h_norm^3*ϵ[i,b,p]*v[b]*h[p]*r[j] + 3.0*r_norm^2/h_norm^5 * ϵ[i,b,p]*v[b]*h[p]*ϵ[j,d,q]*v[d]*h[q] - r_norm^2/h_norm^3 * ϵ[i,b,p]*v[b]*ϵ[j,d,p]*v[d]

    d2η_dy2[1:3, 1:3] = d2η_dr2
    d2η_dy2[1:3, 4:6] = d2η_dvdr'
    d2η_dy2[4:6, 1:3] = d2η_dvdr
    d2η_dy2[4:6, 4:6] = d2η_dv2

    # Return
    return dη_dy, d2η_dy2
end

"""
   propagate(prob, kwargs...)

Throws `PropagationError` if integration fails or the last sample is not the requested endpoint.

# Arguments
- `tbp`: TwoBodySundmanPropagator definition
- `kwargs`: Keyword arguments.
"""
function propagate(tbp::TwoBodySundmanPropagator; kwargs...)
    # Merge keyword argments
    defaults = (;
        reltol=1.0e-10, # Relative Tolerance
        abstol=1.0e-10 # Absolute Tolerance
    )
    kwargs_ = merge(defaults, kwargs)

    if !tbp.kwargs.need_stm # State vector only (without STM)

        # Define and solve of ODEProblem
        prob = ODEProblem(eom_tbp_sundman!, tbp.x0, tbp.νspan, tbp.kwargs)
        sol_ = solve_to_endpoint(prob; kwargs_...)

        # Postprocess (Unscaling)
        t_all = sol_.t
        state_all = sol_[1:10, :]

        # Return
        return t_all, state_all

    else # State vector with STM
        ## Preprocess (Scaling and initial STM)
        # Scaling
        x0_ = [vec(tbp.x0); vec(Matrix{Float64}(I, 10, 10)); zeros(1000)]

        ## Define and solve of ODEProblem
        prob = ODEProblem(eom_tbp_with_stm_sundman!, x0_, tbp.νspan, tbp.kwargs)
        sol_ = solve_to_endpoint(prob; kwargs_...)

        ## Postprocess (Reshape STMs and unscaling)
        ν_all = sol_.t
        state_all = sol_[1:10, :]
        Φ_all = reshape(sol_[11:110, :], 10, 10, :)
        Ψ_all = reshape(sol_[111:1110, :], 10, 10, 10, :)

        # Return 
        return ν_all, state_all, Φ_all, Ψ_all
    end

end
