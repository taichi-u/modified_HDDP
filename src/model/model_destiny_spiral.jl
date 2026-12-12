using LinearAlgebra
using ForwardDiff
using NamedTupleTools
using .Dynamics

export DestinySpiral

"""
DestinySpiral{K}(; kwargs...)

Constructor of the Struct `DestinySpiral{K}`.

# Keyword Arguments
- `cu`: Coefficient of stage cost (default value is 1.0).
- `cxf`: Coefficient of phase cost (defaults value is [1.0e1, 1.0e1]).
- `xf_target`: Target final state vectors (default value is [0.0, 0.0]).
- `a_mat`: Coefficient Matrix A (default value is [1.0 0.15; 0.0 1.0]).
- `b_mat`: Coefficient Matrix B (default value is [0; 0.25])
- `max_thrust`: Upper bound of control inputs (default value is 1.0).
- `eps`: Small value (default value is 1.0e-6)
"""
struct DestinySpiral{K} <: HDDPModel
    super_model::TwoBodySundman
    num_stage_constraints::Integer
    num_phase_constraints::Integer
    params::K

    """
    Constructor of DestinySpiral
    """
    function DestinySpiral(; kwargs...)
        # Merge keyword argments
        _lsf = 1.0e5
        _tsf = 1.0e5
        _msf = 1.0e2
        defaults = (;
            lsf=_lsf,
            tsf=_tsf,
            msf=_msf,
            cmf=1.0,
            cxf=[1.0],
            xf_target=+384748.0 / _lsf,
            r_min = 26378.1366/_lsf, # Minimum radius, km (considering radiation belt altitude 20000 km)
            μ=(398600.4354360959 / (_lsf^3 / _tsf^2)), # GM of the Earth, km3/s2
            Δν=2.0π / 100.0, # rad
            isp=3000.0 / _tsf, #= s =#
            max_thrust=4.0e-5 / (_msf * _lsf / _tsf^2), # kN = 36-40mN
            eps=1.0e-6,
            barrier_param=1.0e-4, # Barrier function parameter (small positive numbers)
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        # Number of stage and phase constraints
        _num_stage_constraints = 1 # Low-thrust constraint
        _num_phase_constraints = 1 # Flyby Problem

        return new{typeof(params)}(
            TwoBodySundman(; params...),
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

stage_constraint_func(model::DestinySpiral, x_all, u_all, t_all, p) = stage_constraint_func(model.super_model, x_all, u_all, t_all, p)
stage_constraint_func_diff(model::DestinySpiral, x_all, u_all, t_all, p, dg) = stage_constraint_func_diff(model.super_model, x_all, u_all, t_all, p, dg)
dynamics_func(model::DestinySpiral, x_all, u_all, t_all, p) = dynamics_func(model.super_model, x_all, u_all, t_all, p)
dynamics_func_diff(model::DestinySpiral, x_all, u_all, t_all, p, df) = dynamics_func_diff(model.super_model, x_all, u_all, t_all, p, df)

""" 
Stage Cost Function of Kepler Motion

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Returns
- `l`: Stage cost values.
"""
function stage_cost_func(model::DestinySpiral, x_all, u_all, t_all, p)
    l = model.params.barrier_param * exp.( -(sqrt.(x_all[1, :] .^ 2 .+ x_all[2, :] .^ 2 .+ x_all[3, :] .^ 2) .- model.params.r_min)./model.params.barrier_param )
    return l
end

"""
Derivatives of Stage Cost Function of Kepler Motion

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `dl`: Derivatives of stage cost (For output).

# Returns
- `dl`: Derivatives of stage cost (For output).
"""
function stage_cost_func_diff(model::DestinySpiral, x_all, u_all, t_all, p, dl)
    # Precalculation
    r = x_all[1:3, :]
    r_norm = sqrt.(x_all[1, :] .^ 2 .+ x_all[2, :] .^ 2 .+ x_all[3, :] .^ 2)
    exp_r = exp.( -(r_norm .- model.params.r_min)./model.params.barrier_param )
    n_stage = size(u_all, 2)

    dl.dx .= 0.0
    dl.du .= 0.0
    dl.dp .= 0.0
    dl.dxx .= 0.0
    dl.dxu .= 0.0
    dl.duu .= 0.0
    dl.dpp .= 0.0
    dl.dxp .= 0.0
    dl.dup .= 0.0
    
    for k=1:n_stage
        dl.dx[1:3,k] = -exp_r[k]*r[:,k]./r_norm[k]
        dl.dxx[1:3,1:3,k] = (1.0/model.params.barrier_param)*exp_r[k]*(r[:,k]*r[:,k]')/(r_norm[k]^2) - exp_r[k]*(r_norm[k]^2*Matrix{Float64}(I,3,3) - r[:,k]*r[:,k]')/(r_norm[k]^3)
    end

    return dl
end

"""
Phase Cost Function of Two Body Problem with Sundman Transformation

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Returns
- `ϕ`: Phase cost values.
"""
function phase_cost_func(model::DestinySpiral, xf, p)
    # Calculation of Phase Constraints
    ψ = phase_constraint_func(model, xf, p)

    # Calculation of Phase Cost
    ϕ = -model.params.cmf * xf[7] + ψ' * diagm(model.params.cxf) * ψ
    return ϕ
end

"""
Derivatives of Phase Cost Function of Two Body Problem with Sundman Transformation

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.
- `dϕ`: Derivatives of phase cost (For output).

# Returns
- `dϕ`: Derivatives of phase cost (For output).
"""
function phase_cost_func_diff(model::DestinySpiral, xf, p, dϕ)
    # Calculation of Phase Constraints
    ψ = phase_constraint_func(model, xf, p; differentiating=true)
    dψ_dx_auto = ForwardDiff.jacobian((x) -> phase_constraint_func(model, x, p), xf[1:6])
    d2ψ_dx2_auto = reshape(ForwardDiff.jacobian(xf -> ForwardDiff.jacobian((x) -> phase_constraint_func(model, x, p), xf[1:6]), xf[1:6]), 1, 6, 6)

    # Calculate Derivatives of the Phase Cost
    dϕ.dx .= 0.0
    dϕ.dxx .= 0.0
    dϕ.dx[1:6] = 2.0 * ψ' * diagm(model.params.cxf) * dψ_dx_auto
    dϕ.dx[7] = -model.params.cmf
    dϕ.dxx[1:6, 1:6] = 2.0 * dψ_dx_auto' * diagm(model.params.cxf) * dψ_dx_auto + 2.0 * ψ[1] * model.params.cxf[1] * d2ψ_dx2_auto[1, :, :]
    return dϕ
end

""" 
Phase Constraint Function

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Returns
- `ψ`: Phase constraint values.
```
"""
function phase_constraint_func(model::DestinySpiral, xf, p; differentiating=false)
    k_vec = [0.0, 0.0, 1.0]
    h_vec = cross(xf[1:3], xf[4:6])
    h = norm(h_vec)
    k_cross_h = cross(k_vec, h_vec)
    node_norm = norm(k_cross_h)
    if !isfinite(node_norm) || node_norm <= sqrt(eps(Float64)) * h
        throw(DomainError(node_norm, "DestinySpiral requires a well-defined ascending node"))
    end
    e_vec = cross(xf[4:6], h_vec) / model.params.μ - xf[1:3] / norm(xf[1:3])
    projection = dot(e_vec, k_cross_h)
    if differentiating && iszero(projection)
        throw(DomainError(projection, "The absolute node projection is not differentiable at zero"))
    end
    ψ = [model.params.μ * model.params.xf_target * (1.0 - abs(projection) / node_norm) - h^2]
    return ψ
end

"""
Derivatives of Phase Constraint Function

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Returns
- `dψ`: Derivatives of phase constraint (For output).
"""
function phase_constraint_func_diff(model::DestinySpiral, xf, p, dψ)
    phase_constraint_func(model, xf, p; differentiating=true) # Validate the geometry before differentiating.
    dψ_dx_auto = ForwardDiff.jacobian((x) -> phase_constraint_func(model, x, p), xf[1:6])
    d2ψ_dx2_auto = reshape(ForwardDiff.jacobian(xf -> ForwardDiff.jacobian((x) -> phase_constraint_func(model, x, p), xf[1:6]), xf[1:6]), 1, 6, 6)

    # Derivatives
    dψ.dx .= 0.0
    dψ.dx[1, 1:6] = dψ_dx_auto
    dψ.dxx .= 0.0
    dψ.dxx[1, 1:6, 1:6] = d2ψ_dx2_auto
    return dψ
end
