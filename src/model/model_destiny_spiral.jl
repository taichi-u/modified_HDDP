using LinearAlgebra
using ForwardDiff
using NamedTupleTools
using .Dynamics

export DestinySpiral

"""
    DestinySpiral(; control_formulation="cartesian", kwargs...)

Use three Cartesian thrust components with positive `dm_eps`, or
`"magnitude_relaxed_direction"` for four dimensionless controls and zero
coast mass consumption. `max_thrust` is scaled force, `g0` is in km/s²,
and `isp` is scaled time. Δν is the Sundman step in radians.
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
            eps=1.0e-6, g0=9.8e-3, dm_eps=1.0e-6,
            control_formulation=Dynamics.CARTESIAN,
            barrier_param=1.0e-4, # Barrier function parameter (small positive numbers)
        )
        params = low_thrust_parameters(merge_recursive(defaults, NamedTuple(kwargs)))

        params.μ > 0 || throw(ArgumentError("a node constraint requires positive μ"))
        # Number of stage and phase constraints
        _num_stage_constraints = params.control_formulation == Dynamics.RELAXED ? 3 : 1
        _num_phase_constraints = 1 # Flyby Problem

        return new{typeof(params)}(
            TwoBodySundman(; params...),
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

barrier_weight(p, radius) = exp(-(radius-p.r_min)/p.barrier_param)

function add_barrier_gradient!(out, p, x)
    radius = sqrt(x[1]^2 + x[2]^2 + x[3]^2)
    w = barrier_weight(p, radius)
    for i in 1:3
        out[i] -= w*x[i]/radius
    end
end

# A stage is charged at its initial node, never at x[N+1].
function spiral_barrier(p, x)
    radius = sqrt(x[1]^2 + x[2]^2 + x[3]^2)
    return p.barrier_param * barrier_weight(p, radius)
end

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
    n = check_stages(x_all, u_all)
    return [spiral_barrier(model.params, view(x_all,:,k)) for k in 1:n]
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
    n_stage = check_stages(x_all, u_all)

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
        r = view(x_all, 1:3, k)
        add_barrier_gradient!(view(dl.dx,1:3,k), model.params, r)
        radius = norm(r)
        w = barrier_weight(model.params,radius)
        for i in 1:3, j in 1:3
            normal = r[i]*r[j]/radius^2
            dl.dxx[i,j,k] = w*(normal/model.params.barrier_param - ((i==j)-normal)/radius)
        end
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
