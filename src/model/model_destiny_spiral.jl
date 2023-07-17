using LinearAlgebra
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
            cxf=[1.0, 1.0],
            xf_target=+384748.0 / _lsf,
            μ=(398600.4354360959 / (_lsf^3 / _tsf^2)), # GM of the Earth, km3/s2
            Δν=2.0π / 100.0, # rad
            isp=3000.0 / _tsf, #= s =#
            max_thrust=3.6e-5 / (_msf * _lsf / _tsf^2), # kN = 36-40mN
            eps=1.0e-6
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        # Number of stage and phase constraints
        _num_stage_constraints = 1 # Low-thrust constraint
        _num_phase_constraints = 2 # Flyby Problem

        return new{typeof(params)}(
            TwoBodySundman(; params...),
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

stage_cost_func(model::DestinySpiral, x_all, u_all, t_all, p) = stage_cost_func(model.super_model, x_all, u_all, t_all, p)
stage_cost_func_diff(model::DestinySpiral, x_all, u_all, t_all, p, dl) = stage_cost_func_diff(model.super_model, x_all, u_all, t_all, p, dl)
stage_constraint_func(model::DestinySpiral, x_all, u_all, t_all, p) = stage_constraint_func(model.super_model, x_all, u_all, t_all, p)
stage_constraint_func_diff(model::DestinySpiral, x_all, u_all, t_all, p, dg) = stage_constraint_func_diff(model.super_model, x_all, u_all, t_all, p, dg)
dynamics_func(model::DestinySpiral, x_all, u_all, t_all, p) = dynamics_func(model.super_model, x_all, u_all, t_all, p)
dynamics_func_diff(model::DestinySpiral, x_all, u_all, t_all, p, df) = dynamics_func_diff(model.super_model, x_all, u_all, t_all, p, df)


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
    ψ = [norm(xf[1:3])^2 - model.params.xf_target[1]^2,
        xf[3]]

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
    ψ = [norm(xf[1:3])^2 - model.params.xf_target[1]^2,
        xf[3]]

    # First Order Derivatives
    dψ_dx = zeros(model.num_phase_constraints, 6)
    dψ_dx[1, 1:3] = 2.0 * xf[1:3]
    dψ_dx[2, 3] = 1.0
    # Second Order Derivatives
    dψ_dxx = zeros(1, 6, 6)
    dψ_dxx[1, 1:3, 1:3] = 2.0 * Matrix{Float64}(I, 3, 3)

    # Calculate Derivatives of the Phase Cost
    dϕ.dx .= 0.0
    dϕ.dxx .= 0.0
    dϕ.dx[1:6] = 2.0 * ψ' * diagm(model.params.cxf) * dψ_dx
    dϕ.dx[7] = -model.params.cmf
    dϕ.dxx[1:6, 1:6] = 2.0 * dψ_dx' * diagm(model.params.cxf) * dψ_dx + 2.0 * ψ[1] * model.params.cxf[1] * dψ_dxx[1, :, :]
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
function phase_constraint_func(model::DestinySpiral, xf, p)
    ψ = [norm(xf[1:3])^2 - model.params.xf_target[1]^2,
        xf[3]]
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
    # First Order Derivatives
    dψ.dx .= 0.0
    dψ.dx[1, 1:3] = 2.0 * xf[1:3]
    dψ.dx[2, 3] = 1.0
    # Second Order Derivatives
    dψ.dxx .= 0.0
    dψ.dxx[1, 1:3, 1:3] = 2.0 * Matrix{Float64}(I, 3, 3)
    return dψ
end