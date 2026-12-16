using LinearAlgebra
using NamedTupleTools

export DoubleIntegrator

"""
DoubleIntegrator{K}(; kwargs...)

Constructor of the Struct `DoubleIntegrator{K}`.

# Keyword Arguments
- `cu`: Coefficient of stage cost (default value is 1.0).
- `cxf`: Coefficient of phase cost (defaults value is [1.0e1, 1.0e1]).
- `xf_target`: Target final state vectors (default value is [0.0, 0.0]).
- `a_mat`: Coefficient Matrix A (default value is [1.0 0.15; 0.0 1.0]).
- `b_mat`: Coefficient Matrix B (default value is [0; 0.25])
- `max_thrust`: Upper bound of control inputs (default value is 1.0).
- `eps`: Small value (default value is 1.0e-6)
"""
struct DoubleIntegrator{K} <: HDDPModel
    super_model::LQR
    num_stage_constraints::Integer
    num_phase_constraints::Integer
    params::K

    """
    Constructor of Double Integrator
    """
    function DoubleIntegrator(; kwargs...)
        # Merge keyword argments
        defaults = (;
            cu=1.0,
            cxf=[1.0e+1, 1.0e+1],
            xf_target=[0.0, 0.0],
            a_mat=[1.0 0.15; 0.0 1.0],
            b_mat=[0; 0.25],
            max_thrust=1.0,
            eps=1.0e-6
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        params.eps isa Real && !(params.eps isa Bool) && 0 < params.eps < Inf ||
            throw(ArgumentError("DoubleIntegrator requires positive smoothing"))

        # Number of stage and phase constraints
        _num_stage_constraints = 1
        _num_phase_constraints = 2

        return new{typeof(params)}(
            LQR(; params...),
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

""" 
Stage Cost Function of Double Integrator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Returns
- `l`: Stage cost values.
"""
function stage_cost_func(model::DoubleIntegrator, x_all, u_all, t_all, p)
    l = model.params.cu * sqrt.(u_all .^ 2 .+ model.params.eps)
    return l
end
stage_value(m::DoubleIntegrator, x, u, k, p) = m.params.cu * sqrt(u[1,k]^2 + m.params.eps)

"""
Derivatives of Stage Cost Function of Double Integrator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `dl`: Derivatives of stage cost (For output).

# Returns
- `dl`: Derivatives of stage cost (For output).
"""
function stage_cost_func_diff(model::DoubleIntegrator, x_all, u_all, t_all, p, dl)
    # Pre calculation
    u_norm = sqrt.(u_all .^ 2 .+ model.params.eps)

    # Derivatives of stage cost
    dl.dx .= 0.0
    dl.du[1, :] = model.params.cu * u_all ./ u_norm
    dl.dp .= 0.0
    dl.dxx .= 0.0
    dl.duu[1, 1, :] = model.params.cu * (model.params.eps ./ u_norm .^ 3)
    dl.dxu .= 0.0
    dl.dpp .= 0.0
    dl.dxp .= 0.0
    dl.dup .= 0.0

    return dl
end


phase_cost_func(model::DoubleIntegrator, xf, p) = phase_cost_func(model.super_model, xf, p)
phase_cost_func_diff(model::DoubleIntegrator, xf, p, dϕ) = phase_cost_func_diff(model.super_model, xf, p, dϕ)
dynamics_func(model::DoubleIntegrator, x_all, u_all, t_all, p) = dynamics_func(model.super_model, x_all, u_all, t_all, p)
dynamics_func_diff(model::DoubleIntegrator, x_all, u_all, t_all, p, df) = dynamics_func_diff(model.super_model, x_all, u_all, t_all, p, df)
stage_constraint_func(model::DoubleIntegrator, x_all, u_all, t_all, p) = stage_constraint_func(model.super_model, x_all, u_all, t_all, p)
stage_constraint_func_diff(model::DoubleIntegrator, x_all, u_all, t_all, p, dg) = stage_constraint_func_diff(model.super_model, x_all, u_all, t_all, p, dg)
phase_constraint_func(model::DoubleIntegrator, xf, p) = phase_constraint_func(model.super_model, xf, p)
phase_constraint_func_diff(model::DoubleIntegrator, xf, p, dψ) = phase_constraint_func_diff(model.super_model, xf, p, dψ)
