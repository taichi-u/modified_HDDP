using LinearAlgebra
using NamedTupleTools
using .Dynamics

export TwoBodySundman

"""
TwoBodySundman{K}(; kwargs...)

Constructor of the Struct `TwoBodySundman{K}`.

# Keyword Arguments
- `cu`: Coefficient of stage cost (default value is 1.0).
- `cxf`: Coefficient of phase cost (defaults value is [1.0e1, 1.0e1]).
- `xf_target`: Target final state vectors (default value is [0.0, 0.0]).
- `a_mat`: Coefficient Matrix A (default value is [1.0 0.15; 0.0 1.0]).
- `b_mat`: Coefficient Matrix B (default value is [0; 0.25])
- `max_thrust`: Upper bound of control inputs (default value is 1.0).
- `eps`: Small value (default value is 1.0e-6)
"""
struct TwoBodySundman{K} <: HDDPModel
    super_model::TwoBodyProblem
    num_stage_constraints::Integer
    num_phase_constraints::Integer
    params::K

    """
    Constructor of TwoBodySundman
    """
    function TwoBodySundman(; kwargs...)
        # Merge keyword argments
        _lsf = 1.0e5
        _tsf = 1.0e5
        _msf = 1.0e3
        defaults = (;
            lsf=_lsf,
            tsf=_tsf,
            msf=_msf,
            cmf=1.0,
            cxf=[1.0, 1.0, 1.0, 1.0, 1.0],
            xf_target=[+42165.0 / _lsf, 3.0746297994327265 / (_lsf / _tsf)],
            μ=(398600.4354360959 / (_lsf^3 / _tsf^2)), # GM of the Earth, km3/s2
            Δν=2.0π / 100.0, # rad
            isp=2000.0 / _tsf, #= s =#
            max_thrust=3.5e-3 / (_msf * _lsf / _tsf^2), # kN 3.5e-3/(_msf*_lsf/_tsf^2), # kN
            eps=1.0e-6
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        # Number of stage and phase constraints
        _num_stage_constraints = 1 # Low-thrust constraint
        _num_phase_constraints = 5 # Rendezvous Problem

        return new{typeof(params)}(
            TwoBodyProblem(; params...),
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

stage_cost_func(model::TwoBodySundman, x_all, u_all, t_all, p) = stage_cost_func(model.super_model, x_all, u_all, t_all, p)
stage_cost_func_diff(model::TwoBodySundman, x_all, u_all, t_all, p, dl) = stage_cost_func_diff(model.super_model, x_all, u_all, t_all, p, dl)
stage_constraint_func(model::TwoBodySundman, x_all, u_all, t_all, p) = stage_constraint_func(model.super_model, x_all, u_all, t_all, p)
stage_constraint_func_diff(model::TwoBodySundman, x_all, u_all, t_all, p, dg) = stage_constraint_func_diff(model.super_model, x_all, u_all, t_all, p, dg)

"""
Dynamics Function of Kepler Motion

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Returns
- `x_next_all`: All next state vectors along trajectory.
"""
function dynamics_func(model::TwoBodySundman, x_all, u_all, t_all, p)

    # Number of stages
    y0 = vcat(vec(x_all[:, 1]), vec(u_all[:, 1]))
    νspan = (0.0, model.params.Δν)

    # Propagate Two-Body Problem
    tbp = TwoBodySundmanPropagator(y0, νspan, μ=model.params.μ, isp=model.params.isp, g0=9.8e-3 / (model.params.lsf / model.params.tsf^2), need_stm=false)
    _, state_all = propagate(tbp)

    return state_all[1:7, end]
end

"""
Derivatives of Dynamics Function of Kepler Motion

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `df`: Derivatives of dynamics (For output).

# Returns
- `df`: Derivatives of dynamics (For output).
"""
function dynamics_func_diff(model::TwoBodySundman, x_all, u_all, t_all, p, df)

    n_stage = size(u_all, 2)

    Threads.@threads for k in 1:n_stage
        # Number of stages
        x0 = vcat(vec(x_all[:, k]), vec(u_all[:, k]))
        νspan = (0.0, model.params.Δν) # TODO: t_allを使うようにしたい

        # Propagate Two-Body Problem
        tbp = TwoBodySundmanPropagator(x0, νspan, μ=model.params.μ, isp=model.params.isp, g0=9.8e-3 / (model.params.lsf / model.params.tsf^2), need_stm=true)
        _, state_all, Φ_all, Ψ_all = propagate(tbp)

        df.dx[:, :, k] = Φ_all[1:7, 1:7, end]
        df.du[:, :, k] = Φ_all[1:7, 8:10, end]
        df.dxx[:, :, :, k] = Ψ_all[1:7, 1:7, 1:7, end]
        df.dxu[:, :, :, k] = Ψ_all[1:7, 1:7, 8:10, end]
        df.duu[:, :, :, k] = Ψ_all[1:7, 8:10, 8:10, end]
    end

    df.dp .= 0.0
    df.dpp .= 0.0
    df.dxp .= 0.0
    df.dup .= 0.0

    return df
end

"""
Phase Cost Function of Two Body Problem with Sundman Transformation

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Returns
- `ϕ`: Phase cost values.
"""
function phase_cost_func(model::TwoBodySundman, xf, p)
    ψ = [norm(xf[1:3])^2 - model.params.xf_target[1]^2,
        norm(xf[4:6])^2 - model.params.xf_target[2]^2,
        dot(xf[1:3], xf[4:6]),
        xf[3],
        xf[6]]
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
function phase_cost_func_diff(model::TwoBodySundman, xf, p, dϕ)
    ψ = [norm(xf[1:3])^2 - model.params.xf_target[1]^2,
        norm(xf[4:6])^2 - model.params.xf_target[2]^2,
        dot(xf[1:3], xf[4:6]),
        xf[3],
        xf[6]]

    # First Order Derivatives
    dψ_dx = zeros(model.num_phase_constraints, 6)
    dψ_dx[1, 1:3] = 2.0 * xf[1:3]
    dψ_dx[2, 4:6] = 2.0 * xf[4:6]
    dψ_dx[3, 1:3] = xf[4:6]
    dψ_dx[3, 4:6] = xf[1:3]
    dψ_dx[4, 3] = 1.0
    dψ_dx[5, 6] = 1.0
    # Second Order Derivatives
    dψ_dxx = zeros(3, 6, 6)
    dψ_dxx[1, 1:3, 1:3] = 2.0 * Matrix{Float64}(I, 3, 3)
    dψ_dxx[2, 4:6, 4:6] = 2.0 * Matrix{Float64}(I, 3, 3)
    dψ_dxx[3, 1:3, 4:6] = Matrix{Float64}(I, 3, 3)
    dψ_dxx[3, 4:6, 1:3] = Matrix{Float64}(I, 3, 3)

    # Calculate Derivatives of the Phase Cost
    dϕ.dx .= 0.0
    dϕ.dxx .= 0.0
    dϕ.dx[1:6] = 2.0 * ψ' * diagm(model.params.cxf) * dψ_dx
    dϕ.dx[7] = -model.params.cmf
    dϕ.dxx[1:6, 1:6] = 2.0 * dψ_dx' * diagm(model.params.cxf) * dψ_dx + 2.0 * ψ[1] * model.params.cxf[1] * dψ_dxx[1, :, :] + 2.0 * ψ[2] * model.params.cxf[2] * dψ_dxx[2, :, :] + 2.0 * ψ[3] * model.params.cxf[3] * dψ_dxx[3, :, :]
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
function phase_constraint_func(model::TwoBodySundman, xf, p)
    ψ = [norm(xf[1:3])^2 - model.params.xf_target[1]^2,
        norm(xf[4:6])^2 - model.params.xf_target[2]^2,
        dot(xf[1:3], xf[4:6]),
        xf[3],
        xf[6]]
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
function phase_constraint_func_diff(model::TwoBodySundman, xf, p, dψ)
    # First Order Derivatives
    dψ.dx .= 0.0
    dψ.dx[1, 1:3] = 2.0 * xf[1:3]
    dψ.dx[2, 4:6] = 2.0 * xf[4:6]
    dψ.dx[3, 1:3] = xf[4:6]
    dψ.dx[3, 4:6] = xf[1:3]
    dψ.dx[4, 3] = 1.0
    dψ.dx[5, 6] = 1.0
    # Second Order Derivatives
    dψ.dxx .= 0.0
    dψ.dxx[1, 1:3, 1:3] = 2.0 * Matrix{Float64}(I, 3, 3)
    dψ.dxx[2, 4:6, 4:6] = 2.0 * Matrix{Float64}(I, 3, 3)
    dψ.dxx[3, 1:3, 4:6] = Matrix{Float64}(I, 3, 3)
    dψ.dxx[3, 4:6, 1:3] = Matrix{Float64}(I, 3, 3)
    return dψ
end