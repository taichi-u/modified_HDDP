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
- `u_ub`: Upper bound of control inputs (default value is 1.0).
- `eps`: Small value (default value is 1.0e-6)
"""
struct TwoBodySundman{K} <: HDDPModel
    super_model::TwoBodyProblem
    num_stage_constraints::Integer
    num_phase_constraints::Integer
    params::K

    """
    Constructor of Kepler Motion
    """
    function TwoBodySundman(; kwargs...)
        # Merge keyword argments
        _lsf = 1.0e8
        _tsf = 1.0e6
        _msf = 1.0
        defaults = (;
            lsf=_lsf,
            tsf=_tsf,
            msf=_msf,
            cu=0.2,
            cxf=[1.0e+1, 1.0e+1, 1.0e+1, 1.0e+2, 1.0e+2, 1.0e+2],
            xf_target=[-172682023.0/_lsf, 176959469.0/_lsf, 7948912.0/_lsf, -16.427384/(_lsf/_tsf), -14.860506/(_lsf/_tsf), 9.21486e-2/(_lsf/_tsf)],
            μ=(132712440041.9393/(_lsf^3/_tsf^2)), # GM of the Sun, km3/s2
            Δt=753386.4/_tsf, # sec where Δt = 8.72 days
            #tof=348.79*86400.0, # Time of flight
            isp = 2000.0/_tsf, #= s =#
            max_thrust=0.5e-3/(_msf*_lsf/_tsf^2), # kN
            eps=1.0e-6
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        # Number of stage and phase constraints
        _num_stage_constraints = 1 # Low-thrust constraint
        _num_phase_constraints = 6 # Rendezvous Problem

        return new{typeof(params)}(
            TwoBodyProblem(;params...),
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

stage_cost_func(model::TwoBodySundman, x_all, u_all, t_all, p) = stage_cost_func(model.super_model, x_all, u_all, t_all, p)
stage_cost_func_diff(model::TwoBodySundman, x_all, u_all, t_all, p, dl) = stage_cost_func_diff(model.super_model, x_all, u_all, t_all, p, dl)
phase_cost_func(model::TwoBodySundman, xf, p) = phase_cost_func(model.super_model, xf, p)
phase_cost_func_diff(model::TwoBodySundman, xf, p, dϕ) = phase_cost_func_diff(model.super_model, xf, p, dϕ)
stage_constraint_func(model::TwoBodySundman, x_all, u_all, t_all, p) = stage_constraint_func(model.super_model, x_all, u_all, t_all, p)
stage_constraint_func_diff(model::TwoBodySundman, x_all, u_all, t_all, p, dg) = stage_constraint_func_diff(model.super_model, x_all, u_all, t_all, p, dg)
phase_constraint_func(model::TwoBodySundman, xf, p) = phase_constraint_func(model.super_model, xf, p)
phase_constraint_func_diff(model::TwoBodySundman, xf, p, dψ) = phase_constraint_func_diff(model.super_model, xf, p, dψ)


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
    tspan = (0.0, model.params.Δt)

    # Propagate Two-Body Problem
    tbp = TwoBodyPropagator(y0, tspan, μ=model.params.μ, isp=model.params.isp, g0=9.8e-3/(model.params.lsf/model.params.tsf^2), need_stm=false)
    _, state_all = propagate(tbp)

    return state_all[1:7,end]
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

    for k in 1:n_stage
        # Number of stages
        x0 = vcat(vec(x_all[:, k]), vec(u_all[:, k]))
        tspan = (0.0, model.params.Δt) # TODO: t_allを使うようにしたい

        # Propagate Two-Body Problem
        tbp = TwoBodyPropagator(x0, tspan, μ=model.params.μ, isp=model.params.isp, g0=9.8e-3/(model.params.lsf/model.params.tsf^2), need_stm=true)
        _, state_all, Φ_all, Ψ_all = propagate(tbp)

        df.dx[:,:,k] = Φ_all[1:7, 1:7, end]
        df.du[:,:,k] = Φ_all[1:7, 8:10, end]
        df.dxx[:,:,:,k] = Ψ_all[1:7, 1:7, 1:7, end]
        df.dxu[:,:,:,k] = Ψ_all[1:7, 1:7, 8:10, end]
        df.duu[:,:,:,k] = Ψ_all[1:7, 8:10, 8:10, end]
    end

    df.dp .= 0.0
    df.dpp .= 0.0
    df.dxp .= 0.0
    df.dup .= 0.0

    return df
end