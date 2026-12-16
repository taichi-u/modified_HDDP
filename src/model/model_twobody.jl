using LinearAlgebra
using NamedTupleTools
using .Dynamics

export TwoBodyProblem

"""
    TwoBodyProblem(; control_formulation="cartesian", kwargs...)

Use three Cartesian thrust components with positive `dm_eps`, or
`"magnitude_relaxed_direction"` for four dimensionless controls and zero
coast mass consumption. `max_thrust` is scaled force, `g0` is in km/s²,
and `isp` is scaled time. Δt is the scaled duration. Choose propagation
`:continuous_thrust` (default), `:impulse_kepler` or `:sundman` at fixed time nodes.
"""
struct TwoBodyProblem{K} <: HDDPModel
    num_stage_constraints::Integer
    num_phase_constraints::Integer
    params::K

    """
    Constructor of TwoBodyProblem
    """
    function TwoBodyProblem(; dynamics = nothing, kwargs...)
        # Accept the [dynamics] table from load_config_from_toml or a direct keyword.
        # 補足ファイルの設定と個別指定が食い違う場合は伝播前に検出する。
        mode = isnothing(dynamics) ? :continuous_thrust : dynamics_settings(dynamics).propagation
        if haskey(kwargs, :propagation)
            requested = propagation_name(kwargs[:propagation])
            isnothing(dynamics) || requested == mode || throw(ArgumentError("conflicting propagation settings"))
            mode = requested
        end
        _lsf = 1.0e8
        _tsf = 1.0e6
        _msf = 1.0
        defaults = (;
            lsf=_lsf,
            tsf=_tsf,
            msf=_msf,
            cmf=0.05,
            cxf=[1.0e1, 1.0e1, 1.0e1, 1.0e2, 1.0e2, 1.0e2],
            xf_target=[-172682023.0 / _lsf, 176959469.0 / _lsf, 7948912.0 / _lsf, -16.427384 / (_lsf / _tsf), -14.860506 / (_lsf / _tsf), 9.21486e-2 / (_lsf / _tsf)],
            μ=(132712440041.9393 / (_lsf^3 / _tsf^2)), # GM of the Sun, km3/s2
            Δt=753386.4 / _tsf, # sec where Δt = 8.72 days
            #tof=348.79*86400.0, # Time of flight
            isp=2000.0 / _tsf, #= s =#
            max_thrust=0.5e-3 / (_msf * _lsf / _tsf^2), # kN
            eps=1.0e-6, g0=9.8e-3, dm_eps=1.0e-6,
            control_formulation=Dynamics.CARTESIAN,
            propagation=mode,
        )
        params = low_thrust_parameters(merge_recursive(defaults, NamedTuple(kwargs)))
        mode == :impulse_kepler && params.μ <= 0 && throw(ArgumentError("impulse_kepler needs positive GM"))
        params = merge(params, (; propagation = mode))

        # Number of stage and phase constraints
        _num_stage_constraints = params.control_formulation == Dynamics.RELAXED ? 3 : 1
        _num_phase_constraints = 6 # Rendezvous Problem

        return new{typeof(params)}(
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

function low_thrust_parameters(params)
    for key in (:lsf, :tsf, :msf, :Δt, :Δν, :barrier_param)
        hasproperty(params, key) || continue
        value = getproperty(params, key)
        value isa Real && !(value isa Bool) && isfinite(value) && value > 0 ||
            throw(ArgumentError("$key must be finite and positive"))
    end
    params.μ isa Real && !(params.μ isa Bool) && isfinite(params.μ) && params.μ >= 0 ||
        throw(ArgumentError("μ must be finite and nonnegative"))
    check_thrust_limit(params.max_thrust)
    form, dm_eps = Dynamics.thrust_parameters(params.control_formulation, params.max_thrust,
                                              params.dm_eps, params.g0, params.isp)
    return merge(params, (; control_formulation=form, dm_eps))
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
function stage_cost_func(model::TwoBodyProblem, x_all, u_all, t_all, p)
    l = 0.0 .* u_all[1, :]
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
function stage_cost_func_diff(model::TwoBodyProblem, x_all, u_all, t_all, p, dl)
    dl.dx .= 0.0
    dl.du .= 0.0
    dl.dp .= 0.0
    dl.dxx .= 0.0
    dl.dxu .= 0.0
    dl.duu .= 0.0
    dl.dpp .= 0.0
    dl.dxp .= 0.0
    dl.dup .= 0.0

    return dl
end

"""
Phase Cost Function of Kepler Motion

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Returns
- `ϕ`: Phase cost values.
"""
function phase_cost_func(model::TwoBodyProblem, xf, p)
    ϕ = -model.params.cmf * xf[7] + model.params.cxf' * (xf[1:6] - model.params.xf_target) .^ 2
    return ϕ
end

"""
Derivatives of Phase Cost Function of Kepler Motion

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.
- `dϕ`: Derivatives of phase cost (For output).

# Returns
- `dϕ`: Derivatives of phase cost (For output).
"""
function phase_cost_func_diff(model::TwoBodyProblem, xf, p, dϕ)
    dϕ.dx .= 0.0
    dϕ.dxx .= 0.0
    dϕ.dx[1:6] = 2.0 * model.params.cxf .* (xf[1:6] - model.params.xf_target)
    dϕ.dx[7] = -model.params.cmf
    dϕ.dxx[1:6, 1:6] = 2.0 * diagm(model.params.cxf)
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
function phase_constraint_func(model::TwoBodyProblem, xf, p)
    ψ = xf[1:6] - model.params.xf_target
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
function phase_constraint_func_diff(model::TwoBodyProblem, xf, p, dψ)
    dψ.dx .= 0.0
    dψ.dx[1:6, 1:6] = Matrix{Float64}(I, 6, 6)
    dψ.dxx .= 0.0
    return dψ
end
