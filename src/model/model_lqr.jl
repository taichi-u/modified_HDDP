using LinearAlgebra
using NamedTupleTools

export LQR
"""
LQR{K}(; kwargs...)

Constructor of the Struct `LQR{K}`.

# Keyword Arguments
- `cu`: Coefficient of stage cost (default value is 1.0).
- `cxf`: Coefficient of phase cost (defaults value is [1.0e4, 1.0e4]).
- `xf_target`: Target final state vectors (default value is [0.0, 0.0]).
- `a_mat`: Coefficient Matrix A (default value is [1.0 0.15; 0.0 1.0]).
- `b_mat`: Coefficient Matrix B (default value is [0; 0.25])
- `max_thrust`: Upper bound of control inputs (default value is 100.0).
"""
struct LQR{K} <: HDDPModel
    num_stage_constraints::Integer
    num_phase_constraints::Integer
    params::K

    """
    Constructor of LQR
    """
    function LQR(; kwargs...)

        # Merge keyword argments
        defaults = (;
            cu=1.0,
            cxf=[1.0e+4, 1.0e+4],
            xf_target=[0.0, 0.0],
            a_mat=[1.0 0.15; 0.0 1.0],
            b_mat=[0; 0.25],
            max_thrust=100.0
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        check_thrust_limit(params.max_thrust)

        # Number of stage and phase constraints
        _num_stage_constraints = 1
        _num_phase_constraints = 2

        return new{typeof(params)}(
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end

""" 
Stage Cost Function of Linear-Quadratic Regulator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Returns
- `l`: Stage cost values.
"""
function stage_cost_func(model::LQR, x_all, u_all, t_all, p)
    l = model.params.cu * u_all .^ 2
    return l
end
stage_value(m::LQR, x, u, k, p) = m.params.cu * u[1,k]^2

"""
Derivatives of Stage Cost Function of Linear-Quadratic Regulator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `dl`: Derivatives of stage cost (For output).

# Returns
- `dl`: Derivatives of stage cost (For output).
"""
function stage_cost_func_diff(model::LQR, x_all, u_all, t_all, p, dl)

    # Derivatives of stage cost
    dl.dx .= 0.0
    dl.du[1, :] = 2.0 * model.params.cu * u_all
    dl.dp .= 0.0
    dl.dxx .= 0.0
    dl.duu[1, 1, :] .= 2.0 * model.params.cu
    dl.dxu .= 0.0
    dl.dpp .= 0.0
    dl.dxp .= 0.0
    dl.dup .= 0.0

    return dl
end

"""
Phase Cost Function of Linear-Quadratic Regulator Problem

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Returns
- `ϕ`: Phase cost values.
"""
function phase_cost_func(model::LQR, xf, p)
    ϕ = model.params.cxf' * (xf - model.params.xf_target) .^ 2
    return ϕ
end

"""
Derivatives of Phase Cost Function of Linear-Quadratic Regulator Problem

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.
- `dϕ`: Derivatives of phase cost (For output).

# Returns
- `dϕ`: Derivatives of phase cost (For output).
"""
function phase_cost_func_diff(model::LQR, xf, p, dϕ)
    dϕ.dx[:] = 2.0 * model.params.cxf .* (xf - model.params.xf_target)
    dϕ.dxx[:, :] = 2.0 * diagm(model.params.cxf)
    return dϕ
end


"""
Dynamics Function of Linear-Quadratic Regulator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Returns
- `x_next_all`: All next state vectors along trajectory.
"""
function dynamics_func(model::LQR, x::AbstractMatrix, u::AbstractMatrix, t, p)
    n=size(u,2)
    n>0 && size(u,1)==1 && size(x,1)==2 && size(x,2) in (n,n+1) ||
        throw(DimensionMismatch("expected two states, one control and N or N+1 state columns"))
    return model.params.a_mat * view(x,:,1:n) + vec(model.params.b_mat) * u
end

function dynamics_func(model::LQR, x::AbstractVector, u::AbstractVector, t, p)
    length(x)==2 && length(u)==1 || throw(DimensionMismatch("expected two states and one scalar control"))
    return model.params.a_mat * x + vec(model.params.b_mat) * u[1]
end

"""
Derivatives of Dynamics Function of Linear-Quadratic Regulator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `df`: Derivatives of dynamics (For output).

# Returns
- `df`: Derivatives of dynamics (For output).
"""
function dynamics_func_diff(model::LQR, x_all, u_all, t_all, p, df)

    df.dx .= model.params.a_mat
    df.du .= vec(model.params.b_mat)
    df.dp .= 0.0
    df.dxx .= 0.0
    df.duu .= 0.0
    df.dxu .= 0.0
    df.dpp .= 0.0
    df.dxp .= 0.0
    df.dup .= 0.0

    return df
end

""" 
Stage Constraint Function of Linear-Quadratic Regulator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

The bound is on absolute input, so the constraint is u^2 - max_thrust^2 <= 0.
"""
function stage_constraint_func(model::LQR, x_all, u_all, t_all, p)
    g_all = u_all .^ 2 .- model.params.max_thrust^2
    return g_all
end

"""
Derivatives of Stage Constraint Function of Linear-Quadratic Regulator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.
- `dg`: Derivatives of stage constraint (For output).

# Returns
- `dg`: Derivatives of stage constraint (For output).
"""
function stage_constraint_func_diff(model::LQR, x_all, u_all, t_all, p, dg)
    dg.dx .= 0.0
    dg.du .= 0.0
    dg.du[model.num_stage_constraints, 1, :] = 2.0 * u_all
    dg.dp .= 0.0
    return dg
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
function phase_constraint_func(model::LQR, xf, p)
    ψ = xf - model.params.xf_target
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
function phase_constraint_func_diff(model::LQR, xf, p, dψ)
    dψ.dx .= 0.0
    dψ.dx[1:model.num_phase_constraints, 1:2] = Matrix{Float64}(I, model.num_phase_constraints, 2)
    dψ.dxx .= 0.0
    return dψ
end
