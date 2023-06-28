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
- `u_ub`: Upper bound of control inputs (default value is 1.0).
- `eps`: Small value (default value is 1.0e-6)
"""
struct DoubleIntegrator{K} <: HDDPModel
    stage_cost_func::Function
    stage_cost_func_diff::Function
    phase_cost_func::Function
    phase_cost_func_diff::Function
    dynamics_func::Function
    dynamics_func_diff::Function
    stage_constraint_func::Function
    stage_constraint_func_diff::Function
    phase_constraint_func::Function
    phase_constraint_func_diff::Function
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
            u_ub=1.0,
            eps=1.0e-6
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        # Number of stage and phase constraints
        _num_stage_constraints = 1
        _num_phase_constraints = 2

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
        function _stage_cost_func(x_all, u_all, t_all, p)
            l = params.cu * sqrt.(u_all .^ 2 .+ params.eps)
            return l
        end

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
        function _stage_cost_func_diff(x_all, u_all, t_all, p, dl)
            # Pre calculation
            u_norm = sqrt.(u_all .^ 2 .+ params.eps)

            # Derivatives of stage cost
            dl.dx .= 0.0
            dl.du = params.cu * u_all ./ u_norm
            dl.dp .= 0.0
            dl.dxx .= 0.0
            dl.duu[1, 1, :] = params.cu * (params.eps ./ u_norm .^ 3)
            dl.dxu .= 0.0
            dl.dpp .= 0.0
            dl.dxp .= 0.0
            dl.dup .= 0.0

            return dl
        end


        """
        Phase Cost Function of Double Integrator Problem

        # Arguments
        - `xf`: Final state vectors on trajectory.
        - `p`: Static parameters.

        # Returns
        - `ϕ`: Phase cost values.
        """
        function _phase_cost_func(xf, p)
            ϕ = params.cxf' * (xf - params.xf_target) .^ 2
            return ϕ
        end

        """
        Derivatives of Phase Cost Function of Double Integrator Problem

        # Arguments
        - `xf`: Final state vectors on trajectory.
        - `p`: Static parameters.
        - `dϕ`: Derivatives of phase cost (For output).

        # Returns
        - `dϕ`: Derivatives of phase cost (For output).
        """
        function _phase_cost_func_diff(xf, p, dϕ)
            dϕ.dx = 2.0 * params.cxf .* (xf - params.xf_target)
            dϕ.dxx = 2.0 * diagm(params.cxf)
            return dϕ
        end


        """
        Dynamics Function of Double Integrator Problem

        # Arguments
        - `x_all`: All state vectors along trajectory.
        - `u_all`: All control vectors along trajectory.
        - `t_all`: All time along trajectory.
        - `p`: Static parameters.

        # Returns
        - `x_next_all`: All next state vectors along trajectory.
        """
        function _dynamics_func(x_all::Array{Float64,2}, u_all::Array{Float64,2}, t_all, p)

            x_next_all = params.a_mat * x_all + params.b_mat * u_all

            return x_next_all
        end

        function _dynamics_func(x::Array{Float64,1}, u::Array{Float64,1}, t, p)

            x_next = params.a_mat * x + params.b_mat * u[1] # TODO: 1次元にのみ対応している状態

            return x_next
        end

        """
        Derivatives of Dynamics Function of Double Integrator Problem

        # Arguments
        - `x_all`: All state vectors along trajectory.
        - `u_all`: All control vectors along trajectory.
        - `t_all`: All time along trajectory.
        - `p`: Static parameters.
        - `df`: Derivatives of dynamics (For output).

        # Returns
        - `df`: Derivatives of dynamics (For output).
        """
        function _dynamics_func_diff(x_all, u_all, t_all, p, df)

            n_stage = size(x_all, 2)

            df.dx = repeat(params.a_mat, outer=(1, 1, n_stage))
            df.du = repeat(params.b_mat, outer=(1, 1, n_stage))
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
        Stage Constraint Function of Double Integrator Problem

        # Arguments
        - `x_all`: All state vectors along trajectory.
        - `u_all`: All control vectors along trajectory.
        - `t_all`: All time along trajectory.
        - `p`: Static parameters.

        # Example
        ```
        > x_all = [-2.0 0.0 
        >          -2.0 0.03333
        >          -1.98889 0.06666]
        > u_all = [1.0,1.0,0.0]
        > stage_constraint_func_lqr(x_all, u_all, NaN)
        ([0.0, 0.0, -1.0], [0.0 0.0; 0.0 0.0; 0.0 0.0], [2.0, 2.0, 0.0])
        ```
        """
        function _stage_constraint_func(x_all, u_all, t_all, p)
            g_all = u_all .^ 2 .- params.u_ub
            return g_all
        end

        """
        Derivatives of Stage Constraint Function of Double Integrator Problem

        # Arguments
        - `x_all`: All state vectors along trajectory.
        - `u_all`: All control vectors along trajectory.
        - `t_all`: All time along trajectory.
        - `p`: Static parameters.
        - `dg`: Derivatives of stage constraint (For output).

        # Returns
        - `dg`: Derivatives of stage constraint (For output).
        """
        function _stage_constraint_func_diff(x_all, u_all, t_all, p, dg)
            dg.dx .= 0.0
            dg.du .= 0.0
            dg.du[_num_stage_constraints, 1, :] = 2.0 * u_all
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
        function _phase_constraint_func(xf, p)
            ψ = xf - params.xf_target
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
        function _phase_constraint_func_diff(xf, p, dψ)
            dψ.dx .= 0.0
            dψ.dx[1:_num_phase_constraints, 1:2] = Matrix{Float64}(I, _num_phase_constraints, 2)
            dψ.dxx .= 0.0
            return dψ
        end

        return new{typeof(params)}(
            _stage_cost_func,
            _stage_cost_func_diff,
            _phase_cost_func,
            _phase_cost_func_diff,
            _dynamics_func,
            _dynamics_func_diff,
            _stage_constraint_func,
            _stage_constraint_func_diff,
            _phase_constraint_func,
            _phase_constraint_func_diff,
            _num_stage_constraints,
            _num_phase_constraints,
            params)
    end
end