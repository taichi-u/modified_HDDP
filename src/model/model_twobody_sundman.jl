using LinearAlgebra
using NamedTupleTools
using .Dynamics

export TwobodySundman

"""
TwobodySundman{K}(; kwargs...)

Constructor of the Struct `TwobodySundman{K}`.

# Keyword Arguments
- `cu`: Coefficient of stage cost (default value is 1.0).
- `cxf`: Coefficient of phase cost (defaults value is [1.0e1, 1.0e1]).
- `xf_target`: Target final state vectors (default value is [0.0, 0.0]).
- `a_mat`: Coefficient Matrix A (default value is [1.0 0.15; 0.0 1.0]).
- `b_mat`: Coefficient Matrix B (default value is [0; 0.25])
- `u_ub`: Upper bound of control inputs (default value is 1.0).
- `eps`: Small value (default value is 1.0e-6)
"""
struct TwobodySundman{K} <: HDDPModel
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
    Constructor of Kepler Motion
    """
    function TwobodySundman(; kwargs...)
        # Merge keyword argments
        lsf = 1.0e8
        tsf = 1.0e6
        msf = 1.0
        defaults = (;
            lsf=lsf,
            tsf=tsf,
            cu=0.2,
            cxf=[1.0e+1, 1.0e+1, 1.0e+1, 1.0e+2, 1.0e+2, 1.0e+2],
            xf_target=[-172682023.0/lsf, 176959469.0/lsf, 7948912.0/lsf, -16.427384/(lsf/tsf), -14.860506/(lsf/tsf), 9.21486e-2/(lsf/tsf)],
            μ=(132712440041.9393/(lsf^3/tsf^2)), # GM of the Sun, km3/s2
            Δt=753386.4/tsf, # sec where Δt = 8.72 days
            #tof=348.79*86400.0, # Time of flight
            isp = 2000.0/tsf, #= s =#
            max_thrust=0.5e-3/(msf*lsf/tsf^2), # kN
            eps=1.0e-6
        )
        params = NamedTuple(merge_recursive(defaults, NamedTuple(kwargs)))

        # Number of stage and phase constraints
        _num_stage_constraints = 1 # Low-thrust constraint
        _num_phase_constraints = 6 # Rendezvous Problem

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
        function _stage_cost_func(x_all, u_all, t_all, p)
            l = params.cu * sqrt.(u_all[1,:].^2 .+ u_all[2,:].^2 .+ u_all[3,:].^2 .+ params.eps)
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
        function _stage_cost_func_diff(x_all, u_all, t_all, p, dl)
            # Pre calculation
            n_stage = size(u_all, 2)
            u_norm = sqrt.(u_all[1,:].^2 .+ u_all[2,:].^2 .+ u_all[3,:].^2 .+ params.eps)

            # Derivatives of stage cost
            for k in 1:n_stage
                dl.du[:,k] = params.cu * u_all[:,k] ./ u_norm[k]
                dl.duu[:,:,k] = (params.cu/u_norm[k]).* Matrix{Float64}(I,3,3) .- (params.cu/u_norm[k]^3) * (u_all[:,k]*u_all[:,k]')
            end

            dl.dx .= 0.0
            dl.dp .= 0.0
            dl.dxx .= 0.0
            dl.dxu .= 0.0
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
        function _phase_cost_func(xf, p)
            ϕ = params.cxf' * (xf[1:6] - params.xf_target) .^ 2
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
        function _phase_cost_func_diff(xf, p, dϕ)
            dϕ.dx .= 0.0
            dϕ.dxx .= 0.0
            dϕ.dx[1:6] = 2.0 * params.cxf .* (xf[1:6] - params.xf_target)
            dϕ.dxx[1:6,1:6] = 2.0 * diagm(params.cxf)
            return dϕ
        end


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
        function _dynamics_func(x_all, u_all, t_all, p)

            # Number of stages
            y0 = vcat(vec(x_all[:, 1]), vec(u_all[:, 1]))
            tspan = (0.0, params.Δt)

            # Propagate Two-Body Problem
            tbp = TwoBodyPropagator(y0, tspan, μ=params.μ, isp=params.isp, g0=9.8e-3/(lsf/tsf^2), need_stm=false)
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
        function _dynamics_func_diff(x_all, u_all, t_all, p, df) 

            n_stage = size(u_all, 2)

            for k in 1:n_stage
                # Number of stages
                x0 = vcat(vec(x_all[:, k]), vec(u_all[:, k]))
                tspan = (0.0, params.Δt) # TODO: t_allを使うようにしたい

                # Propagate Two-Body Problem
                tbp = TwoBodyPropagator(x0, tspan, μ=params.μ, isp=params.isp, g0=9.8e-3/(lsf/tsf^2), need_stm=true)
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


        """ 
        Stage Constraint Function of Kepler Motion

        # Arguments
        - `x_all`: All state vectors along trajectory.
        - `u_all`: All control vectors along trajectory.
        - `t_all`: All time along trajectory.
        - `p`: Static parameters.
        ```
        """
        function _stage_constraint_func(x_all, u_all, t_all, p)
            n_stage = size(u_all, 2)
            g_all = u_all[1,:].^2 .+ u_all[2,:].^2 .+ u_all[3,:].^2 .- params.max_thrust.^2
            return reshape(g_all,1,n_stage)
        end

        """
        Derivatives of Stage Constraint Function of Kepler Motion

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
            dg.du[_num_stage_constraints, :, :] = 2.0 * u_all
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
            ψ = xf[1:6] - params.xf_target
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
            dψ.dx[1:6,1:6] = Matrix{Float64}(I, 6, 6)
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