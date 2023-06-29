
export HDDPResults

"""
Struct of HDDP results.

# Attributes
- `x_all`: State trajectory
- `u_all`: Control on trajectory
- `λ`: Lagrange multiplier
- `p`: Static parameters
- `l_cost_all`: Cost on trajectory
- `ϕ_cost`: Phase cost
- `ψ_constr`: Phase constraint
- `α_all`: Open loop control policy
- `β_all`: Linear closed loop control policy with respect to the state
- `γ_all`: Closed loop control policy with respect to phase constraints
"""
mutable struct HDDPResults
    x_all::Array{Float64,2}
    u_all::Array{Float64,2}
    λ::Array{Float64,1}
    p::Array{Float64,1}
    l_cost_all::Array{Float64,1}
    ϕ_cost::Float64
    ψ_constr::Array{Float64,1}
    α_all::Array{Float64,2}
    β_all::Array{Float64,3}
    γ_all::Array{Float64,3}

    """
    Constructor of HDDPResults.
    """
    function HDDPResults(x_all, u_all, λ, p, l_cost_all, ϕ_cost, ψ_constr, α_all, β_all, γ_all)
        new(x_all, u_all, λ, p, l_cost_all, ϕ_cost, ψ_constr, α_all, β_all, γ_all)
    end
end

"""
Struct defines the variables on trajectory.

# Attributes
- `x_all`: State trajectory
- `u_all`: Control on trajectory
- `λ`: Lagrange multiplier
- `p`: Static parameters
"""
mutable struct Trajectory
    x_all::Array{Float64,2}
    u_all::Array{Float64,2}
    λ::Array{Float64,1}
    p::Array{Float64,1}
    """
    Constructor of Trajectory.
    """
    function Trajectory(x_all, u_all, λ, p)
        new(x_all, u_all, λ, p)
    end
end

"""
Struct defines the cost and constraints value.

# Attributes
- `l_cost_all`: Cost on trajectory
- `ϕ_cost`: Phase cost
- `ψ_constr`: Phase constraint
"""
mutable struct CostConstraints
    l_cost_all::Array{Float64,1}
    ϕ_cost::Float64
    ψ_constr::Array{Float64,1}
    """
    Constructor of CostConstraints.
    """
    function CostConstraints(l_cost_all, ϕ_cost, ψ_constr)
        new(l_cost_all, ϕ_cost, ψ_constr)
    end
end

"""
Struct defines the update control policy

# Attributes
- `α_all`: Open loop control policy
- `β_all`: Linear closed loop control policy with respect to the state
- `γ_all`: Closed loop control policy with respect to phase constraints
"""
mutable struct ControlPolicy
    α_all::Array{Float64,2}
    β_all::Array{Float64,3}
    γ_all::Array{Float64,3}
    """
    Constructor of ControlPolicy.
    """
    function ControlPolicy(α_all, β_all, γ_all)
        new(α_all, β_all, γ_all)
    end
end

"""
Struct defines the difference of the variables on trajectory.

# Attributes
- `Δx_all`: Difference of state trajectory
- `Δλ`: Difference of Lagrange multiplier
- `Δp`: Difference of static parameters
"""
mutable struct DiffTrajectory
    Δx_all::Array{Float64,2}
    #Δu_all::Array{Float64,2}
    Δλ::Array{Float64,1}
    Δp::Array{Float64,1}
    """
    Constructor of DiffTrajectory.
    """
    function DiffTrajectory(Δx_all, Δλ, Δp)
        new(Δx_all, Δλ, Δp)
    end
end

"""
Struct defines the differentials of the dynamics, cost, and constraints.

# Attributes
- `df`: Differentiation of the dynamics
- `dl`: Differentiation of the stage cost function L
- `dϕ`: Differentiation of the phase cost function ϕ
- `dg`: Differentiation of the stage constraint function V
- `dψ`: Differentiation of the phase constraint function ψ
"""
mutable struct Differentials
    df::DiffFxup
    dl::DiffLxup
    dϕ::Diffϕx
    dg::DiffGxup
    dψ::Diffψx
    """
    Constructor of Differentials.
    """
    function Differentials(df, dl, dϕ, dg, dψ)
        new(df, dl, dϕ, dg, dψ)
    end
end