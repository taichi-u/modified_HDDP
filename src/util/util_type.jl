
export Trajectory, CostConstraints, ControlPolicy, Differentials, PolicySnapshot

"""
One policy, including its operating point. The last dimension always indexes
physical intervals. With direction=:backward, interval k starts at node k+1
in the propagation order. Coordinates are native or (τ, τ*d) for :cone.
"""
struct PolicySnapshot
    α_all::Matrix{Float64}
    β_all::Array{Float64,3}
    γ_all::Array{Float64,3}
    x_ref::Matrix{Float64}
    u_ref::Matrix{Float64}
    λ_ref::Vector{Float64}
    Δλ::Vector{Float64}
    p::Vector{Float64}
    iteration::Int
    method::Symbol
    outcome::Symbol
    direction::Symbol
    coordinates::Symbol
    max_step::Float64
    saturated::Bool
    regularization::Float64
end


"""
Struct defines the variables on trajectory.

# Attributes
- `x_all`: State trajectory
- `u_all`: Control on trajectory
- `λ`: Lagrange multiplier
- `p`: Static parameters
- `policy`: Final policy snapshot, or nothing when unavailable or disabled
"""
mutable struct Trajectory
    x_all::Array{Float64,2}
    u_all::Array{Float64,2}
    λ::Array{Float64,1}
    p::Array{Float64,1}
    policy::Union{Nothing,PolicySnapshot}
    """
    Constructor of Trajectory.
    """
    function Trajectory(x_all, u_all, λ, p)
        new(x_all, u_all, λ, p, nothing)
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
struct ControlPolicy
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
