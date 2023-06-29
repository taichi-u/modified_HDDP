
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