
export Trajectory, CostConstraints, ControlPolicy, Differentials, PolicySnapshot

"""
One policy, including its operating point. The last dimension always indexes
physical intervals. With direction=:backward, interval k starts at node k+1
in the propagation order. Coordinates are native or (τ, τ*d) for :cone.
"""
struct PolicySnapshot
    # δu = α + βδx + γδλ — model or cone coordinates / モデル座標または円錐座標
    # α (nu × N), β (nu × nx × N), γ (nu × nc × N) — N intervals / N 区間
    α_all::Matrix{Float64}
    β_all::Array{Float64, 3}
    γ_all::Array{Float64, 3}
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
- `termination_reason`, `failure_reason`: why the run stopped and optional failure detail
- `quality`, `second_order`, `optimality`: independent checks on the returned point
"""
mutable struct Trajectory
    # Model units / モデル単位。N intervals / N 区間、N + 1 nodes / N + 1 節点
    # x_all (nx × (N + 1)), u_all (nu × N), λ (nc), p (np)
    x_all::Array{Float64, 2}
    u_all::Array{Float64, 2}
    λ::Array{Float64, 1}
    p::Array{Float64, 1}
    policy::Union{Nothing, PolicySnapshot}
    method::Symbol # Optimization engine / 実行したソルバー
    status::Symbol
    termination_reason::Symbol
    failure_reason::Symbol
    quality::Symbol
    second_order::Symbol
    criteria::Union{Nothing, NamedTuple}
    quality_tolerances::Union{Nothing, NamedTuple}
    optimality::Union{Nothing, NamedTuple}
    """
    Constructor of Trajectory.
    """
    function Trajectory(x_all, u_all, λ, p)
        new(x_all, u_all, λ, p, nothing, :not_run, :not_run, :not_run, :none, :unknown, :not_checked,
            nothing, nothing, nothing)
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
    l_cost_all::Array{Float64, 1}
    ϕ_cost::Float64
    ψ_constr::Array{Float64, 1}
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
- `α_all`: Feedforward / フィードフォワード
- `β_all`: State feedback / 状態フィードバック
- `γ_all`: Multiplier feedback / 乗数フィードバック
"""
struct ControlPolicy
    α_all::Array{Float64, 2}
    β_all::Array{Float64, 3}
    γ_all::Array{Float64, 3}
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
- `dg`: Differentiation of the stage constraint function g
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

# x: nx × (N+1), u: nu × N in physical time order / モデル単位、物理時刻順
# w: local static parameters, λ: outgoing multipliers / 自相の静的変数、出口の等式乗数
struct PhasePoint
    x::Matrix{Float64}
    u::Matrix{Float64}
    w::Vector{Float64}
    λ::Vector{Float64}
end
phase_order(p) = p.direction == :forward ? axes(p.u, 2) : reverse(axes(p.u, 2))
inlet(p, k) = p.direction == :forward ? k : k + 1
outlet(p, k) = p.direction == :forward ? k + 1 : k
phase_start(p, z) = z.x[:, inlet(p, first(phase_order(p)))]
phase_end(p, z) = z.x[:, outlet(p, last(phase_order(p)))]

# Carry w₁ exactly across phases for the M → 1 term of Eq. (1).
# 最終境界が初相に依存する場合に備え、w₁ の感度を後続相で保持する。
carried(points, i) = i == 1 ? Float64[] : points[1].w
phase_variables(points, i) = [points[i].w; carried(points, i)]
nxwl(z, r) = (size(z.x, 1), length(z.w) + length(r), length(z.λ))
