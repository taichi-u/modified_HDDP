export HDDPPhase, RecursiveHDDP, replay_policy

"""
    HDDPPhase(u; initial, dynamics, w=[], λ=[], stage_cost, inequalities,
              phase_cost, equalities, u_lower, u_upper, w_lower, w_upper,
              u_scale, w_scale, λ_scale, direction=:forward)

One phase of Eqs. (1)–(6). Supply Γ(w), F(x,u,w,k), L(x,u,w,k),
g(x,u,w,k) ≤ 0, ϕ(x_end,w,x_next,w_next), ψ(x_end,w,x_next,w_next) = 0.
The last boundary sees the first entrance. Callbacks must support ForwardDiff.
Controls are nu × N in chronological order. For :backward the callback F must
implement the inverse/signed transition, and Γ is the late-time state.
Bounds and scales are vectors. Control bounds may also be nu × N. Use an empty w
for fixed parameters. λ has one entry per outgoing equality.
"""
struct HDDPPhase
    u::Matrix{Float64}
    w::Vector{Float64}
    λ::Vector{Float64}
    initial::Function
    dynamics::Function
    stage_cost::Function
    inequalities::Function
    phase_cost::Function
    equalities::Function
    u_lower::Matrix{Float64}
    u_upper::Matrix{Float64}
    w_lower::Vector{Float64}
    w_upper::Vector{Float64}
    u_scale::Vector{Float64}
    w_scale::Vector{Float64}
    λ_scale::Vector{Float64}
    direction::Symbol
end

function HDDPPhase(u::AbstractMatrix; initial, dynamics, w = Float64[], λ = Float64[],
                   stage_cost = (x, u, w, k) -> 0., inequalities = (x, u, w, k) -> Float64[],
                   phase_cost = (x, w, xn, wn) -> 0., equalities = (x, w, xn, wn) -> Float64[],
                   u_lower = fill(-Inf, size(u, 1)), u_upper = fill(Inf, size(u, 1)),
                   w_lower = fill(-Inf, length(w)), w_upper = fill(Inf, length(w)),
                   u_scale = ones(size(u, 1)), w_scale = ones(length(w)), λ_scale = ones(length(λ)),
                   direction = :forward)
    # Scales are physical changes per unit step / スケールは無次元増分 1 に対するモデル量
    direction in (:forward, :backward) || throw(ArgumentError("invalid phase direction"))
    if dynamics isa TwoBodyMap
        direction == dynamics.direction && size(u, 2) == dynamics.intervals ||
            throw(ArgumentError("direction or interval count disagrees with the two-body map"))
    end
    size(u, 2) > 0 || throw(ArgumentError("a phase needs at least one interval"))
    w isa AbstractVector && λ isa AbstractVector && w_lower isa AbstractVector &&
        w_upper isa AbstractVector && all(v -> v isa AbstractVector, (w_scale, u_scale, λ_scale)) ||
        throw(ArgumentError("static variables, multipliers and scales must be vectors"))
    for b in (u_lower, u_upper)
        b isa AbstractVector || (b isa AbstractMatrix && size(b) == size(u)) ||
            throw(DimensionMismatch("control bounds must be vectors or match the control matrix"))
    end
    for (z, lower, upper, scale) in ((u, u_lower, u_upper, u_scale), (w, w_lower, w_upper, w_scale))
        size(z, 1) == size(lower, 1) == size(upper, 1) == length(scale) ||
            throw(DimensionMismatch("bounds and scales must match the decision dimension"))
        all(lower .<= z .<= upper) && all(isfinite, z) || throw(ArgumentError("invalid initial decision"))
    end
    length(λ) == length(λ_scale) || throw(DimensionMismatch("invalid multiplier scales"))
    all(isfinite, λ) && all(s -> all(v -> 0 < v < Inf, s), (u_scale, w_scale, λ_scale)) ||
        throw(ArgumentError("invalid multiplier or scale"))
    # N columns also allow fixed coast intervals / 区間別の上下限で無推力を固定可能
    bounds(b) = broadcast((v, _) -> Float64(v), b, u)
    return HDDPPhase(u, w, λ, initial, dynamics, stage_cost, inequalities, phase_cost, equalities,
                     bounds(u_lower), bounds(u_upper), w_lower, w_upper, u_scale, w_scale, λ_scale, direction)
end

"""One or more phases solved by the same second-order backward recursion."""
struct RecursiveHDDP
    phases::Vector{HDDPPhase}
    function RecursiveHDDP(phases::AbstractVector{HDDPPhase})
        isempty(phases) && throw(ArgumentError("no phases"))
        new(copy(phases))
    end
end
RecursiveHDDP(phases::HDDPPhase...) = RecursiveHDDP(collect(HDDPPhase, phases))

# Eq. (6). Use exact scalar bounds instead of their squared representation.
# 式 (6) の上下限を直接使用する。固定の p は最適化する w と区別する。
function RecursiveHDDP(prob::HDDP; u_scale = ones(prob.nᵤ), λ_scale = ones(prob.n_λ))
    m = prob.model
    m isa TwoBodyProblem && return recursive_twobody(prob, u_scale, λ_scale)
    m isa LinearModel || throw(ArgumentError("supply differentiable HDDPPhase callbacks for this model"))
    limit = m.params.max_thrust
    return RecursiveHDDP(HDDPPhase(prob.u_all_guess;
        initial = w -> prob.x0, λ = prob.λ,
        dynamics = (x, u, w, k) -> dynamics_func(m, x, u, k, prob.p),
        stage_cost = (x, u, w, k) -> stage_value(m, x, reshape(u, :, 1), 1, prob.p),
        phase_cost = (x, w, xn, wn) -> phase_cost_func(m, x, prob.p),
        equalities = (x, w, xn, wn) -> phase_constraint_func(m, x, prob.p),
        u_lower = [-limit], u_upper = [limit], u_scale, λ_scale))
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

struct PhaseLaw
    # Eq. (34) A, B, C, D / フィードフォワード、状態、静的変数、乗数への感度
    α::Matrix{Float64}
    β::Array{Float64, 3}
    C::Array{Float64, 3}
    γ::Array{Float64, 3}
    # Eqs. (48), (52) / 乗数と静的変数の更新則
    Aλ::Vector{Float64}
    Cλ::Matrix{Float64}
    Aw::Vector{Float64}
    Bw::Matrix{Float64}
    Cw::Matrix{Float64}
    Dw::Matrix{Float64}
    ref::PhasePoint
    direction::Symbol
    max_step::Float64
end

struct RecursivePolicy
    phases::Vector{PhaseLaw}
    iteration::Int
    outcome::Symbol
    cyclic_boundary::Symbol
end
RecursivePolicy(phases, iteration, outcome) = RecursivePolicy(phases, iteration, outcome, :coupled)

"""Raw increment before bounds. Only :coupled appends w₁ to w in later phases."""
function policy_delta(law::PhaseLaw, k::Integer, x; δw = zeros(size(law.C, 2)), δλ = zero(law.ref.λ))
    δx = x - law.ref.x[:, inlet(law, k)]
    return law.α[:, k] + law.β[:, :, k] * δx + law.C[:, :, k] * δw + law.γ[:, :, k] * δλ
end
