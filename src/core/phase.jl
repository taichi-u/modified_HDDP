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
