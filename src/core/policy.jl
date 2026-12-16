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
