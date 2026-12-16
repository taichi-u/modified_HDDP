# Part 2, Eq. (7a–c). These are views of existing arrays, without a second gain history.
# 係数の実体は一つ。複数相では相ごとの配列、単相ではその配列を直接返す。
const LAW_NAMES = (:dynamic, :static, :multiplier)
const PolicyWithGains = Union{PhaseLaw, RecursivePolicy, PolicySnapshot}

function Base.getproperty(law::PhaseLaw, key::Symbol)
    key === :dynamic && return (A = law.α, B = law.β, C = law.C, D = law.γ)
    key === :static && return (A = law.Aw, B = law.Bw, C = law.Cw, D = law.Dw)
    key === :multiplier && return (A = law.Aλ, C = law.Cλ)
    return getfield(law, key)
end

function Base.getproperty(policy::RecursivePolicy, key::Symbol)
    key in LAW_NAMES || return getfield(policy, key)
    phases = policy.phases
    length(phases) == 1 && return getproperty(only(phases), key)
    law = getproperty(first(phases), key)
    return NamedTuple{keys(law)}(map(k -> [getproperty(getproperty(p, key), k) for p in phases],
                                    keys(law)))
end

function Base.getproperty(policy::PolicySnapshot, key::Symbol)
    key in LAW_NAMES || return getfield(policy, key)
    policy.method == :hddp || throw(ArgumentError("paper gains require an HDDP policy"))
    # Fixed p is not a free w / 固定パラメータ p は静的な決定変数ではない
    if key === :dynamic
        nu, N = size(policy.α_all)
        return (A = policy.α_all, B = policy.β_all, C = zeros(nu, 0, N), D = policy.γ_all)
    elseif key === :static
        return (A = Float64[], B = zeros(0, 0), C = zeros(0, 0), D = zeros(0, 0))
    end
    return (A = policy.Δλ, C = zeros(length(policy.Δλ), 0))
end

function Base.propertynames(p::PolicyWithGains, private::Bool = false)
    names = fieldnames(typeof(p))
    return p isa PolicySnapshot && p.method != :hddp ? names : (names..., LAW_NAMES...)
end

function gain_tables(law)
    return Dict(string(group) => Dict(string(key) => vec(a) for (key, a) in pairs(getproperty(law, group)))
                for group in LAW_NAMES)
end

# Decode v2 into the existing shape-checked reader. Old v1 files remain readable.
# v2 の表を旧版と共通の次元検査に渡す。
function unpack_gains(data; single = false)
    d = Dict{String, Any}(data)
    for (group, labels) in (("dynamic", ("alpha", "beta", "C", "gamma")),
                            ("static", ("Aw", "Bw", "Cw", "Dw")),
                            ("multiplier", (single ? "delta_lambda" : "A_lambda", "C_lambda")))
        block = get(data, group, nothing)
        fields = group == "multiplier" ? ("A", "C") : ("A", "B", "C", "D")
        block isa AbstractDict && issetequal(keys(block), fields) ||
            throw(ArgumentError("invalid $group law"))
        for (field, label) in zip(fields, labels)
            a = block[field]
            a isa Vector && !haskey(d, label) || throw(ArgumentError("ambiguous or invalid $label"))
            if single && label in ("C", "C_lambda", "Aw", "Bw", "Cw", "Dw")
                isempty(a) || throw(DimensionMismatch("unexpected static variables"))
            end
            d[label] = a
        end
    end
    return d
end
