export trust_region_settings

const ACCEPTANCE_RULES = (:symmetric, :symmetric_filter, :one_sided)
const TRUST_ALIASES = (; epsilon_1 = :ϵ1, epsilon_2 = :ϵ2, kappa = :κ)
const TRUST_KEYS = (:acceptance_rule, :ϵ1, :ϵ2, :κ, :Δ_ini, :Δ_min, :Δ_max, :ϵ_svd)
const LEGACY_TRUST_KEYS = (:scaling_for_λ, :κ_easy, :nearly_zero, :λ_max, :max_iter, :λ₁⁺)

function acceptance_symbol(rule)
    rule isa Union{Symbol, AbstractString} && Symbol(rule) in ACCEPTANCE_RULES ||
        throw(ArgumentError("acceptance_rule must be symmetric, symmetric_filter or one_sided"))
    return Symbol(rule)
end

"""
    trust_region_settings(table_or_path)

Read a named tuple, dictionary, or [trust_region] from TOML. Only supplied
keys are returned. The legacy [solver.trust_region] location also works.
"""
function trust_region_settings(source)
    if source isa AbstractString
        source = trust_table(TOML.parsefile(source))
        isnothing(source) && throw(ArgumentError("missing [trust_region]"))
    end
    source isa Union{NamedTuple, AbstractDict} || throw(ArgumentError("expected a trust_region table"))
    settings = (;)
    for (key, value) in pairs(source)
        key isa Union{Symbol, AbstractString} || throw(ArgumentError("invalid trust_region key"))
        k = get(TRUST_ALIASES, Symbol(key), Symbol(key))
        k in TRUST_KEYS || k in LEGACY_TRUST_KEYS || throw(ArgumentError("unknown trust_region key $key"))
        haskey(settings, k) && throw(ArgumentError("duplicate trust_region key $key"))
        if k == :acceptance_rule
            value = acceptance_symbol(value)
        elseif k in (:ϵ1, :ϵ2, :κ)
            value isa Real && !(value isa Bool) && 0 <= value < 1 && (k == :ϵ1 || value > 0) ||
                throw(ArgumentError("invalid trust_region value for $key"))
        end
        settings = merge(settings, NamedTuple{(k,)}((value,)))
    end
    get(settings, :ϵ1, 0.) < get(settings, :ϵ2, 1.) ||
        throw(ArgumentError("expected epsilon_1 < epsilon_2"))
    return settings
end

function trust_table(doc)
    solver = get(doc, "solver", Dict())
    nested = solver isa AbstractDict && haskey(solver, "trust_region")
    if haskey(doc, "trust_region")
        nested && throw(ArgumentError("use [trust_region] or [solver.trust_region], not both"))
        return doc["trust_region"]
    end
    return nested ? solver["trust_region"] : nothing
end

# Reject conflicting flat/table options before the first rollout.
# 表と直接指定の不一致は軌道計算の前に検出する。半径の単位は制御のスケールに従う。
function trust_option(t, k, explicit, default)
    isnothing(explicit) && return get(t, k, default)
    if haskey(t, k) && t[k] != explicit
        throw(ArgumentError("conflicting values for trust_region.$k"))
    end
    return explicit
end

function selected_rule(t, rule, use_filter = nothing)
    explicit = isnothing(rule) ? nothing : acceptance_symbol(rule)
    chosen = trust_option(t, :acceptance_rule, explicit, use_filter === true ? :symmetric_filter : :symmetric)
    if !isnothing(use_filter)
        use_filter isa Bool && use_filter == (chosen == :symmetric_filter) ||
            throw(ArgumentError("use_filter conflicts with acceptance_rule"))
    end
    return chosen
end

# ρ = actual / ER, signed changes in the same objective. Compare endpoints
# directly so 1.1 is included for ϵ2 = 0.1 even in binary floating point.
# ρ は無次元。差の丸めで境界点を落とさないよう、閉区間の両端と直接比較する。
function ratio_band(ρ, t)
    isfinite(ρ) || return :nonfinite_ratio
    one_sided = get(t, :acceptance_rule, :symmetric) == :one_sided
    ρ < 1 - t.ϵ2 && return :below_band
    !one_sided && ρ > 1 + t.ϵ2 && return :above_band
    return ρ >= 1 - t.ϵ1 && (one_sided || ρ <= 1 + t.ϵ1) ? :inner : :outer
end

shrink_radius(Δ, t) = max((1 - t.κ) * Δ, t.Δ_min)

# h is the mean unaugmented cost, f the stacked equality norm per phase.
# h は平均費用、f は連結した等式残差のノルムを相数で割った値。外帯のみ支配を検査。
function trial_decision!(ρ, Δ, t, entries = nothing, h = NaN, f = NaN)
    band = ratio_band(ρ, t)
    if band in (:inner, :outer)
        inner = band == :inner
        if get(t, :acceptance_rule, :symmetric) == :symmetric_filter
            isnothing(entries) && throw(ArgumentError("missing filter history"))
            if !isfinite(h) || !isfinite(f) || !filter_accept!(entries, h, f; inner)
                return false, shrink_radius(Δ, t), :filter_rejected
            end
        end
        return true, inner ? min((1 + t.κ) * Δ, t.Δ_max) : Δ, band
    end
    return false, shrink_radius(Δ, t), band
end

function radius_update(ρ, Δ, t)
    accepted, new_radius, _ = trial_decision!(ρ, Δ, t)
    return accepted, new_radius
end

# Keep the MVHistory fields TOML-compatible / MSJL 出力用に判定名と規則名を文字列で残す。
function record_decision!(trace, i, rule, ρ, reason, Δ, Δ_next, cancelled = false)
    push!(trace, :acceptance_rule, i, string(rule))
    push!(trace, :ratio, i, ρ)
    push!(trace, :decision, i, string(reason))
    push!(trace, :trust_radius_before, i, Δ)
    push!(trace, :trust_radius_after, i, Δ_next)
    push!(trace, :ratio_cancelled, i, cancelled)
end
