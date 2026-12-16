export trust_region_settings

const ACCEPTANCE_RULES = (:symmetric, :symmetric_filter, :one_sided)
const TRUST_ALIASES = (; epsilon_1 = :ϵ1, epsilon_2 = :ϵ2, kappa = :κ)
const TRUST_KEYS = (:acceptance_rule, :ϵ1, :ϵ2, :κ, :Δ_ini, :Δ_min, :Δ_max, :ϵ_svd,
                    :κ_easy, :λ_max, :max_iter)
const LEGACY_TRUST_KEYS = (:scaling_for_λ, :nearly_zero, :λ₁⁺)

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

export optimality_settings, is_converged

const OPTIMALITY_KEYS = (:expected_reduction, :primal_feasibility, :dual_feasibility,
    :stationarity, :complementarity, :kkt_residual, :minimum_reduced_eigenvalue,
    :equality_feasibility, :inequality_feasibility)

"""
    optimality_settings(table_or_path)

Read a named tuple, a dictionary, or the [optimality] table in a TOML file.
Only supplied numeric tests are enabled. Omission or false disables a test.
All enabled upper limits are inclusive. The eigenvalue floor is strict.
"""
function optimality_settings(source)
    return tolerance_table(source, :optimality, OPTIMALITY_KEYS)
end

function tolerance_table(source, table, allowed)
    if source isa AbstractString
        doc = TOML.parsefile(source)
        haskey(doc, string(table)) || throw(ArgumentError("missing [$table]"))
        source = doc[string(table)]
    end
    source isa Union{NamedTuple, AbstractDict} || throw(ArgumentError("expected a [$table] table"))
    settings = Dict{Symbol, Float64}()
    seen = Set{Symbol}()
    for (key, v) in pairs(source)
        key isa Union{Symbol, AbstractString} || throw(ArgumentError("invalid optimality key"))
        k = Symbol(key)
        k in allowed && !(k in seen) || throw(ArgumentError("unknown or repeated $table key $k"))
        push!(seen, k)
        table == :optimality && v === false && continue
        v isa Real && !(v isa Bool) && isfinite(Float64(v)) && v >= 0 ||
            throw(ArgumentError("expected a finite nonnegative tolerance for $k"))
        settings[k] = Float64(v)
    end
    table == :optimality && isempty(settings) && throw(ArgumentError("enable at least one optimality test"))
    return (; (k => settings[k] for k in allowed if haskey(settings, k))...)
end

# These tests are mandatory for a quality label, even when only one stop test is enabled.
# 停止条件の選択と独立に、返却点で常に確認する許容値。モデル単位で指定。
const QUALITY_KEYS = (:equality_feasibility, :inequality_feasibility, :stationarity,
                      :complementarity, :dual_feasibility, :minimum_reduced_eigenvalue)

function quality_settings(source, feasibility, stationarity, cutoff)
    defaults = (; equality_feasibility = feasibility, inequality_feasibility = feasibility,
                stationarity, complementarity = feasibility, dual_feasibility = feasibility,
                minimum_reduced_eigenvalue = cutoff)
    all(x -> x isa Real && !(x isa Bool) && 0 <= x < Inf, defaults) ||
        throw(ArgumentError("invalid default quality tolerance"))
    return merge(defaults, tolerance_table(source, :quality, QUALITY_KEYS))
end
