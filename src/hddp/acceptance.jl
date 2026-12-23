# Eq. (55). When the primal and dual changes cancel, require both agreement
# within roundoff and a strict reduction in the worst constraint violation.
# 主・双対の変化が相殺するときだけ、丸め幅内の一致と制約違反の半減を要求する。
function reduction_ratio(ER, actual, cost, dual, violation, trial_violation)
    noise = 32eps(Float64) * max(1., abs(cost), abs(dual))
    cancelled = isfinite(noise) && isfinite(violation) &&
                abs(ER) <= noise && abs(actual - ER) <= noise &&
                trial_violation < violation / 2
    return (cancelled ? 1. : actual / ER), cancelled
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
