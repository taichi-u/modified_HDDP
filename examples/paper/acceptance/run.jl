# julia --project=. examples/paper/acceptance/run.jl NEW_OUTPUT_DIRECTORY
# Part 2 §6. Equal initial guesses, fixed limits, no auxiliary cost or leakage.
# 同じ初期推定と上限での直接計算。推力率の補助費用・マスリークは全例ゼロ。
include(joinpath(@__DIR__, "..", "four_control", "run.jl"))

const RULES = (:symmetric, :symmetric_filter, :one_sided)
const SETTINGS = trust_region_settings(joinpath(@__DIR__, "trust-region.toml"))

function audit_steps(io, key, t, trace)
    # ER and actual are signed changes, not positive reduction magnitudes.
    # ER と actual は符号付きの変化量。正の比だけで減少したとは限らない。
    rule = t.acceptance_rule
    F = [(first(trace).h, first(trace).f)]
    Δ = .01
    for row in trace
        @test row.Δ == Δ && row.acceptance_rule == rule
        ρ = row.ρ
        if row.decision in (:converged, :criteria_met)
            @test !row.accepted && isnan(ρ) && row.Δ_next == Δ
        elseif row.decision == :forward_failed
            @test !row.accepted && isnan(row.actual) && isnan(ρ)
            Δ = max((1 - t.κ) * Δ, 1e-12)
        else
            @test row.cancelled ? ρ == 1 : isequal(ρ, row.actual / row.ER)
            inner = isfinite(ρ) && ρ >= 1 - t.ϵ1 && (rule == :one_sided || ρ <= 1 + t.ϵ1)
            outer = isfinite(ρ) && ρ >= 1 - t.ϵ2 && (rule == :one_sided || ρ <= 1 + t.ϵ2)
            # Check against every accepted pair, independent of pruning in the solver.
            # 既存点の間引きに依存せず、採択済みの全履歴と比較する。
            passes = rule != :symmetric_filter || all(h > row.trial_h || f > row.trial_f for (h, f) in F)
            @test row.accepted == (inner || (outer && passes))
            @test (row.decision == :filter_rejected) == (outer && !inner && !passes)
            @test (row.decision == :above_band) == (isfinite(ρ) && rule != :one_sided && ρ > 1 + t.ϵ2)
            if row.accepted
                rule == :symmetric_filter && push!(F, (row.trial_h, row.trial_f))
                inner && (Δ = min((1 + t.κ) * Δ, .1))
            else
                Δ = max((1 - t.κ) * Δ, 1e-12)
            end
        end
        @test row.Δ_next == Δ
        write_row(io, (; key..., row.iteration, radius = row.Δ, next_radius = row.Δ_next,
            sigma = row.σ, row.ER, row.actual, ratio = ρ, row.cancelled, row.accepted, row.decision,
            row.h, row.f, row.trial_h, row.trial_f, row.violation, row.kkt_residual))
    end
end

function direct_run(prob, t, cap; record_policy = false)
    return solve(prob; trust_region = t, σ = 1., Δ_ini = .01, Δ_max = .1,
        cutoff = 1e-12, safeguards = true, max_minor_iter = cap, optimality = TIGHT, record_policy)
end

function comparison(out, history, i, coordinates, band; cap = 300, rules = RULES)
    # For each band, start all three rules from the very same spiral seed.
    # 基準と最初に異なる採否または半径を記録。分岐後の試行点は互いに異なる。
    baseline = nothing
    prob = four_case(i, coordinates)
    for rule in rules
        t = merge(SETTINGS, (; ϵ2 = band, acceptance_rule = rule))
        status, trace, z = direct_run(prob, t, cap)
        @test !isempty(trace) && z.method == :recursive_hddp
        @test z.acceptance_rule == rule
        @test first(trace).σ == 1. && first(trace).Δ == .01
        @test all(>(0), only(z.phases).x[4, :])
        @test z.cost ≈ 1 - only(z.phases).x[4, end] atol = 1e-14
        key = (; case_id = i, coordinates, epsilon_2 = band, rule)
        audit_steps(history, key, t, trace)
        isnothing(baseline) && (baseline = trace)
        change = findfirst(j -> trace[j].accepted != baseline[j].accepted ||
            trace[j].Δ_next != baseline[j].Δ_next, 1:min(length(trace), length(baseline)))
        n = something(change, 0)
        @test isequal(first(trace).ER, first(baseline).ER)
        @test isequal(first(trace).actual, first(baseline).actual)
        if n > 0
            @test isequal(trace[n].ρ, baseline[n].ρ)
            @test trace[n].Δ == baseline[n].Δ
        end
        high(r) = isfinite(r.ρ) && r.ρ > 1 + band
        report = summary_row(status, trace, z)
        row = (; key..., report..., final_primal = max(z.residual_inf, z.violation),
            high_ratio = count(high, trace),
            high_decrease = count(r -> high(r) && r.actual < r.ER < 0, trace),
            high_increase = count(r -> high(r) && r.actual > r.ER > 0, trace),
            high_rejected = count(r -> r.decision == :above_band, trace),
            high_held = count(r -> 1 + t.ϵ1 < r.ρ <= 1 + band && r.decision == :outer, trace),
            low_rejected = count(r -> r.decision == :below_band, trace),
            filtered = count(r -> r.decision == :filter_rejected, trace),
            invalid = count(r -> r.decision in (:forward_failed, :nonfinite_ratio), trace),
            cancelled = count(r -> r.cancelled, trace), first_difference = n,
            first_ratio = n == 0 ? NaN : trace[n].ρ,
            baseline_next = n == 0 ? NaN : baseline[n].Δ_next,
            rule_next = n == 0 ? NaN : trace[n].Δ_next)
        @test row.high_ratio == row.high_decrease + row.high_increase
        @test row.high_rejected == (rule == :one_sided ? 0 : row.high_ratio)
        write_row(out, row)
        println((; key..., status, row.checks, row.high_decrease, row.high_increase, row.filtered, row.f))
        flush(stdout)
    end
end

# Is 300 the only obstacle for the one-sided runs? Check identical prefixes separately.
# 片側判定の反復上限だけを延長する。初めの300回は独立に突き合わせる。
function extend_comparisons(dir)
    open(joinpath(dir, "extended.csv"), "w") do out
        open(joinpath(dir, "extended-iterations.csv"), "w") do history
            @testset "One-sided direct runs, 1500 checks" begin
                for i in 1:4
                    comparison(out, history, i, :cartesian, .5; cap = 1500, rules = (:one_sided,))
                end
            end
        end
    end
end

# Independently reproduce the three observed first-order solutions, including the
# original Cartesian ball test. The saved mass enters only the report.
# 一次収束した3試行の制御則を保存し、慣性系で再伝播。前回の質量は比較にだけ使う。
function replay_cases(dir)
    file = joinpath(@__DIR__, "..", "..", "..", "docs", "review", "2026-12-15-four-control",
                    "results", "case1-policy.toml")
    previous = only(load_policy_from_toml(file).phases).ref.x[4, end] * M
    for (rule, band) in ((:symmetric_filter, .5), (:one_sided, .5), (:one_sided, .1))
        folder = joinpath(dir, "$(rule)-$band")
        mkdir(folder)
        @testset "Replay $rule, ϵ2=$band" begin
            t = merge(SETTINGS, (; ϵ2 = band, acceptance_rule = rule))
            status, trace, z = direct_run(four_case(1, :polar), t, 300; record_policy = true)
            @test status == :first_order_converged
            result = open(joinpath(folder, "recheck.csv"), "w") do io
                verify_solution(folder, io, 1, z, previous)
            end
            open(joinpath(folder, "solutions.csv"), "w") do output
                write_row(output, (; rule, epsilon_2 = band, checks = length(trace), result...))
            end
        end
    end
end

function run_comparisons(dir)
    ispath(dir) && error("choose a new directory: $dir")
    mkpath(dir)
    open(joinpath(dir, "summary.csv"), "w") do out
        open(joinpath(dir, "iterations.csv"), "w") do history
            for band in (.5, SETTINGS.ϵ2), coordinates in (:cartesian, :polar)
                @testset "Direct HDDP, $coordinates, ϵ2=$band" begin
                    for i in 1:4
                        comparison(out, history, i, coordinates, band)
                    end
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    run_comparisons(only(ARGS))
    extend_comparisons(only(ARGS))
    replay_cases(only(ARGS))
end
