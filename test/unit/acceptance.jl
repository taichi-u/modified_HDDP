module AcceptanceChecks
using ..AnalyticalExamples
using HybridDifferentialDynamicProgramming, Test, TOML
const H = HybridDifferentialDynamicProgramming
const example = joinpath(@__DIR__, "../..", "examples", "paper", "acceptance", "trust-region.toml")

@testset "Signed reduction at roundoff scale" begin
    # Reproduce the last bounded-LQR correction / 入力上限付きLQRの最終補正
    ER, actual = -5.03e-14, -3.86e-14
    @test H.reduction_ratio(ER, actual, 14.845, 0., 6.7e-7, 1e-15) == (1., true)
    @test H.reduction_ratio(0., 0., 1., 0., 1., 0.) == (1., true)
    # Preserve the measured ratio for insufficient improvement, poor agreement
    # or a resolvable prediction. / 改善不足・不一致・有意な予測変化では実測比を使う。
    for (er, act, v, next_v) in ((ER, actual, 1., .5), (ER, actual, 0., 0.),
                                (ER, 1e-10, 1., 0.), (1e-12, 1.01e-12, 1., 0.))
        @test H.reduction_ratio(er, act, 14.845, 0., v, next_v) == (act / er, false)
    end
    ρ, cancelled = H.reduction_ratio(0., 0., 1., 0., 1., 1.)
    @test isnan(ρ) && !cancelled
end

@testset "Signed ratio bands and exact endpoints" begin
    t = (; ϵ1 = .01, ϵ2 = .1, κ = .25, Δ_min = .1, Δ_max = 2.)
    for (ρ, symmetric, one_sided) in (
        (.5, :below_band, :below_band), (.9, :outer, :outer), (.95, :outer, :outer),
        (.99, :inner, :inner), (1., :inner, :inner), (1.01, :inner, :inner),
        (1.05, :outer, :inner), (1.1, :outer, :inner), (1.2, :above_band, :inner),
        (2., :above_band, :inner), (prevfloat(.9), :below_band, :below_band),
        (prevfloat(.99), :outer, :outer), (nextfloat(1.01), :outer, :inner),
        (nextfloat(1.1), :above_band, :inner), (NaN, :nonfinite_ratio, :nonfinite_ratio),
        (Inf, :nonfinite_ratio, :nonfinite_ratio), (-Inf, :nonfinite_ratio, :nonfinite_ratio))
        for (rule, expected) in ((:symmetric, symmetric), (:one_sided, one_sided),
                                 (:symmetric_filter, symmetric))
            opts = (; t..., acceptance_rule = rule)
            ok, Δ, decision = H.trial_decision!(ρ, 1., opts, [(1., 1.)], .8, 2.)
            @test decision == expected
            @test ok == (expected in (:inner, :outer))
            @test Δ == (expected == :inner ? 1.25 : expected == :outer ? 1. : .75)
        end
    end
    @test H.radius_update(1., 1.9, t) == (true, 2.)
    @test H.radius_update(0., .11, t) == (false, .1)
    # Pareto test uses every entry. Equal and dominated outer trials leave the filter intact.
    # 全既存点との比較。外帯で同値・劣位の試行は履歴を書き換えない。
    F = [(1., 2.), (2., 1.)]
    opts = (; t..., acceptance_rule = :symmetric_filter)
    @test H.trial_decision!(.95, 1., opts, F, 2., 1.) == (false, .75, :filter_rejected)
    @test H.trial_decision!(1.05, 1., opts, F, 1.2, 2.1) == (false, .75, :filter_rejected)
    @test H.trial_decision!(1.01, 1., opts, F, 2., 2.) == (true, 1.25, :inner)
    @test H.trial_decision!(1.2, 1., opts, F, .1, .1) == (false, .75, :above_band)
    @test F == [(1., 2.), (2., 1.)]
    @test H.trial_decision!(1.1, 1., opts, F, .5, .5) == (true, 1., :outer)
    @test F == [(.5, .5)]
end

# A cubic changes the actual decrease without changing the nominal Hessian.
# 三次項で実変化だけを変える。u=0 での二次近似は (u−1)² となる。
cubic(c) = RecursiveHDDP(HDDPPhase([0.;;]; initial = w -> [0.],
    dynamics = (x, u, w, k) -> x, stage_cost = (x, u, w, k) -> (u[1] - 1)^2 - c * u[1]^3))

@testset "Rule selection and recursive rollout" begin
    cfg = trust_region_settings(example)
    @test Dict(pairs(cfg)) == Dict(:acceptance_rule => :symmetric, :ϵ1 => .01, :ϵ2 => .1, :κ => .25)
    p = cubic(.2)
    opts = (; Δ_ini = 2., max_minor_iter = 1)
    for rule in H.ACCEPTANCE_RULES
        _, t, z = solve(p; opts..., acceptance_rule = string(rule))
        row = only(t)
        @test row.ρ ≈ 1.2 && row.ER < 0 && row.actual < row.ER
        @test row.acceptance_rule == rule == z.acceptance_rule
        @test row.accepted == (rule == :one_sided)
        @test row.decision == (row.accepted ? :inner : :above_band)
        @test row.Δ_next == (row.accepted ? 2.5 : 1.5)
        @test only(only(z.phases).u) ≈ (row.accepted ? 1. : 0.)
        @test isnothing(z.policy) == !row.accepted
    end
    @test only(solve(p; opts..., trust_region = example)[2]).decision == :above_band
    @test only(solve(p; opts..., trust_region = (; epsilon_2 = .25))[2]).decision == :outer
    @test only(solve(p; opts..., use_filter = true)[2]).acceptance_rule == :symmetric_filter
    @test only(solve(p; opts...)[2]).acceptance_rule == :symmetric
    @test only(solve(cubic(.05); opts..., acceptance_rule = :symmetric_filter)[2]).decision == :outer
    for bad in ((; acceptance_rule = :typo), (; acceptance_rule = true),
                (; epsilon_1 = .1, epsilon_2 = .05), (; epsilon_2 = 1.), (; ϵ2 = -1.),
                (; epsilon_1 = false), (; kappa = NaN), (; kappa = 0.), (; kappa = 1.),
                (; ϵ1 = .1, epsilon_1 = .1), (; unsupported = 1.))
        @test_throws ArgumentError solve(p; opts..., trust_region = bad)
    end
    @test_throws ArgumentError solve(p; acceptance_rule = :one_sided, use_filter = true)
    @test_throws ArgumentError solve(p; acceptance_rule = :symmetric_filter, use_filter = false)
    @test_throws ArgumentError solve(p; acceptance_rule = :one_sided, trust_region = example)
    @test_throws ArgumentError solve(p; ϵ2 = .5, trust_region = example)
    @test_throws ArgumentError solve(p; trust_region = (; scaling_for_λ = 1.))
    @test_throws ArgumentError trust_region_settings(joinpath(@__DIR__, "../../examples/missions/two_arc_rendezvous", "hddp001.toml"))
end

@testset "Unified LQR, native adapter and MSJL TOML" begin
    p = load_analytical_case("lqr").problem
    for rule in H.ACCEPTANCE_RULES
        _, t, _ = solve(p; max_minor_iter = 1, is_silent = true, acceptance_rule = rule)
        @test last(t, :acceptance_rule)[2] == string(rule)
        @test last(t, :decision)[2] == "inner"
        @test last(t, :ratio)[2] ≈ 1.
        @test last(t, :trust_radius_after)[2] == .125
    end
    @test_throws ArgumentError solve(p; is_silent = true, trust_region = (; ϵ2 = -100.))
    @test_throws ArgumentError solve(p; acceptance_rule = "unrecognized")
    _, t, z = solve(p; is_silent = true, trust_region = example, max_minor_iter = 1,
                    forward = (; safe_guard_param = .01))
    @test last(t, :decision)[2] == "below_band"
    @test last(t, :trust_radius_after)[2] ≈ .075
    @test !last(t, :update)[2] && isnothing(z.policy)
    root = joinpath(@__DIR__, "../../examples/missions/two_arc_rendezvous")
    guess = joinpath(root, "iniguess001.toml")
    mktempdir() do dir
        for suffix in ("", "-native")
            config = joinpath(root, "config$(suffix)001.toml")
            source = joinpath(root, "hddp$(suffix)001.toml")
            doc = TOML.parsefile(source)
            table = pop!(doc["solver"], "trust_region", Dict{String, Any}())
            delete!(table, "ϵ2")
            doc["trust_region"] = merge(table, Dict("acceptance_rule" => "one_sided",
                "epsilon_1" => .015, "epsilon_2" => .3, "kappa" => .2))
            file = joinpath(dir, "options.toml")
            save() = open(io -> TOML.print(io, doc), file, "w")
            save()
            c = load_msjl_case(config, guess, file)
            @test c.options.trust_region.ϵ1 == .015 && c.options.trust_region.κ == .2
            @test c.options.trust_region == trust_region_settings(file)
            st, trace, traj = solve(c.problem; c.options..., max_minor_iter = 1)
            @test last(trace, :acceptance_rule)[2] == "one_sided"
            @test last(trace, :ratio)[2] ≈ last(trace, :dj_act)[2] / last(trace, :dj_exp)[2]
            dest = save_msjl_result(c, st, trace, traj, joinpath(dir, "out" * suffix))
            out = TOML.parsefile(dest.supplement)
            @test out["diagnostics"]["acceptance_rule"] == "one_sided"
            @test out["history"]["decision"]["value"] == values(trace, :decision)
            again = load_msjl_case(config, dest.guess, dest.supplement)
            @test again.options.trust_region == c.options.trust_region
            doc["solver"]["trust_region"] = table
            save()
            @test_throws ArgumentError load_msjl_case(config, guess, file)
            @test_throws ArgumentError trust_region_settings(file)
        end
    end
end
end
