module PaperAudit
using HybridDifferentialDynamicProgramming, Test, LinearAlgebra, ForwardDiff, TOML
const H = HybridDifferentialDynamicProgramming
const root = normpath(joinpath(@__DIR__, "../.."))
const sample = joinpath(root, "examples", "paper")
const settings = joinpath(sample, "optimality.toml")
include(joinpath(sample, "linear_quadratic.jl"))
include("phase_laws.jl")

@testset "Part 2 §4, one update and all ten gains" begin
    prob, exact = paper_lq(), exact_lq()
    st, trace, z = solve(prob; σ = .001, Δ_ini = 1e4, optimality = settings)
    @test st == :optimal && length(trace) == 2 && count(r -> r.accepted, trace) == 1
    @test first(trace).ρ ≈ 1 atol = 1e-12
    @test z.cost ≈ exact.cost atol = 1e-11
    @test z.f < 1e-11
    @test z.optimality.kkt_residual < 1e-11
    @test z.criteria == optimality_settings(settings)
    @test z.phases[2].w ≈ exact.x[:, 6] atol = 1e-11
    @test z.cyclic_boundary == :paper && !any(r -> r.lagged, trace)
    for i in 1:2
        k = (i - 1) * 5
        @test z.phases[i].x ≈ exact.x[:, k + 1:k + 6] atol = 1e-11
        @test z.phases[i].u ≈ exact.u[:, k + 1:k + 5] atol = 1e-11
    end
    mktempdir() do d
        file = joinpath(d, "policy.toml")
        _, _, trial = solve(prob; σ = .001, Δ_ini = 1e4, max_minor_iter = 1, policy_file = file)
        @test trial.termination_reason == :max_iterations && trial.quality == :optimal
        @test trial.optimality == z.optimality
        stored = load_policy_from_toml(file)
        @test stored.cyclic_boundary == :paper
        @test stored.outcome == :accepted && stored.iteration == 1
        @test stored.dynamic.A[1] === stored.phases[1].α
        @test size(stored.dynamic.C[2]) == (3, 6, 5)
        @test size(stored.static.D[2]) == (6, 6)
        @test size(stored.multiplier.C[2]) == (3, 6)
        @test replay_policy(prob, stored).cost == trial.cost
        doc = TOML.parsefile(file)
        @test doc["format"] == "hddp-recursive-policy-v2"
        for (key, labels) in ((:dynamic, (:A,:B,:C,:D)), (:static, (:A,:B,:C,:D)), (:multiplier, (:A,:C)))
            @test hasproperty(stored, key)
            for label in labels, i in 1:2
                coeff = getproperty(getproperty(stored, key), label)[i]
                @test coeff == getproperty(getproperty(trial.policy.phases[i], key), label)
                @test vec(coeff) == doc["phase"][i][string(key)][string(label)]
            end
        end
        delete!(doc["phase"][1]["static"], "D")
        @test_throws ArgumentError H.read_recursive_policy(doc)
    end
    old = joinpath(root, "docs", "review", "2026-12-15-theory")
    v1 = load_policy_from_toml(joinpath(old, "results", "hddp-policy.toml"))
    @test v1.cyclic_boundary == :coupled && v1.static.A[2] == v1.phases[2].Aw
    fixed = load_policy_from_toml(joinpath(old, "native", "hddp-policy.toml"))
    @test fixed.dynamic.D == fixed.γ_all && isempty(fixed.dynamic.C)
    @test isempty(fixed.static.A) && fixed.multiplier.A == fixed.Δλ
end

@testset "Selectable tests and signed residuals" begin
    for wrong in ((;), (; stationarity = true), (; abc = .1), (; expected_reduction = -1.),
                  (; dual_feasibility = false), (; kkt_residual = NaN), (; complementarity = Inf),
                  (; minimum_reduced_eigenvalue = -1.), (; primal_feasibility = "1e-6"))
        @test_throws ArgumentError optimality_settings(wrong)
    end
    @test optimality_settings((; expected_reduction = false, stationarity = .1)) == (; stationarity = .1)
    @test_throws ArgumentError solve(paper_lq(); cyclic_boundary = :unknown)
    @test_throws ArgumentError solve(paper_lq(); optimality = (; typo = 1e-8))
    @test_throws ArgumentError solve(paper_lq(); optimality = joinpath(root, "Project.toml"))
    settings7 = optimality_settings(settings)
    @test keys(settings7) == H.OPTIMALITY_KEYS[1:7]
    for key in H.OPTIMALITY_KEYS
        criterion = optimality_settings(Dict(string(key) => .2))
        @test H.passes_optimality((; key => .25), criterion) == (key == :minimum_reduced_eigenvalue)
        @test H.passes_optimality((; key => .2), criterion) == (key != :minimum_reduced_eigenvalue)
        @test !H.passes_optimality((; key => NaN), criterion)
    end
    # Solve with only an explicit test. Failure of other tests is still observable.
    st, t, z = solve(paper_lq(); optimality = (; dual_feasibility = 0.))
    @test st == z.termination_reason == :criteria_met && !is_converged(st)
    @test z.quality == :infeasible && z.second_order == :not_checked
    @test length(t) == 1 && z.optimality.primal_feasibility == z.optimality.equality_feasibility == 6.
    @test z.optimality.inequality_feasibility == z.optimality.dual_feasibility == 0.
    @test only(t).decision == z.policy.outcome == :criteria_met
    @test first(solve(paper_lq(); optimality = settings7, max_minor_iter = 1)) == :max_iterations
    # g = x+w+u-2, c = (u-3)² + 2w². Check adjoint, sign and product separately.
    p = HDDPPhase([.5;;]; w = [.25], initial = identity, dynamics = (x,u,w,k) -> x,
        stage_cost = (x,u,w,k) -> (u[1] - 3)^2 + 2w[1]^2,
        inequalities = (x,u,w,k) -> x + w + u .- 2)
    points = H.recursive_rollout([p])
    jets = H.expand_trajectory([p], points, 2.)
    metrics = H.recursive_metrics([p], points)
    function at(μ)
        sweep = (; ER = -4., curvature = .5, duals = [H.StageDuals([[μ]], zeros(2, 1), zeros(2))])
        return H.optimality_metrics([p], points, metrics, jets, sweep)
    end
    @test at(-2.).dual_feasibility == 2.
    @test at(-2.).stationarity == 7.
    @test at(2.).complementarity == 2.
    @test at(2.).stationarity == 5.
    @test at(2.).kkt_residual == 5.
    @test at(2.).expected_reduction == 4.
    @test H.bound_errors([1.], [0.], [2.], [-2.], [0., 2.]) == (0., 0., 0., 2.)
    @test H.bound_errors([0.], [0.], [2.], [2.], [2., 0.]) == (0., 0., 0., 0.)
    @test H.bound_errors([2.], [2.], [2.], [2.], zeros(2)) == (0., 0., 0., 0.)
    @test H.bound_errors([2.], [0.], [2.], [2.], [0., -2.]) == (0., 2., 0., 0.)
    @test H.bound_errors([0.], [0.], [2.], [-2.], [-2., 0.]) == (0., 2., 0., 0.)
end

@testset "Part 2 (8)–(13), step, scaling and acceptance" begin
    B = [2.;;]
    @test H.guard_feedback!(B, [1.], [10.], 10.) == [1.;;]
    @test H.guard_feedback!(B, [0.], [0.], 10.) == [1.;;]
    v = [2., 3.]
    H.saturate!(v, .5)
    @test norm(v) ≈ .5
    args = ([2.,3.], Diagonal([-4.,9.]), [-1.,1.], [1.,2.], [-Inf,-2.], [10.,Inf])
    @test H.step_scale(:fixed, args...) == [2.,3.]
    @test H.step_scale(:hessian, args...) ≈ [.5, 1/3]
    @test H.step_scale(:affine, args...) == [3.,2.]
    @test H.step_scale(:affine, [1.], [1.;;], [1.], [0.], [-Inf], [Inf]) == [1.]
    @test H.step_scale(:affine, [1.], [1.;;], [1.], [0.], [0.], [Inf]) == [sqrt(eps())]
    F = [(1., 2.)]
    @test !H.filter_accept!(F, 1., 2.)
    @test H.filter_accept!(F, 2., 1.)
    @test H.filter_accept!(F, .5, .5) && F == [(.5,.5)]
    @test H.filter_accept!(F, 2., 2.; inner = true) && F == [(.5,.5)]
    @test_throws ArgumentError solve(paper_lq(); scaling = :bad)
    @test_throws ArgumentError solve(paper_lq(); η1 = -1.)
    for mode in (:fixed, :hessian, :affine)
        st, t, z = solve(paper_lq(); scaling = mode, safeguards = true, use_filter = true,
                         Δ_ini = 1e4, σ = .001, optimality = settings)
        @test st == :optimal && z.cost ≈ exact_lq().cost
        @test isfinite(first(z.policy.phases).max_step)
        @test first(t).h ≈ first(t).cost / 2
    end
    prob = RecursiveHDDP(HDDPPhase([0.;;]; initial = w -> [0.], dynamics = (x,u,w,k) -> x + u,
        stage_cost = (x,u,w,k) -> (u[1] - 1)^2))
    mktempdir() do dir
        file = joinpath(dir, "capped.toml")
        _, _, z = solve(prob; safeguards = true, η2 = .5, Δ_ini = 1., ϵ2 = .5,
                        policy_file = file, max_minor_iter = 1)
        saved = load_policy_from_toml(file)
        @test only(z.phases).u == [.5;;]
        @test only(saved.phases).max_step == .5
        @test replay_policy(prob, saved).cost == z.cost
    end
end

@testset "Pontryagin identities, Part 1 (59)–(63)" begin
    phase = HDDPPhase([.7;;]; initial = w -> [.3], λ = [2.],
        dynamics = (x,u,w,k) -> x.^2 + u .* x + u.^2,
        stage_cost = (x,u,w,k) -> x[1]^2 + u[1]^2,
        equalities = (x,w,xn,wn) -> x .- 1.)
    z = H.recursive_rollout([phase])
    jets = H.expand_trajectory([phase], z, 3.)
    @test jets.terminal.g[1] ≈ 2. + 6 * (only(z).x[1,2] - 1.)
    only(z).x[1,2] = 1.
    @test H.terminal_jet([phase], z, 3.).g[1] == 2.
    stage = jets.stages[1][1]
    V = jets.terminal
    Q = H.compose(stage.cost, stage.transition, V)
    ix = [1, 3]
    Φ = stage.transition.D[1, ix]
    @test Φ ≈ [1.3, 1.7]
    h(y) = sum(abs2, y) + V.g[1] * (y[1]^2 + y[1] * y[2] + y[2]^2)
    y = [.3, .7]
    @test Q.g[ix] ≈ ForwardDiff.gradient(h, y)
    @test Q.H[ix, ix] ≈ ForwardDiff.hessian(h, y) + V.H[1,1] * Φ * Φ'
end

@testset "MSJL [optimality] and single-phase v2 round trip" begin
    dir = joinpath(root, "examples", "missions", "two_arc_rendezvous")
    mktempdir() do tmp
        for suffix in ("", "-native")
            config = joinpath(dir, "config" * suffix * "001.toml")
            source = joinpath(dir, "hddp" * suffix * "001.toml")
            file = joinpath(tmp, "extra.toml")
            write(file, read(source, String) * "\n" * read(settings, String))
            case = load_msjl_case(config, joinpath(dir, "iniguess001.toml"), file)
            @test case.options.optimality == optimality_settings(settings)
            st, t, z = solve(case.problem; case.options...)
            # A shared stop table can be looser than a particular model's quality limits.
            # 同じ停止表でも個別の品質閾値が厳しい例がある。
            @test z.termination_reason == :criteria_met
            @test is_converged(st) == H.first_order(z.optimality, z.quality_tolerances)
            if isempty(suffix)
                # The shared curvature cutoff is 1e-13. The force ball is inactive.
                # 共通の固有値閾値を上回り、推力球の境界にも接していない。
                g = stage_constraint_func(case.problem.model, z.x_all, z.u_all, NaN, z.p)
                @test maximum(g) < -z.quality_tolerances.inequality_feasibility
                @test z.optimality.minimum_reduced_eigenvalue > z.quality_tolerances.minimum_reduced_eigenvalue
                @test st == :optimal && z.second_order == :passed
            else
                @test st == :criteria_met && !is_converged(st)
            end
            @test last(t, :kkt_residual)[2] <= 1e-9
            files = save_msjl_result(case, st, t, z, joinpath(tmp, "case" * suffix))
            doc = TOML.parsefile(files.supplement)
            @test doc["diagnostics"]["last_test"]["kkt_residual"] == last(t, :kkt_residual)[2]
            @test doc["optimality"] == TOML.parsefile(settings)["optimality"]
            @test load_msjl_case(config, files.guess, files.supplement).options == case.options
            policy = load_policy_from_toml(joinpath(dirname(files.guess), "hddp-policy.toml"))
            @test policy.dynamic.A == z.policy.α_all && policy.dynamic.B == z.policy.β_all
            @test policy.dynamic.D == z.policy.γ_all && isempty(policy.dynamic.C)
            @test policy.multiplier.A == z.policy.Δλ && isempty(policy.multiplier.C)
            @test all(isempty, policy.static)
        end
    end
end

@testset "Value substitution, Part 1 (47), (51), (54)" begin
    # Compute all blocks independently by differentiating the scalar polynomial.
    # 定数・勾配・全交差ブロックを、代入後のスカラー式の自動微分と比較する。
    for (n, m) in ((6, 2), (7, 1), (5, 3))
        A = collect(1.:m) / 5
        K = reshape(sin.(1.:m*n), m, n)
        R = reshape(cos.(1.:(n + m)^2), n + m, n + m)
        Q = H.Expansion(-.7, collect(1.:n+m) / 2, R + R')
        function polynomial(y)
            q = [y; A + K * y]
            return Q.c + dot(Q.g, q) + dot(q, Q.H * q) / 2
        end
        V = H.substitute(Q, A, K)
        y = zeros(n)
        @test V.c ≈ polynomial(y)
        @test V.g ≈ ForwardDiff.gradient(polynomial, y)
        @test V.H ≈ ForwardDiff.hessian(polynomial, y)
    end
end
end
