module RecursiveChecks
using ..Comparison
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML, ForwardDiff
const H = HybridDifferentialDynamicProgramming
const data = joinpath(@__DIR__, "../..", "data")

@testset "Part 1, single phase and original examples" begin
    for (model, file, objective) in ((LQR(), "lqr", 14.394961763382803),
            (LQR(max_thrust = .8, cxf = [.1, .1]), "lqr", 14.845076855511643),
            (DoubleIntegrator(), "doubleinteg", 17.71408084861531))
        problem = HDDP(model, load_trjdata_from_toml(joinpath(data, file * "_traj_iniguess001.toml")))
        status, trace, z = solve(RecursiveHDDP(problem))
        @test status == :optimal
        @test z.cost ≈ objective atol = 1e-10
        @test z.f < 1e-10
        @test last(trace).curvature > 0
        @test last(trace).stationarity < 1e-5
        @test size(only(z.policy.phases).C) == (1, 0, problem.n_stage)
        @test maximum(abs, only(z.phases).u) <= model.params.max_thrust
        if model isa DoubleIntegrator
            @test any(row -> !row.accepted, trace[1:end - 1])
            @test z.σ > 1
        end
    end
end

function chain()
    return RecursiveHDDP([HDDPPhase(zeros(1, 1);
        w = i == 1 ? Float64[] : [0.], λ = [0.], initial = w -> i == 1 ? [0.] : w,
        dynamics = (x, u, w, k) -> x + u, stage_cost = (x, u, w, k) -> 2.0^(i - 1) * u[1]^2,
        equalities = (x, w, xn, wn) -> i == 3 ? x .- 1 : x - xn) for i in 1:3])
end

@testset "Matching three phases against analytic and shooting solutions" begin
    arcs = [ShootingPhase(LQR(cu = weight, a_mat = Matrix{Float64}(I, 2, 2), b_mat = [0., 1.]),
                          zeros(1, 1); direction)
            for (weight, direction) in zip((1., 2., 4.), (:forward, :backward, :forward))]
    nodes = [[0., 0.], [0., StaticParameter(:v1, 0.)], [0., StaticParameter(:v2, 0.)], [0., 1.]]
    ms, _, ref = solve_shooting(MultiPhaseProblem(arcs, nodes); is_silent = true)
    st, t, z = solve(chain(); Δ_ini = 20.)
    @test ms == :solved && st == :optimal
    @test first(t).ρ ≈ 1
    @test first(t).f ≈ 1 / 3
    @test z.f < 1e-12
    @test z.cost ≈ 4 / 7 atol = 1e-12
    @test z.cost ≈ ref.cost atol = 1e-10
    @test [only(p.u) for p in z.phases] ≈ [4, 2, 1] / 7 atol = 1e-12
    @test [only(p.u) for p in z.phases] ≈ [only(p.u_all) for p in ref.phases] atol = 1e-7
    @test [only(p.w) for p in z.phases[2:3]] ≈ ref.p atol = 1e-7
    @test [only(p.λ) for p in z.phases] ≈ fill(-8 / 7, 3)
end

include(joinpath(@__DIR__, "../..", "examples", "paper", "cycle.jl"))

# Independent dense saddle point, including the last-to-first term.
# 全変数をまとめた検証専用の鞍点系。初相への依存も含める。
function dense(y)
    cost = zero(eltype(y))
    for i in 1:2
        u, w, wn, λ = y[2i - 1:2i], y[4 + i], y[7 - i], y[6 + i]
        x = 2w
        for k in 1:2
            cost += u[k]^2 + x^2 + w^2
            x += u[k] + k * w
        end
        cost += (x - wn)^2 + (w + 2wn)^2 + λ * (x - 2wn - i)
    end
    return cost
end

@testset "Part 1 p.33 f, lagged closure against the independent KKT system" begin
    prob = cycle_case()
    expected = -(ForwardDiff.hessian(dense, zeros(8)) \ ForwardDiff.gradient(dense, zeros(8)))
    st, t, z = solve(prob; Δ_ini = 100., optimality = (; kkt_residual = 1e-8))
    @test z.cyclic_boundary == :paper && st == :criteria_met
    @test z.quality == :infeasible && z.optimality.equality_feasibility > 1e-9
    tight, _, checked = solve(prob; Δ_ini = 100.,
        optimality = (; kkt_residual = 1e-8, equality_feasibility = 1e-9))
    @test tight == :first_order_converged && checked.second_order == :unverified
    @test checked.optimality.equality_feasibility <= 1e-9
    @test !t[1].lagged && t[1].accepted && t[2].lagged
    @test t[1].ρ ≈ 1 atol = 1e-12
    @test t[2].ρ ≈ 1 atol = 1e-12
    @test z.optimality.kkt_residual < 1e-8
    a, b = z.phases
    @test [vec(a.u); vec(b.u); a.w; b.w; a.λ; b.λ] ≈ expected atol = 2e-8
    @test z.cost ≈ dense(expected) atol = 2e-8
    @test size(z.policy.dynamic.C[2]) == (1, 1, 2)
    @test size(z.policy.static.B[1]) == (1, 1)
    @test !iszero(z.policy.static.D[1])
    @test size(z.policy.multiplier.C[2]) == (1, 1)
    @test first(solve(prob; Δ_ini = 100., record_policy = false)) == :first_order_converged
    mktempdir() do dir
        file = joinpath(dir, "paper-cycle.toml")
        _, _, trial = solve(prob; max_minor_iter = 2, Δ_ini = 100., policy_file = file)
        restored = load_policy_from_toml(file)
        @test restored.static.D[1] == trial.policy.static.D[1]
        replay = replay_policy(prob, restored)
        @test replay.residual == trial.residual
        @test replay.cost == trial.cost
    end
end

@testset "Four gains, boundary laws, all cross terms and TOML replay" begin
    prob = cycle_case()
    expected = -(ForwardDiff.hessian(dense, zeros(8)) \ ForwardDiff.gradient(dense, zeros(8)))
    st, trace, sol = solve(prob; cyclic_boundary = :coupled, Δ_ini = 100.)
    @test st == :optimal
    @test first(trace).ρ ≈ 1 atol = 1e-12
    a, b = sol.phases
    @test [vec(a.u); vec(b.u); a.w; b.w; a.λ; b.λ] ≈ expected atol = 1e-10
    @test sol.cost ≈ dense(expected) atol = 1e-11
    mktempdir() do dir
        file = joinpath(dir, "law.toml")
        status, _, trial = solve(prob; cyclic_boundary = :coupled, max_minor_iter = 1, Δ_ini = 100., policy_file = file)
        @test status == :max_iterations
        law = load_policy_from_toml(file)
        @test law.outcome == :accepted
        @test TOML.parsefile(file)["method"] == "recursive_hddp"
        replay = replay_policy(prob, law)
        @test replay.cost == trial.cost
        @test replay.residual == trial.residual
        @test size(law.phases[2].C) == (1, 2, 2)
        for (p, q, gain, stored) in zip(replay.phases, trial.phases, trial.policy.phases, law.phases)
            @test p.u == q.u && p.x == q.x && p.w == q.w && p.λ == q.λ
            for key in (:α, :β, :C, :γ, :Aw, :Bw, :Cw, :Dw, :Aλ, :Cλ)
                @test getfield(gain, key) == getfield(stored, key)
            end
            for key in (:α, :β, :C, :γ)
                @test !iszero(getfield(stored, key))
            end
            @test policy_delta(stored, 1, stored.ref.x[:, 1]; δw = ones(size(stored.C, 2))) ≈
                stored.α[:, 1] + vec(sum(stored.C[:, :, 1]; dims = 2))
        end
        @test_throws ArgumentError save_policy_to_toml(law, file)
        bad = TOML.parsefile(file)
        pop!(bad["phase"][2]["dynamic"]["C"])
        @test_throws DimensionMismatch H.read_recursive_policy(bad)
    end
    @test last(solve(prob; cyclic_boundary = :coupled, record_policy = false, Δ_ini = 100.)).policy === nothing
end

@testset "Nonlinear transition, entrance and inter-phase curvature" begin
    p = HDDPPhase([.25;;]; initial = w -> w .^ 2, w = [.4], λ = [.3],
        dynamics = (x, u, w, k) -> x .* w + u .* w .+ w .^ 2 + x .* u,
        stage_cost = (x, u, w, k) -> only(x .* u .* w),
        equalities = (x, w, xn, wn) -> x .* xn + w .* wn)
    points = H.recursive_rollout([p, p])
    jets = H.expand_trajectory([p, p], points, 1.5)
    stage = jets.stages[1][1]
    @test stage.transition.inputs == [1, 2, 4]
    @test stage.transition.D2[1, :, :] ≈ [0 1 1; 1 2 1; 1 1 0]
    @test H.add_curvature!(zeros(4, 4), stage.transition.D2, stage.transition.inputs, [1.]) ≈
        [0 1 0 1; 1 2 0 1; 0 0 0 0; 1 1 0 0]
    @test stage.cost.H[1, 2] == .25
    b = jets.boundaries[2]
    V = H.Expansion(0., [1., 0., 0., 0.], zeros(4, 4))
    Q = H.compose(b.L, b.F, V)
    function actual(y)
        x, w, λ, wn, λn = y
        ψ = x * wn^2 + w * wn
        return wn^2 + λ * ψ + 1.5ψ^2
    end
    q = [points[1].x[1, end], .4, .3, .4, .3]
    @test Q.H ≈ ForwardDiff.hessian(actual, q) atol = 1e-12
    @test Q.g ≈ ForwardDiff.gradient(actual, q) atol = 1e-12
    v = [.2, .5, -.3, .6, -.7]
    @test dot(v, Q.H * v) ≈ (actual(q + 1e-4v) - 2actual(q) + actual(q - 1e-4v)) / 1e-8 atol = 1e-7
end

@testset "Bounds, active rows, saddle signs and radius/penalty rules" begin
    opts = (; ϵ1 = .02, ϵ2 = .2, κ = .25, Δ_max = 2., Δ_min = .01)
    @test H.radius_update(.99, 1., opts) == (true, 1.25)
    @test H.radius_update(1.15, 1., opts) == (true, 1.)
    @test H.radius_update(1.3, 1., opts) == (false, .75)
    @test H.radius_update(.7, 1., opts) == (false, .75)
    @test H.radius_update(NaN, .01, opts) == (false, .01)
    @test H.penalty_update(1., 12., 1., 2., 10.) == 6.
    @test H.penalty_update(1., 12., 1., .5, 10.) == 1.
    @test H.penalty_update(1., 12., 0., .5, 2.) == 2.
    @test H.penalty_update(1., -1., .1, .2, 2.) == 1.
    phase = HDDPPhase(zeros(2, 1); initial = w -> [0.], w = [0.], w_upper = [.2],
        dynamics = (x, u, w, k) -> x, stage_cost = (x, u, w, k) -> sum(abs2, u .- 2) + (w[1] - 1)^2,
        inequalities = (x, u, w, k) -> [sum(u) + x[1] - 1.], u_scale = [2., 3.])
    st, _, z = solve(RecursiveHDDP(phase); Δ_ini = 20.)
    @test st == :first_order_converged
    @test vec(only(z.phases).u) ≈ [.5, .5]
    @test only(z.phases).w ≈ [.2]
    @test sum(only(z.policy.phases).β) ≈ -1.
    @test z.violation < 1e-12
    flat = HDDPPhase(zeros(1, 1); initial = w -> [0.], dynamics = (x, u, w, k) -> x)
    status, trace, _ = solve(RecursiveHDDP(flat); Δ_min = 1.)
    @test status == :trust_region_failed
    @test only(trace).curvature == 0
    @test_throws ArgumentError solve(chain(); σ = 0.)
    @test_throws ArgumentError solve(chain(); ϵ2 = .001)
    @test_throws ArgumentError solve(chain(); record_policy = false, policy_file = "unused.toml")
    @test_throws ArgumentError RecursiveHDDP()
    @test_throws DimensionMismatch HDDPPhase(zeros(1, 2); initial = identity, dynamics = identity,
                                            u_lower = zeros(1, 1))
    @test_throws DimensionMismatch solve(RecursiveHDDP(HDDPPhase(zeros(1, 1); λ = [1.],
        initial = w -> [0.], dynamics = (x, u, w, k) -> x)))
end

@testset "Rejection, cancellation, and degeneracy" begin
    # J = u², ψ = u−1, σ = 1. At u = λ = 0, ER = 0 although ψ ≠ 0.
    # 予測変化量が相殺しても実行可能性の改善を検査する。
    p = HDDPPhase([0.;;]; initial = w -> [0.], λ = [0.],
        dynamics = (x, u, w, k) -> x + u, stage_cost = (x, u, w, k) -> u[1]^2,
        equalities = (x, w, xn, wn) -> x .- 1)
    st, t, z = solve(RecursiveHDDP(p); Δ_ini = 10.)
    @test st == :optimal
    @test first(t).ER ≈ 0. atol = 1e-14
    @test first(t).accepted && z.f < 1e-12
    @test only(z.phases).λ ≈ [-2.]
    for (cost, w, λ, eq) in (
            ((x, u, w, k) -> -u[1]^2, Float64[], Float64[], (x, w, xn, wn) -> Float64[]),
            ((x, u, w, k) -> u[1]^2, [0.], Float64[], (x, w, xn, wn) -> Float64[]),
            ((x, u, w, k) -> u[1]^2, Float64[], [0.], (x, w, xn, wn) -> [0.]))
        bad = HDDPPhase([0.;;]; w, λ, initial = w -> [0.],
            dynamics = (x, u, w, k) -> x, stage_cost = cost, equalities = eq)
        status, trace, _ = solve(RecursiveHDDP(bad); max_minor_iter = 1)
        @test !is_converged(status)
        @test only(trace).curvature <= 0.
    end
    # Trials outside a callback domain are rejected with the nominal law intact.
    # 試行点の定義域外エラー時に基準点と係数を上書きしない。
    restricted = HDDPPhase([0.;;]; initial = w -> [0.],
        dynamics = (x, u, w, k) -> u[1] > .25 ? throw(DomainError(u)) : x,
        stage_cost = (x, u, w, k) -> (u[1] - 1)^2)
    st, t, z = solve(RecursiveHDDP(restricted); max_minor_iter = 2)
    @test st == :max_iterations && isnothing(z.policy)
    @test all(row -> !row.accepted, t)
    @test last(t).Δ < first(t).Δ && only(only(z.phases).u) == 0.
end

include("recursive_time.jl")
include("recursive_pair.jl")
end
