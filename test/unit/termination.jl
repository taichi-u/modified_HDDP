module TerminationChecks
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
const H = HybridDifferentialDynamicProgramming
const data = joinpath(@__DIR__, "../..", "data")

function scalar(; initial = w -> [0.], cost = u -> (u - 1)^2, other...)
    return RecursiveHDDP(HDDPPhase([0.;;]; initial, dynamics = (x,u,w,k) -> x + u,
        stage_cost = (x,u,w,k) -> cost(u[1]), other...))
end

@testset "Reason, quality and the five independent KKT tolerances" begin
    @test all(is_converged, (:optimal, :first_order_converged))
    @test !any(is_converged, (:criteria_met, :feasible, :max_iterations,
                              :trust_region_failed, :numerical_failure, :solved))
    limits = H.quality_settings((;), .25, .25, 0.)
    errors = fill(.25, 5)
    m = H.kkt_metrics(-.125, errors..., 1.)
    @test H.stop_test(m, nothing, limits, .125)
    @test !H.stop_test(m, nothing, limits, prevfloat(.125))
    for i in 1:5
        failure = copy(errors)
        failure[i] = nextfloat(.25)
        r = H.kkt_metrics(.125, failure..., 1.)
        @test !H.stop_test(r, nothing, limits, .125)
        @test H.stop_test(r, (; expected_reduction = .125), limits, .125)
        @test r.kkt_residual == nextfloat(.25)
        report = H.termination_report(:criteria_met, :none, nothing, limits,
            r.equality_feasibility, r.inequality_feasibility, r, true)
        @test report.status == (i <= 2 ? :criteria_met : :feasible)
        @test report.quality == (i <= 2 ? :infeasible : :feasible)
        @test report.second_order == :not_checked
    end
    for bad in ((; typo = 0.), (; stationarity = false), (; stationarity = -1.),
                (; dual_feasibility = Inf), (; equality_feasibility = NaN), (; complementarity = true))
        @test_throws ArgumentError solve(scalar(); quality = bad)
    end
    # The initial point is feasible but ∂J/∂u = -2. It is not a first-order solution.
    # 制約を満たしても初期点の目的勾配が残る。停止条件の緩和と品質を分ける。
    st, t, z = solve(scalar(); optimality = (; kkt_residual = 10.))
    @test st == z.quality == :feasible
    @test z.termination_reason == only(t).decision == z.policy.outcome == :criteria_met
    @test z.optimality.stationarity == 2. && !is_converged(st)
    st, t, z = solve(scalar(); max_minor_iter = 0)
    @test isempty(t) && isnothing(z.optimality) && isnothing(z.policy)
    @test st == z.termination_reason == :max_iterations && z.quality == :feasible
    st, t, z = solve(scalar(); max_minor_iter = 1, Δ_ini = 5., record_policy = false)
    @test st == z.termination_reason == :max_iterations && z.quality == :optimal
    @test only(t).accepted && isnothing(z.policy)
    @test only(t).stationarity == 2. && z.optimality.stationarity < 1e-14
    @test z.second_order == :passed
    st, t, z = solve(scalar(; cost = u -> 0.); optimality = (; stationarity = 0.))
    @test st == :first_order_converged && z.second_order == :failed
    st, t, z = solve(scalar(; cost = u -> 0.); Δ_min = 1.)
    @test st == z.termination_reason == :trust_region_failed
    @test z.quality == :first_order_converged && z.failure_reason == :nonfinite_ratio
    st, _, z = solve(scalar(; u_lower = [0.], u_upper = [0.]))
    @test st == :first_order_converged && z.second_order == :unverified
    @test z.optimality.minimum_reduced_eigenvalue == Inf
    @test H.box_violation([0., 2.], [-1., 0.], [1., 1.]) == 1.
    @test H.box_violation([-2., 0.], [-1., 0.], [1., 1.]) == 1.
    # Small scaled sweep gradient but large unscaled stationarity / スケールで隠れた勾配
    st, t, z = solve(scalar(; u_scale = [1e-6]); Δ_ini = 1e-6, Δ_min = 1e-6,
        tol_optimal = 1e-8, tol_stationarity = 1e-5, cutoff = 0., max_minor_iter = 1)
    @test !is_converged(st) && first(t).stationarity == 2.
    @test first(t).sweep_stationarity < 1e-5 && abs(first(t).ER) < 1e-8
end

@testset "Separate equality and inequality limits, numerical failure" begin
    eq = (x,w,xn,wn) -> x .+ 2.
    p = scalar(; λ = [0.], equalities = eq, inequalities = (x,u,w,k) -> [u[1] + .25])
    for (e, i, expected) in ((2., .25, :feasible), (1., .25, :criteria_met), (2., .2, :criteria_met))
        st, t, z = solve(p; quality = (; equality_feasibility = e, inequality_feasibility = i),
            optimality = (; equality_feasibility = 2., inequality_feasibility = .25))
        @test st == expected && length(t) == 1
        @test z.optimality.primal_feasibility == z.optimality.equality_feasibility == 2.
        @test z.optimality.inequality_feasibility == .25
    end
    st, t, z = solve(scalar(; initial = w -> [NaN]))
    @test st == z.termination_reason == :numerical_failure && isempty(t)
    @test z.quality == :unknown && isnothing(z.optimality) && isempty(z.phases)
    st, t, z = solve(scalar(; inequalities = (x,u,w,k) -> [-Inf]))
    @test st == :numerical_failure && z.quality == :unknown && isempty(t)
    st, t, z = solve(scalar(; cost = sqrt))
    @test st == :numerical_failure && z.quality == :feasible
    @test !is_converged(st) && isnothing(z.optimality) && isempty(t)
    @test_throws DimensionMismatch solve(scalar(; equalities = eq))
end

@testset "Legacy and native adapter, policy and result TOML" begin
    p = HDDP(LQR(), load_trjdata_from_toml(joinpath(data, "lqr_traj_iniguess001.toml")))
    @test H.legacy_violation(LQR(max_thrust = 0.), [1e-6;;], [1e-12;;]) == 1e-6
    st, t, z = solve(p; optimality = (; dual_feasibility = 0.), is_silent = true)
    @test st == z.termination_reason == z.policy.outcome == :criteria_met
    @test z.quality == :infeasible && z.optimality.equality_feasibility == 10.
    @test last(t, :decision)[2] == "criteria_met"
    st, t, z = solve(p; is_silent = true, max_minor_iter = 1, trust_region = (; λ_max = 0.))
    @test st == :numerical_failure && z.failure_reason == :max_lambda
    @test isnothing(z.optimality) && z.quality == :infeasible
    dir = joinpath(data, "msjl")
    mktempdir() do tmp
        for suffix in ("", "-native")
            cfg = joinpath(dir, "config$(suffix)001.toml")
            input = joinpath(dir, "iniguess001.toml")
            doc = TOML.parsefile(joinpath(dir, "hddp$(suffix)001.toml"))
            doc["optimality"] = Dict("dual_feasibility" => 0.)
            doc["quality"] = Dict("equality_feasibility" => 1e-14, "inequality_feasibility" => 1e-10,
                                  "stationarity" => 1e-9, "complementarity" => 1e-10)
            file = joinpath(tmp, "case.toml")
            open(io -> TOML.print(io, doc), file, "w")
            c = load_msjl_case(cfg, input, file)
            st, t, z = solve(c.problem; c.options...)
            @test st == :criteria_met && z.quality == :infeasible
            @test z.quality_tolerances.stationarity == 1e-9
            @test z.optimality.equality_feasibility > z.quality_tolerances.equality_feasibility
            dest = joinpath(tmp, "out" * suffix)
            files = save_msjl_result(c, st, t, z, dest)
            d = TOML.parsefile(files.supplement)["diagnostics"]
            @test d["status"] == d["termination_reason"] == "criteria_met"
            @test d["quality"] == "infeasible" && d["second_order"] == "not_checked"
            @test d["returned_point"]["stationarity"] == z.optimality.stationarity
            @test d["quality_tolerances"]["stationarity"] == 1e-9
            @test d["criteria"] == doc["optimality"]
            @test load_policy_from_toml(joinpath(dest, "hddp-policy.toml")).outcome == :criteria_met
            @test load_msjl_case(cfg, files.guess, files.supplement).options == c.options
            @test st == z.status
            @test_throws ArgumentError save_msjl_result(c, :optimal, t, z, joinpath(tmp, "wrong" * suffix))
        end
        file = joinpath(tmp, "criteria-policy.toml")
        st, _, z = solve(scalar(); optimality = (; dual_feasibility = 0.), policy_file = file)
        @test st == :feasible && load_policy_from_toml(file).outcome == :criteria_met
    end
end
end
