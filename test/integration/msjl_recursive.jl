module RecursiveMSJLChecks
using HybridDifferentialDynamicProgramming, Test, TOML, LinearAlgebra
const H = HybridDifferentialDynamicProgramming
const root = joinpath(@__DIR__, "../../examples/missions/case001")
const cfg, ini, sup = joinpath.(root, ("config001.toml", "iniguess001.toml", "hddp001.toml"))

@testset "An unsuccessful sweep leaves a gap in the single-phase metrics" begin
    trace = H.MVHistory()
    for i in 1:3
        push!(trace, :update, i, i == 3)
        push!(trace, :cost, i, 10.0 - i)
        i == 2 || push!(trace, :kkt_residual, i, i / 10)
    end
    mktempdir() do dir
        path = joinpath(dir, "convergence.csv")
        H.write_convergence(path, trace)
        rows = split.(readlines(path)[2:end], ',')
        @test first.(rows) == ["1", "2", "3"]
        @test [r[5] for r in rows] == ["0.1", "NaN", "0.3"]
        @test [r[10] for r in rows] == ["false", "false", "true"]
    end
end

@testset "順逆2相・質量と時間の接続 / MSJL signed arcs with recursive HDDP" begin
    c = load_msjl_case(cfg, ini, sup)
    @test c.problem isa RecursiveHDDP
    @test c.arcs[1].names == ["duration", "mass"]
    @test c.arcs[2].names[3:end] == "match_" .* collect(H.STATE_KEYS)
    @test c.options.optimality.kkt_residual == 1e-8
    @test last(c.problem.phases).direction == :backward
    @test H.cartesian_thrust(c.arcs[2].model, c.arcs[2].u) .* c.arcs[2].force ≈
        [.05 .21; -.19 -.04; .08 .25]
    st, trace, z = solve(c.problem; c.options...)
    @test is_converged(st) && z.method == :recursive_hddp
    @test first(trace).primal_feasibility >= 4e-5
    @test z.residual_inf <= 1e-10 && z.optimality.kkt_residual <= 1e-8
    @test z.cost < 1e-17
    a, b = z.phases
    @test 1e6 .* [a.w[1], b.w[1]] ≈ [3600., 3600.] atol = 2e-4
    @test a.x[:, end] ≈ b.x[:, 1] atol = 2e-10
    @test 1000a.x[7, 1] ≈ 1000. atol = 1e-6
    F = [.1 .23 .05 .21; .2 .14 -.19 -.04; .01 -.07 .08 .25]
    mf = 1000. - sum(norm, eachcol(F)) * 1800 / (9.81 * 2000)
    @test 1000b.x[7, end] ≈ mf atol = 1e-6
    @test all(p -> all(diff(p.x[7, :]) .< 0), z.phases)
    @test all(z.phases[i].u == p.u for (i, p) in enumerate(c.problem.phases))
    before = deepcopy((c.extra, c.guess))
    mktempdir() do tmp
        out = joinpath(tmp, "result")
        files = save_msjl_result(c, st, trace, z, out)
        @test before == (c.extra, c.guess)
        @test_throws ArgumentError save_msjl_result(c, st, trace, z, out)
        @test_throws ArgumentError save_msjl_result(c, :max_iterations, trace, z, out * "2")
        @test length(readlines(files.states)) == 7
        @test length(readlines(files.thrust)) == 5
        @test length(readlines(files.convergence)) == length(trace) + 1
        d = TOML.parsefile(files.supplement)
        @test d["diagnostics"]["status"] == string(st)
        @test abs(d["diagnostics"]["mass_balance_error_kg"]) < 1e-9
        @test d["diagnostics"]["returned_point"]["kkt_residual"] == z.optimality.kkt_residual
        @test [r["accepted"] for r in d["history"]] == [r.accepted for r in trace]
        @test d["trajectory"][2]["w"] == b.w
        @test d["trajectory"][2]["et_s"][1] ≈ 800003600. atol = 2e-4
        @test TOML.parsefile(files.guess)["phase"][2]["tof_back"] ≈ -3600. atol = 2e-4
        newcase = load_msjl_case(cfg, files.guess, files.supplement)
        for (p, q) in zip(newcase.problem.phases, z.phases)
            @test p.w ≈ q.w atol = 1e-15
            @test p.λ == q.λ && p.u == q.u
        end
        replay = last(solve(newcase.problem; max_minor_iter = 0))
        @test replay.residual ≈ z.residual atol = 1e-13
        @test replay.phases[2].x ≈ b.x atol = 1e-13
        saved = load_policy_from_toml(joinpath(out, "hddp-policy.toml"))
        @test H.recursive_policy_data(saved) == H.recursive_policy_data(z.policy)
        @test size(saved.phases[2].C) == (4, 9, 2)
        @test replay_policy(c.problem, saved).residual_inf < 1e-9
        empty_result = solve(c.problem; max_minor_iter = 0)
        files0 = save_msjl_result(c, empty_result..., joinpath(tmp, "zero"))
        @test !isfile(joinpath(tmp, "zero", "hddp-policy.toml"))
        @test length(readlines(files0.convergence)) == 1
        @test TOML.parsefile(files0.supplement)["diagnostics"]["quality"] == "infeasible"
    end
end

@testset "Signed transfer remains feasible under small mass perturbations" begin
    config, extra = TOML.parsefile(cfg), TOML.parsefile(sup)
    for delta_kg in (-1e-8, 1e-8)
        guess = TOML.parsefile(ini)
        guess["phase"][1]["state_node"][7] += delta_kg
        c = H.recursive_msjl_case(config, guess, extra, basename(ini))
        st, _, z = solve(c.problem; c.options...)
        @test is_converged(st)
        @test z.residual_inf <= 1e-10 && z.optimality.kkt_residual <= 1e-8
        @test z.cost < 1e-17
        @test [1e6 * phase.w[1] for phase in z.phases] ≈ [3600., 3600.] atol = 2e-4
    end
end

@testset "Link signs, configuration errors and solver isolation" begin
    config = TOML.parsefile(cfg)
    guess = TOML.parsefile(ini)
    extra = TOML.parsefile(sup)
    make(d) = H.recursive_msjl_case(config, guess, d, "iniguess001.toml")
    for change in (d -> d["link"][1]["to"] = 1, d -> d["link"][1]["continuity"] = ["speed"],
            d -> d["link"][1]["continuity"] = ["mass", "mass"], d -> empty!(d["link"]),
            d -> d["solver"]["algorithm"] = "projected", d -> d["solver"]["storage"] = "bad",
            d -> d["phase"][2]["direction"] = "forward", d -> d["phase"][1]["free_duration"] = 1,
            d -> d["phase"][2]["free_initial_mass"] = true, d -> d["phase"][2]["unknown"] = true,
            d -> d["phase"][2]["mass_bounds_kg"] = [-1., 10.], d -> d["phase"][1]["w_scale"] = [1.])
        d = deepcopy(extra)
        change(d)
        @test_throws ArgumentError make(d)
    end
    d = deepcopy(extra)
    d["link"][1]["continuity"] = ["time"]
    d["phase"][2]["free_epoch"] = true
    d["phase"][2]["free_anchor_state"] = ["x", "vx"]
    d["phase"][2]["optimize_controls"] = true
    d["solver"]["storage"] = "recompute"
    c = make(d)
    @test c.options.workspace.storage == :recompute
    @test c.arcs[2].names == ["epoch", "duration", "x", "vx", "mass"]
    @test c.problem.phases[2].u_lower != c.problem.phases[2].u_upper
    @test only(last(solve(c.problem; max_minor_iter = 0)).residual) ≈ -30 / 1e6
    for left in ("forward", "backward"), right in ("forward", "backward")
        c = make(extra)
        a, b = c.arcs
        a = merge(a, (; forward = left == "forward"))
        b = merge(b, (; forward = right == "forward"))
        ψ = H.link_residual(a, b, nothing, only(c.connections), ones(7), a.w, ones(7), b.w)
        @test last(ψ) ≈ (-7200 + (a.forward ? 3580 : 0) + (b.forward ? 0 : 3590)) / 1e6
    end
    fuel = load_msjl_case(cfg, ini, joinpath(root, "fuel.toml"))
    st, t, z = solve(fuel.problem; max_minor_iter = 0)
    @test st == :max_iterations && isempty(t)
    @test z.cost ≈ .05 * 1000 * sum(p.x[7, 1] - p.x[7, end] for p in z.phases) atol = 1e-13
end
end
