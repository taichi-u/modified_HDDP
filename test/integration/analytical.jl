module AnalyticalInputChecks
using ..AnalyticalExamples
using Test, LinearAlgebra
include("../../examples/analytical/run.jl")

@testset "Analytical examples / Common inputs, policies and restarts" begin
    @test !isdefined(@__MODULE__, :Comparison)
    @test analytical_main(["--list"]) == :listed
    @test_throws ArgumentError analytical_paths("../lqr")
    @test_throws ArgumentError analytical_main(["--example", "lqr"])
    @test Set(analytical_ids) == Set(("lqr", "bounded_lqr", "double_integrator"))
    for id in analytical_ids
        @testset "$id" begin
            paths = analytical_paths(id)
            c = load_analytical_case(id)
            p = c.problem
            @test p.x0 == [-10., 0.] && p.u_all_guess == zeros(1, 39)
            @test p.model.params.a_mat == [1. .15; 0. 1.]
            @test p.model.params.b_mat == [0., .25]
            @test p.model.params.xf_target == zeros(2)
            p.x0[1] = 0.
            @test load_analytical_case(id).problem.x0[1] == -10.
            mktempdir() do tmp
                base = joinpath(tmp, "run")
                st, t, z = analytical_main(["--example", id, base])
                @test st == :optimal && z.method == :recursive_hddp
                @test_throws ArgumentError analytical_main(["--example", id, base])
                @test all(f -> read(f) == read(joinpath(base, basename(f))), paths)
                saved = joinpath(base, "result")
                d = TOML.parsefile(joinpath(saved, "hddp-result.toml"))
                @test d["method"] == "recursive_hddp" && d["status"] == "optimal"
                @test d["checks"] == length(t[:update])
                @test d["objective"] ≈ last(t, :cost)[2] atol = 1e-12
                @test d["primal_feasibility"] <= 1e-10
                @test d["kkt_residual"] == z.optimality.kkt_residual
                @test stack(d["states"]) == z.x_all && stack(d["controls"]) == z.u_all
                @test d["lagrange_multiplier"] == z.λ
                @test norm(d["terminal_residual"], Inf) <= 1e-10
                policy = load_policy_from_toml(joinpath(saved, d["policy_file"]))
                @test policy.α_all == z.policy.α_all && policy.β_all == z.policy.β_all
                @test policy.γ_all == z.policy.γ_all
                restart = [paths[1], joinpath(saved, "iniguess001.toml"), paths[3]]
                @test_throws ArgumentError analytical_main([restart..., saved])
                st2, _, z2 = analytical_main([restart..., joinpath(base, "restart")])
                @test st2 == :optimal && z2.x_all == z.x_all && z2.u_all == z.u_all
            end
        end
    end
    cfg, guess, options = analytical_paths("lqr")
    mktempdir() do tmp
        file = joinpath(tmp, "config001.toml")
        for (key, value) in (("A", [[1., 2.]]), ("cu", -1.), ("B", [0., Inf]),
                             ("model", "unknown"), ("unknown", 1), ("title", ""))
            d = TOML.parsefile(cfg)
            d[key] = value
            open(io -> TOML.print(io, d), file, "w")
            @test_throws ArgumentError read_analytical_case(file, guess, options)
        end
        d = TOML.parsefile(cfg)
        d["max_thrust"] = .9
        d["xf_target"] = [1., -1.]
        open(io -> TOML.print(io, d), file, "w")
        p = read_analytical_case(file, guess, options).problem
        @test p.model.params.max_thrust == .9 && p.model.params.xf_target == [1., -1.]
    end
end
end
