module AnalyticalComparisonChecks
using ..AnalyticalExamples, ..Comparison, Test
include("../../comparison/analytical.jl")

@testset "Shared analytical inputs / HDDP, legacy HDDP and multiple shooting" begin
    for id in analytical_ids
        @testset "$id" begin
            c = load_analytical_case(id)
            p = c.problem
            initial = deepcopy((p.x0, p.u_all_guess, p.λ, p.p))
            rows = compare_analytical(c)
            @test (p.x0, p.u_all_guess, p.λ, p.p) == initial
            @test map(r -> r.method, rows) == (:recursive_hddp, :legacy_hddp, :multiple_shooting)
            @test map(r -> r.status, rows) == (:optimal, :optimal, :solved)
            for r in rows
                @test r.terminal_inf <= 1e-10 && r.bound_violation <= 1e-10
                @test r.objective ≈ first(rows).objective atol = 1e-10
                @test r.control_delta_inf < 1e-7 && r.state_delta_inf < 1e-7
            end
        end
    end
    io = IOBuffer()
    analytical_comparison(["lqr"], io)
    lines = split(chomp(String(take!(io))), '\n')
    @test length(lines) == 4 && startswith(first(lines), "example,method,status,")
    @test all(line -> startswith(line, "lqr,"), lines[2:end])
    @test_throws ArgumentError analytical_comparison(["unknown"], io)
end
end
