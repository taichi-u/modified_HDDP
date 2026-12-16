# Check the recorded benchmarks. No hardware-specific timing thresholds.
using Test, TOML, LinearAlgebra

function compare_memory(dir=joinpath(@__DIR__,"results","memory"))
    readcase(file) = TOML.parsefile(joinpath(dir, file*".toml"))
    before = readcase("before")
    @testset "Value parity and median cumulative allocations ($label)" for label in ("after","final")
        after=readcase(label)
        @test keys(before) == keys(after)
        @test length(before) == 11
        for key in sort(collect(keys(before)))
            a, b = before[key], after[key]
            @test a["value"] ≈ b["value"] rtol=1e-12 atol=1e-13
            @test b["allocated_bytes"] < a["allocated_bytes"]
            println(key,"   max abs diff=",norm(a["value"]-b["value"],Inf),
                "   allocation ratio=",b["allocated_bytes"]/a["allocated_bytes"])
        end
    end
    @testset "Feedback workspace at fixed horizon" begin
        a,b=readcase("law-before"),readcase("law-after")
        @test a["checksum"] ≈ b["checksum"] atol=1e-12
        @test a["n"] == b["n"] == 12000
        @test a["snapshot"] == b["snapshot"]
        @test maximum(b["allocated"]) < minimum(a["allocated"])
    end
    @testset "Size of saved controller and operating point" begin
        for case in values(readcase("long-policy"))
            @test case["gamma_shape"][3] == case["intervals"]
            @test case["toml_bytes"] > case["snapshot_bytes"] > 0
        end
    end
    @testset "Windows x64 private commit after repeated OSQP calls" begin
        a, b = readcase("native-before-long"), readcase("native-after-long")
        @test a["qp_solves"] == b["qp_solves"] == 24960
        @test a["checksum"] ≈ b["checksum"] rtol=1e-12
        for m in (a,b)
            @test m["private_0"] > 0
            @test m["private_delta"] == m["private_4"] - m["private_0"]
        end
        @test b["private_delta"] < a["private_delta"]
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) ? compare_memory() : compare_memory(only(ARGS))
end
