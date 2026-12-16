# Run the same synthetic tangent and six multipliers at 6f3403b and HEAD.
module PolicyMemory
using LinearAlgebra, TOML, Test, HybridDifferentialDynamicProgramming
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const H=HybridDifferentialDynamicProgramming
function bench_law(log)
    ispath(log) && throw(ArgumentError("choose a new report path"))
    BLAS.set_num_threads(1)
    n=12000
    A=[.95*Matrix{Float64}(I,7,7) reshape(sin.(1.:28),7,4)*.05]
    J=repeat(A,1,1,n)
    z=Trajectory(zeros(7,n+1),zeros(4,n),zeros(6),Float64[])
    W=Matrix{Float64}(I,7,6)
    P=Matrix{Float64}(I,7,7)
    f()=Comparison.linearized_policy((a,b,c,d,k)->nothing,z,J,ones(7),P,W,1,:forward,true)
    probe=f()
    println("law sum ",sum(probe.α_all)," ",sum(probe.β_all)," ",sum(probe.γ_all))
    records=Dict("snapshot"=>Base.summarysize(probe),"n"=>n,"checksum"=>[sum(probe.α_all),sum(probe.β_all),sum(probe.γ_all)],"allocated"=>Int[],"time"=>Float64[])
    for i in 1:3
        GC.gc()
        x=@timed f()
        @test x.value.γ_all==probe.γ_all
        push!(records["allocated"],x.bytes)
        push!(records["time"],x.time)
    end
    println("law benchmark ",records)
    open(io->TOML.print(io,records;sorted=true),log,"w")
    return probe
end

if abspath(PROGRAM_FILE)==@__FILE__
    bench_law(only(ARGS))
end
end
