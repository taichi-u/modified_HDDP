# Repeat an actual small HDDP backward pass, without growing a convergence trace.
# Report private bytes only when Windows exposes PROCESS_MEMORY_COUNTERS_EX.
module NativeMemoryCheck
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
const H=HybridDifferentialDynamicProgramming
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))

function private_bytes()
    @static if Sys.iswindows() && Sys.WORD_SIZE==64
        process = ccall((:GetCurrentProcess,"kernel32"), stdcall, Ptr{Cvoid}, ())
        info = zeros(UInt64,10)
        info[1] = sizeof(info)
        ok = ccall((:GetProcessMemoryInfo,"psapi"), stdcall, Cint,
            (Ptr{Cvoid},Ptr{UInt64},UInt32),process,info,sizeof(info))
        iszero(ok) && error("GetProcessMemoryInfo failed")
        return Int(info[end])
    else
        return -1
    end
end

function passes(n)
    data = load_trjdata_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/iniguess001.toml"))
    prob = HDDP(LQR(),data)
    _,_,z = solve(prob;max_minor_iter=0,is_silent=true)
    m = prob.n_stage
    opt = (; trust_region=(; κ_easy=1e-3,λ_max=1e25,max_iter=1000,ϵ_svd=1e-8,
                            scaling_for_λ=10.,nearly_zero=1e-15),
            backward=(; is_silent_quadprog=true,near_zero_s=1e-20,safe_guard_param=1e3))
    dif = Differentials(H.DiffFxup(2,1,1,m),H.DiffLxup(2,1,1,m),H.Diffϕx(2),
        H.DiffGxup(2,1,1,1,m),H.Diffψx(2,2))
    Comparison.forward_sweep_diff(prob,z,dif,opt)
    args = (prob,Comparison.OSQP.Model(),z,zeros(2,m+1),dif,.1,zeros(2,m+1),
        H.DiffVxλ(2,2,m),ControlPolicy(zeros(1,m),zeros(1,2,m),zeros(1,2,m)),zeros(2),opt)
    function block(count)
        s = 0.
        for _ in 1:count
            st,_,_,k,dl=Comparison.backward_sweep(args...)
            @assert st == :backward_success
            s += sum(k.α_all)+sum(k.β_all)+sum(k.γ_all)+sum(dl)
        end
        return s/count
    end
    baseline = block(12)
    records=Dict{String,Any}("stages"=>m,"checksum"=>baseline)
    for k in 0:4
        if k>0
            sample = @timed block(n)
            @test isapprox(sample.value,baseline;rtol=1e-12)
            records["block_bytes_$k"] = sample.bytes
        end
        GC.gc(true)
        GC.gc(true)
        records["private_$k"]=private_bytes()
        records["live_$k"]=Base.gc_live_bytes()
        println("native n=",m*n*k," private=",records["private_$k"]," Julia live=",records["live_$k"])
        flush(stdout)
    end
    records["qp_solves"]=m*n*4
    records["private_delta"]=records["private_4"]-records["private_0"]
    return records
end
function run(output)
    ispath(output) && error("choose a fresh output file")
    BLAS.set_num_threads(1)
    private_bytes()
    Base.gc_live_bytes()
    @testset "Repeated LQR backward pass" begin
        passes(80)
        result=passes(160)
        open(io->TOML.print(io,result;sorted=true),output,"w")
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
