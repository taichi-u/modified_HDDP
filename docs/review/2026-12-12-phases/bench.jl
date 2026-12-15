# From the repository root. A fresh results file is required.
# Uses only existing public entry points and the original four-control projector.
module MemoryMeasurements
using LinearAlgebra, Test, TOML
using HybridDifferentialDynamicProgramming
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const H = HybridDifferentialDynamicProgramming
const inputs = joinpath(pwd(),"data")
const native = :magnitude_relaxed_direction

function measure!(results, tag, f; repeats=3)
    value = f()
    times = Float64[]
    bytes = Int[]
    for _ in 1:repeats
        GC.gc()
        t = @timed f()
        push!(bytes, t.bytes)
        push!(times, t.time)
        @test value ≈ t.value rtol=1e-13
    end
    results[tag] = Dict("allocated_bytes"=>sort(bytes)[2], "seconds"=>sort(times)[2],
                        "min_bytes"=>minimum(bytes), "max_bytes"=>maximum(bytes),
                        "value"=>value)
    println(tag, "  ", results[tag])
    flush(stdout)
end

function replay(p)
    st, t, z = solve_reference(p; max_minor_iter=0, is_silent=true)
    return [z.x_all[:,end]; sum(z.u_all)]
end

function partial(p)
    st, t, z = solve_reference(p; max_minor_iter=2, is_silent=true)
    return [z.x_all[:,end]; sum(z.u_all); last(t,:cost)[2]]
end

function jac(m, x, q)
    df = dynamics_func_diff(m,x,q,0.,Float64[],H.DiffFxup(7,4,0,1))
    return [sum(df.dx); sum(df.du);sum(df.dxx); sum(df.dxu); sum(df.duu)]
end

function small_dual(n)
    v = repeat([.1,.2,-.4,.3, .8,.2,-.2,.2, 0.,0.,0.,0., 1.5,.5,.7,-1.1],n÷4)
    K = reshape(sin.(1.:24n),6,4n)
    b = ones(6)
    y = [.01,.03,-.02,.04,-.01,.02]
    return () -> begin
        value,z,res,Hess = Comparison.thrust_dual(y,v,K,b)
        [value, sum(z),norm(res),norm(Hess)]
    end
end

function run(output)
    ispath(output) && error("choose a fresh TOML file")
    BLAS.set_num_threads(1)
    results=Dict{String,Any}()
    @testset "Repeated allocation samples" begin
        for (name,C,tmax) in (("twobody_traj_iniguess001", TwoBodyProblem, 5.),
                ("twobodysundman_traj_optimal103", TwoBodySundman,.07),
                ("destiny_spiral_optimal203", DestinySpiral,.04))
            m=C(control_formulation=native,max_thrust=tmax)
            p=HDDP(m,load_trjdata_from_toml(joinpath(inputs,name*".toml")))
            x=copy(p.x0)
            q=[.5, .8, -.4, .1]
            tag=string(p.n_stage)
            measure!(results,"step-"*tag, () -> dynamics_func(m,x,q,NaN,Float64[]))
            measure!(results,"replay-"*tag, () -> replay(p))
            if p.n_stage==40
                measure!(results,"solve-two-40", () -> partial(p))
                measure!(results,"dual-12000",small_dual(12000))
            end
            measure!(results,"variations-"*tag, () -> jac(m,x,q))
        end
    end
    open(io->TOML.print(io, results; sorted=true),output,"w")
end
if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
