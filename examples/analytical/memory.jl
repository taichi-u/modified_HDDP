# Run each storage mode in a separate Julia process. The optional third argument
# points to the previous revision's src directory / 旧版比較は src を明示する。
using LinearAlgebra, Statistics
if length(ARGS) == 3
    include(abspath(ARGS[3], "HybridDifferentialDynamicProgramming.jl"))
else
    using HybridDifferentialDynamicProgramming
end
using .HybridDifferentialDynamicProgramming
const H = HybridDifferentialDynamicProgramming
BLAS.set_num_threads(1)

function analytic_case(N)
    # The quadratic running cost is nonnegative and zero only at u = 0.
    # Six full-rank terminal rows, zero terminal residual at zero control.
    # 非負の二次費用と独立な終端6条件。解析解は全区間 u = 0。
    function step(x, u, w, k)
        s = isodd(k) ? 1. : -1.
        return x + [u; s * u[1]; s * u[2]; sum(abs2, u)] / sqrt(N)
    end
    p = HDDPPhase(zeros(4, N); initial = w -> zeros(7), dynamics = step, λ = zeros(6),
        equalities = (x, w, xn, wn) -> x[1:6],
        stage_cost = (x, u, w, k) -> sum(abs2, u) / 2)
    return RecursiveHDDP(p)
end

function measure(N, mode, repeats)
    prob = analytic_case(N)
    opts = mode == :before ? (;) : (; workspace = HDDPWorkspace(storage = mode))
    points = H.recursive_rollout(prob.phases)
    jets = mode == :before ? H.expand_trajectory(prob.phases, points, 1., :paper) :
        H.expand_trajectory(prob.phases, points, 1., :paper, opts.workspace)
    retained = Base.summarysize(jets)
    d2 = mode == :recompute ? 0 : sum(sizeof(s.transition.D2) for s in only(jets.stages))
    jets = nothing
    times, bytes = Float64[], Int[]
    for i in 1:repeats
        GC.gc()
        t = @timed solve(prob; max_minor_iter = 1, record_policy = false, opts...)
        st, trace, z = t.value
        @assert st == :optimal && length(trace) == 1
        @assert z.cost == z.residual_inf == z.optimality.kkt_residual == 0.
        @assert all(iszero, only(z.phases).u)
        push!(times, t.time)
        push!(bytes, t.bytes)
    end
    println(join((mode, N, repeats, d2, retained, median(times), median(bytes), Int(Sys.maxrss()),
                  "optimal", 0, 0, 0), ','))
    flush(stdout)
end

mode = Symbol(ARGS[1])
(mode == :before) == (length(ARGS) == 3) || error("use before N OLD_SRC, store N, or recompute N")
measure(16, mode, 1)
measure(parse(Int, ARGS[2]), mode, 3)
