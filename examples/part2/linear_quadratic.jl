# Part 2, §4, Eqs. (14)–(17). Unit steps, three axes and a free 6D match state.
# 単位時間ステップを各相5区間。第2相の入口状態6成分を静的変数にする。
using HybridDifferentialDynamicProgramming, LinearAlgebra

function paper_lq()
    dynamics(x, u, w, k) = [x[1:3] + x[4:6]; x[4:6] + u]
    stage_cost(x, u, w, k) = dot(u, u)
    first = HDDPPhase(zeros(3, 5); dynamics, stage_cost, initial = w -> ones(6),
        λ = zeros(6), equalities = (x, w, xn, wn) -> xn - x)
    second = HDDPPhase(zeros(3, 5); dynamics, stage_cost, initial = identity, w = zeros(6),
        λ = zeros(3), equalities = (x, w, xn, wn) -> x[1:3] - [1., -1., 0.])
    return RecursiveHDDP(first, second)
end

function exact_lq()
    # r₁₁ = r₁ + 10v₁ + Σ(10-k)uₖ. The minimum norm solution is parallel to the weights.
    # 終端位置の線形制約から最小ノルムの解を直接計算する。
    weights = collect(9.:-1.:0.)
    u = [-10., -12., -11.] * weights' / dot(weights, weights)
    x = ones(6, 11)
    for k in 1:10
        x[:, k + 1] = x[:, k] + [x[4:6, k]; u[:, k]]
    end
    return (; x, u, cost = 365 / 285)
end

if abspath(PROGRAM_FILE) == @__FILE__
    st, history, solution = solve(paper_lq(); Δ_ini = 1e4, σ = 0.001,
        optimality = joinpath(@__DIR__, "optimality.toml"))
    @show st count(row -> row.accepted, history) solution.cost solution.optimality
    @assert st == :optimal && abs(solution.cost - exact_lq().cost) < 1e-11
end
