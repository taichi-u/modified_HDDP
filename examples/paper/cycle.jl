# Part 1 p.33, footnote f. A synthetic two-phase test with a closing link.
# 初相への依存を含む循環境界の検算。論文の数値例とは別に構成した問題。
using HybridDifferentialDynamicProgramming

function cycle_case()
    return RecursiveHDDP([HDDPPhase([.1 .2]; w = [.15], λ = [-.1], initial = w -> 2w,
        dynamics = (x, u, w, k) -> x + u + k * w,
        stage_cost = (x, u, w, k) -> sum(abs2, u) + sum(abs2, x) + sum(abs2, w),
        phase_cost = (x, w, xn, wn) -> (x[1] - wn[1])^2 + (w[1] + xn[1])^2,
        equalities = (x, w, xn, wn) -> x - xn .- i) for i in 1:2])
end
