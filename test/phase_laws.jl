function check_static_laws()
    # Zero nominal, no last-to-first coupling, sigma=1, inactive radii.
    # 初期値はゼロで信頼領域は非活性。第2相の全係数を手計算と照合する。
    # Phase 1: x₋=w₁+u₁, ψ₁=x₋-2w₂. Phase 2: x₂=2w₂, ψ₂=x₂+u₂+w₂-1.
    first = HDDPPhase(zeros(1, 1); initial = w -> w, w = [0.], λ = [0.],
        dynamics = (x, u, w, k) -> x + u, stage_cost = (x, u, w, k) -> (u[1]^2 + w[1]^2) / 2,
        phase_cost = (x, w, xn, wn) -> (w[1] + wn[1])^2/2, equalities = (x, w, xn, wn) -> x - xn)
    second = HDDPPhase(zeros(1, 1); initial = w -> 2w, w = [0.], λ = [0.],
        dynamics = (x, u, w, k) -> x + u + w, stage_cost = (x, u, w, k) -> (u[1]^2 + w[1]^2) / 2,
        equalities = (x, w, xn, wn) -> x .- 1)
    prob = RecursiveHDDP(first, second)
    status, t, z = solve(prob; σ = 1., Δ_ini = 100., max_minor_iter = 1)
    @test !isdefined(H, :Comparison)
    @test status == :max_iterations && only(t).accepted
    law = z.policy.phases[2]
    @test all(iszero, (only(law.ref.w), only(law.ref.λ), only(law.ref.u)))
    ulaw = [only(law.α), only(law.β), law.C[1, 1, 1], only(law.γ)]
    dual = [only(law.Aλ), law.Cλ[1, 1]]
    static = [only(law.Aw), only(law.Bw), only(law.Cw), only(law.Dw)]

    @test size(law.C, 2) == size(law.Cλ, 2) == 1
    @test ulaw ≈ [2, -2, -2, -1] / 3 atol = 1e-13
    @test dual ≈ [-1., 3.] atol = 1e-13
    @test static ≈ [3, 4, -1, 2] / 19 atol = 1e-13
    # λ₂ = 3w₂-1; u₂ = 1-3w₂. dJ/dw₂ = 19w₂-3-4x₋+w₁-2λ₁.
    # Substituting both equalities gives 2J=3w₁²-2w₁w₂+15w₂²-6w₂+1.
    a, b = z.phases

    @test [a.w; b.w; vec(a.u); vec(b.u); a.λ; b.λ] ≈ [3, 9, 15, 17, -15, -17] / 44 atol = 1e-13
    @test z.cost ≈ 17 / 88 atol = 1e-13
    @test z.f < 1e-13
    @test only(t).ρ ≈ 1. atol = 1e-13
    st, trace, res = solve(prob; σ = 1., Δ_ini = 100.)
    @test st == :optimal && length(trace) == 2
    @test res.cost ≈ 17 / 88 atol = 1e-13
end

@testset "Closed-form phase laws, Eqs. 34, 48 and 52" begin
    check_static_laws()
end
