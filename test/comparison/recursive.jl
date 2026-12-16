@testset "Recursive HDDP against independent methods" begin
    H = HybridDifferentialDynamicProgramming
    @testset "Matching three phases against analytic and shooting solutions" begin
        arcs = [ShootingPhase(LQR(cu = weight, a_mat = Matrix{Float64}(I, 2, 2), b_mat = [0., 1.]),
                              zeros(1, 1); direction)
                for (weight, direction) in zip((1., 2., 4.), (:forward, :backward, :forward))]
        nodes = [[0., 0.], [0., StaticParameter(:v1, 0.)], [0., StaticParameter(:v2, 0.)], [0., 1.]]
        ms, _, ref = solve_shooting(MultiPhaseProblem(arcs, nodes); is_silent = true)
        st, t, z = solve(chain(); Δ_ini = 20.)
        @test ms == :solved && st == :optimal
        @test first(t).ρ ≈ 1
        @test first(t).f ≈ 1 / 3
        @test z.f < 1e-12
        @test z.cost ≈ 4 / 7 atol = 1e-12
        @test z.cost ≈ ref.cost atol = 1e-10
        @test [only(p.u) for p in z.phases] ≈ [4, 2, 1] / 7 atol = 1e-12
        @test [only(p.u) for p in z.phases] ≈ [only(p.u_all) for p in ref.phases] atol = 1e-7
        @test [only(p.w) for p in z.phases[2:3]] ≈ ref.p atol = 1e-7
        @test [only(p.λ) for p in z.phases] ≈ fill(-8 / 7, 3)
    end

    @testset "Single-phase MSJL, identical starting commands" begin
        dir = joinpath(@__DIR__, "../../examples/missions/two_arc_rendezvous")
        for suffix in ("", "-native")
            c = H.load_msjl_case(joinpath(dir, "config" * suffix * "001.toml"),
                joinpath(dir, "iniguess001.toml"), joinpath(dir, "hddp" * suffix * "001.toml"))
            p = c.problem
            cartesian = isempty(suffix)
            u_scale = cartesian ? fill(p.model.params.max_thrust, 3) : [.1, 1., 1., 1.]
            λ_scale = cartesian ? [fill(1e5, 3); fill(100., 3)] : [fill(1000., 3); ones(3)]
            options = cartesian ? (;) : (; Δ_ini = .2, ϵ2 = .5)
            prob = RecursiveHDDP(p; u_scale, λ_scale)
            status, trace, z = solve(prob; options..., tol_feasible = 1e-11)
            st, _, original = cartesian ? solve(p; c.options..., tol_feasible = 1e-11) :
                solve_projected(p; is_silent = true, tol_feasible = 1e-11)
            @test is_converged(status) && (cartesian ? is_converged(st) : st == :solved)
            @test z.f < 1e-11
            @test z.violation < 1e-10
            @test last(trace).curvature > 0
            @test maximum(abs, only(z.phases).u - original.u_all) < (cartesian ? 1e-8 : 2e-6)
            @test abs(only(z.phases).x[7, end] - original.x_all[7, end]) * p.model.params.msf < 1e-6
            @test size(only(z.policy.phases).α) == (cartesian ? 3 : 4, 2)
        end
    end
end
