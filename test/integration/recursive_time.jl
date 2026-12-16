@testset "Signed two-body flow with mixed time derivatives and no leak" begin
    model = TwoBodyProblem(μ = 0., lsf = 1., tsf = 1., msf = 1., g0 = 1., isp = 1.,
                           max_thrust = 1., control_formulation = :magnitude_relaxed_direction)
    for direction in (:forward, :backward)
        F = TwoBodyMap(model, 3; duration_s = w -> w[1], direction)
        q = [1., 0., 0., 0., 0., 0., 8., 4., .5, .9, 0., 0.]
        jet = H.stage_transition(F, q, 1:7, 8:8, 1)
        rate = direction == :forward ? 1 / 3 : -1 / 3
        @test jet.D[7, 8] ≈ -.5rate
        @test jet.D2[7, 8, 9] ≈ -rate
        @test jet.D2[7, 9, 8] ≈ -rate
        δ = [.1, .01, 0., .1, 0., 0., .1, .6, .2, -.2, .1, .1]
        flow(y) = F(y[1:7], y[9:12], y[8:8], 1)
        @test jet.D * δ ≈ (flow(q + 1e-4δ) - flow(q - 1e-4δ)) / 2e-4 atol = 1e-8
        @test [dot(δ, jet.D2[j, :, :] * δ) for j in 1:7] ≈
              (flow(q + 1e-3δ) - 2flow(q) + flow(q - 1e-3δ)) / 1e-6 atol = 1e-7
        @test F(q[1:7], zeros(4), [4.], 1)[7] == q[7]
        for hi in (4.1, 6.)
            # Δv = log(4/3) implies mi = 2T, mf = 1.5T. T in s, m in kg.
            # 速度条件から質量を消去し、逆時間では終端位置も同時に決める。
            forward = direction == :forward
            map = TwoBodyMap(model, 3; duration_s = w -> w[1], direction,
                              command = (u, k) -> [.5, 1., 0., 0.])
            initial(w) = forward ? [1., 0., 0., 0., 0., 0., 2w[1]] :
                [w[2], 0., 0., log(4 / 3), 0., 0., 1.5w[1]]
            phase_cost(x, w, xn, wn) = .5w[1] + (w[1] - 4)^2 + (w[1] - 5)^2 +
                (forward ? 0. : (x[1] - 1)^2)
            phase = HDDPPhase(zeros(0, 3); initial, dynamics = map, phase_cost, direction,
                w = forward ? [4.] : [4., 1.6], w_lower = forward ? [3.] : [3., 1.],
                w_upper = forward ? [hi] : [hi, 3.])
            st, _, z = solve(RecursiveHDDP(phase))
            T = min(35 / 8, hi)
            x = only(z.phases).x
            # A single free duration fixed by the active cap leaves no tangent direction.
            # 上限で唯一の自由変数が消えたとき、+Inf を正の曲率とみなさない。
            @test st == (forward && hi < 35 / 8 ? :first_order_converged : :optimal)
            @test only(z.phases).w[1] ≈ T atol = 1e-10
            @test x[7, :] ≈ range(2T, 1.5T; length = 4)
            @test x[1, 1] ≈ 1.
            @test x[4, end] ≈ log(4 / 3)
            @test z.cost ≈ .5T + (T - 4)^2 + (T - 5)^2
        end
    end
end

@testset "Single-phase MSJL, identical starting commands" begin
    dir = joinpath(data, "msjl")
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
