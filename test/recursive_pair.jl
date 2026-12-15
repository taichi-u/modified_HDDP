# A known solution from the exact integral on each constant-throttle interval.
# 1 次元の解析解で検算する。位置 [km]、速度 [km/s]、質量 [kg]、時間 [s]。
function reference_state(x, d, dt)
    r, v, m = x
    mf = m - .5dt
    δv = d * log(m / mf)
    return [r + v * dt + d * dt - 2mf * δv, v + δv, mf]
end

function signed_pair()
    # w₁ = [t₀, T₁, r₀, v₀, m₀], w₂ = [T₂, rf, vf, mf, rm, vm, mm]
    # Optimize both anchors and the common match point / 両端と接続点を同時に決定
    model = TwoBodyProblem(μ = 0., lsf = 1., tsf = 1., msf = 1., g0 = 1., isp = 1.,
                           max_thrust = 1., control_formulation = :magnitude_relaxed_direction)
    function arc(i)
        direction = i == 1 ? :forward : :backward
        command(u, k) = [u[1], (-1.)^(i + k), 0., 0.]
        F = TwoBodyMap(model, 3; direction, command, duration_s = w -> w[i == 1 ? 2 : 1])
        w = i == 1 ? [99.9, 1.4, 1.01, .99, 10.02] : [1.4, 4., 1., 8.4, 2.5, 1., 9.1]
        function initial(w)
            r, v, m = i == 1 ? w[3:5] : w[2:4]
            return [r, 0., 0., v, 0., 0., m]
        end
        cost(x, w, xn, wn) = i == 1 ? sum(abs2, w - [100., 1.5, 1., 1., 10.]) +
            (w[1] + w[2] + wn[1] - 103.)^2 : (w[1] - 1.5)^2
        return HDDPPhase(fill(.48, 1, 3); initial, dynamics = F, w, direction, λ = zeros(3),
            u_lower = [0.], u_upper = [1.], stage_cost = (x, u, w, k) -> (u[1] - .5)^2,
            phase_cost = cost, equalities = (x, w, xn, wn) -> x[[1, 4, 7]] - (i == 1 ? wn : w)[5:7])
    end
    return RecursiveHDDP(arc(1), arc(2))
end

@testset "Forward and backward phases with variable endpoints, masses and times" begin
    prob = signed_pair()
    status, trace, z = solve(prob; tol_stationarity = 1e-9, tol_feasible = 1e-10)
    a, b = z.phases
    @test status == :optimal && first(trace).f > 1e-2 && z.f < 1e-11
    @test z.cost < 1e-18
    @test a.w ≈ [100., 1.5, 1., 1., 10.] atol = 1e-10
    @test a.w[1] + a.w[2] + b.w[1] ≈ 103. atol = 1e-10
    @test a.x[:, end] ≈ b.x[:, 1] atol = 1e-10
    @test b.w[5:7] ≈ a.x[[1, 4, 7], end] atol = 1e-10
    @test b.w[2:4] ≈ b.x[[1, 4, 7], end] atol = 1e-10
    @test b.x[7, :] ≈ [9.25, 9., 8.75, 8.5] atol = 1e-10
    state = [1., 1., 10.]
    for (i, arc) in enumerate((a, b)), k in 1:3
        @test arc.u[1, k] ≈ .5 atol = 1e-10
        state = reference_state(state, (-1.)^(i + k), .5)
        @test arc.x[[1, 4, 7], k+1] ≈ state atol = 1e-10
    end
    mktempdir() do dir
        file = save_policy_to_toml(z.policy, joinpath(dir, "pair.toml"))
        saved = load_policy_from_toml(file)
        @test saved.phases[2].direction == :backward
        @test size(saved.phases[2].C) == (1, 7, 3)
        replay = replay_policy(prob, saved)
        @test replay.f < 1e-10
        @test replay.phases[2].x ≈ b.x atol = 1e-10
    end
end
