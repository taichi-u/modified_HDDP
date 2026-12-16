# Part 2 §6. Four controls in the local RTN frame, with exact zero-throttle mass.
# 局所の推力率と方向。全段で τ = 0 なら質量は厳密に一定。
include(joinpath(@__DIR__, "..", "scaling", "solve.jl"))

function four_case(i, coordinates; u = nothing, λ = zeros(3), weight = 0.,
                   propagation = :impulse_kepler)
    # Cartesian controls [τ,dR,dT,dN] or polar [τ,θ,ϕ,ρ], d = ρ n(θ,ϕ).
    # ρ は方向ベクトルの長さ。推力は Tmax τ d、消費は Tmax τ に対応。
    coordinates in (:cartesian, :polar) || throw(ArgumentError("unknown coordinates"))
    isfinite(weight) && weight >= 0 || throw(ArgumentError("invalid stage weight"))
    mode = HybridDifferentialDynamicProgramming.propagation_name(propagation)
    days, N, Tmax, _ = REV_CASES[i]
    dt = days * DAY * V / (L * N)
    τ₀ = spiral_seed(i)
    polar = coordinates == :polar
    if isnothing(u)
        u = repeat(polar ? [τ₀, 0., 0., 1.] : [τ₀, 0., 1., 0.], 1, N)
    end
    size(u) == (4, N) || throw(DimensionMismatch("expected 4 × $N"))
    if !polar && any(q -> norm(q[2:4]) > 1 + 8eps(), eachcol(u))
        throw(ArgumentError("direction outside unit ball"))
    end
    function dynamics(s, q, w, k)
        d = polar ? q[4] * heading(q) : q[2:4]
        mode == :impulse_kepler || return continuous_rtn(local_state(s), d, q[1], Tmax, dt, mode)
        return elements(equivalent_impulse(local_state(s), d, q[1], Tmax, dt; amplitude = q[1]))
    end
    bounds = polar ?
        (; u_lower = [0., -Inf, -Inf, 0.], u_upper = [1., Inf, Inf, 1.],
            u_scale = [1., 1., 1., .01]) :
        (; u_lower = [0., -Inf, -Inf, -Inf], u_upper = [1., Inf, Inf, Inf],
            inequalities = (s, q, w, k) -> [sum(abs2, q[2:4]) - 1.])
    # The temporary stage cost affects the objective only. The final solve sets weight = 0.
    # 初期推力率からの偏差を探索中だけ抑える。質量則には加えない。
    phase = HDDPPhase(u; initial = w -> elements(EARTH), dynamics, λ,
        stage_cost = (s, q, w, k) -> weight / N * (q[1] - τ₀)^2,
        phase_cost = (s, w, xn, wn) -> 1 - s[4],
        equalities = (s, w, xn, wn) -> s[1:3] - [1., 0., 0.], bounds...)
    return RecursiveHDDP(phase)
end

cartesian_controls(u) = reduce(hcat, (angle_command(q, k) for (k, q) in enumerate(eachcol(u))))

function four_trial(io, i, label, coordinates; u = nothing, λ = zeros(3), weight = 0.,
                    Δ = .01, cap = 300, step = 0, record = false)
    prob = four_case(i, coordinates; u, λ, weight)
    criteria = iszero(weight) ? TIGHT : EXPLORE
    status, trace, z = solve(prob; σ = 1., Δ_ini = Δ, Δ_max = .1, ϵ2 = .5, cutoff = 1e-12,
        safeguards = true, max_minor_iter = cap, optimality = criteria, record_policy = record)
    arc = only(z.phases)
    report = summary_row(status, trace, z)
    commands = coordinates == :polar ? cartesian_controls(arc.u) : arc.u
    peak = maximum(q -> q[1] * norm(q[2:4]), eachcol(commands))
    @test all(0 .<= commands[1, :] .<= 1)
    @test all(>(0), arc.x[4, :])
    @test z.f ≈ norm(arc.x[1:3, end] - [1., 0., 0.]) atol = 1e-14
    @test z.cost ≈ 1 - arc.x[4, end] + weight * sum(abs2, commands[1, :] .- spiral_seed(i)) /
        size(commands, 2) atol = 1e-12
    write_row(io, (; case_id = i, label, coordinates, step, weight, radius = Δ, cap,
        mass_kg = M * arc.x[4, end], peak, report...))
    return status, z
end

function four_path(io, i; Δ = (.01, .01, .003, .008)[i])
    # Settings selected in preliminary trials, not fitted from saved controls.
    # 予備試験で選んだ短弧・長弧の設定。以前の制御や乗数は読み込まない。
    last_step = i <= 2 ? 16 : 19
    u, λ = nothing, zeros(3)
    for j in 0:last_step
        _, z = four_trial(io, i, :prepare, :polar; u, λ, Δ, weight = .5^j, cap = 100, step = j)
        arc = only(z.phases)
        # An intermediate failure supplies a seed only. Every status remains in the CSV.
        # 中間段が停止した場合も返却点を次の初期推定に使い、成否を記録する。
        u, λ = arc.u, arc.λ
    end
    return four_trial(io, i, :finish, :polar; u, λ, Δ, cap = 350, step = last_step + 1, record = true)
end
