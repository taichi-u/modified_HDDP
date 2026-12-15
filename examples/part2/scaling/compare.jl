# Change one feature at a time. Same initial thrust in inertial space for every frame.
# 座標系を変えても初期軌道と慣性系での推力履歴は一致させる。
function comparison_case(i, frame, residual, ε, seed, weights, cost_weight, u_scale, λ_scale)
    if frame == :elements
        return reduced_case(i, ε; seed, weights, cost_weight, u_scale, λ_scale)
    end
    days, N, Tmax, _ = REV_CASES[i]
    dt = days * DAY * V / (L * N)
    u = zeros(3, N)
    u[1, :] .= seed
    function dynamics(x, u, w, k)
        n = frame == :inertial ? heading(u) : rtn_frame(x) * heading(u)
        return equivalent_impulse(x, n, sqrt(u[1]^2 + ε), Tmax, dt; amplitude = u[1])
    end
    if frame == :inertial
        x = EARTH
        for k in 1:N
            n = rtn_frame(x)[:, 2]
            u[2, k], u[3, k] = atan(n[1], n[2]), atan(n[3], hypot(n[1], n[2]))
            x = dynamics(x, u[:, k], nothing, k)
        end
    end
    function equalities(x, w, xn, wn)
        residual == :paper && return circular(x)
        residual == :relative && return circular(x) ./ [R_TARGET, 1.]
        return weights .* (elements(x)[1:3] - [1., 0., 0.])
    end
    nλ = residual == :split ? 3 : 2
    p = HDDPPhase(u; initial = w -> EARTH, dynamics, equalities, λ = zeros(nλ), u_scale,
        λ_scale = λ_scale[1:nλ], phase_cost = (x, w, xn, wn) -> cost_weight * (1 - x[7]),
        u_lower = [0., -Inf, -Inf], u_upper = [1., Inf, Inf])
    return RecursiveHDDP(p)
end

function compare_stage(io, i, label; frame = :elements, residual = :split, seed = spiral_seed(i),
                       wa = 1., we = 1., cost_weight = 1., σ = 1., us = 1., ls = 1., angle = 1.)
    # Same physical thresholds in a second check, even when the objective is rescaled.
    # 重み付き停止判定と併記する共通の物理誤差。初段は平滑化あり。
    ε = .01
    prob = comparison_case(i, frame, residual, ε, seed, [wa, we, we], cost_weight,
                           [us, angle, angle], fill(ls, 3))
    status, trace, z = solve(prob; σ, Δ_ini = .01, Δ_max = .1, ϵ2 = .5, cutoff = 1e-12,
        safeguards = true, max_minor_iter = 100, optimality = EXPLORE, record_policy = false)
    arc = only(z.phases)
    x = frame == :elements ? local_state(arc.x[:, end]) : arc.x[:, end]
    da, e² = circular(x)
    report = summary_row(status, trace, z)
    @test all(0 .<= arc.u[1, :] .<= 1)
    @test z.cost ≈ cost_weight * (1 - x[7])
    physical = hypot(da / R_TARGET, sqrt(e²))
    @test residual != :split || isapprox(physical, norm(z.residual ./ [wa, we, we]), atol = 1e-10)
    common = is_converged(status) && physical <= 2e-8 &&
        max(report.stationarity, report.dual_feasibility, report.complementarity) / cost_weight <= 1e-7
    write_row(io, (; case_id = i, label, frame, residual, seed, wa, we, cost_weight, sigma = σ,
        us, angle, ls, mass_kg = x[7] * M, da_km = da * L, eccentricity = sqrt(e²),
        physical, common, report...))
end

function compare_all(dir)
    open(joinpath(dir, "comparison.csv"), "w") do io
        for i in 1:4
            compare_stage(io, i, :paper; frame = :inertial, residual = :paper)
            compare_stage(io, i, :relative; frame = :inertial, residual = :relative)
            compare_stage(io, i, :split; frame = :inertial)
            compare_stage(io, i, :rtn; frame = :rtn)
            compare_stage(io, i, :base)
            compare_stage(io, i, :tiny; seed = 1e-5)
            compare_stage(io, i, :low_penalty; σ = .001)
            for (name, value) in ((:small, .1), (:large, 10.))
                compare_stage(io, i, Symbol(name, :_a); wa = value)
                compare_stage(io, i, Symbol(name, :_e); we = value)
                compare_stage(io, i, Symbol(name, :_mass); cost_weight = value)
                compare_stage(io, i, Symbol(name, :_penalty); σ = value)
                compare_stage(io, i, Symbol(name, :_throttle); us = value)
                compare_stage(io, i, Symbol(name, :_angle); angle = value)
                compare_stage(io, i, Symbol(name, :_dual); ls = value)
            end
            println("Completed first-stage comparisons, case $i")
            flush(stdout)
        end
    end
end
