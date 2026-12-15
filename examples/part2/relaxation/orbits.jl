# Part 2, §§5–6. These settings apply only to the experiments below.
# Part 2 の感度試験。標準の入力・ソルバー設定には書き戻さない。
include(joinpath(@__DIR__, "..", "orbits.jl"))
using Test, TOML

const ROUGH = (; expected_reduction = 1e-5, primal_feasibility = 1e-4, kkt_residual = 1e-3)
const TIGHT = (; expected_reduction = 1e-11, primal_feasibility = 1e-10, kkt_residual = 1e-7)
const CURVED = (; TIGHT..., minimum_reduced_eigenvalue = 1e-11)
const MARS_CASE = (348.79, 40, .5, 598.66)
orbit_data(i) = i == 0 ? MARS_CASE : REV_CASES[i]
target_error(i, x) = i == 0 ? x[1:6] - MARS : circular(x)

function write_row(io, row)
    position(io) == 0 && println(io, join(keys(row), ','))
    println(io, join(values(row), ','))
    flush(io)
end

function diagnostics(i, status, trace, z)
    # Only report metrics evaluated at the returned point / 返却点で未評価の指標は NaN。
    getmetric(key) = isnothing(z.optimality) ? NaN : getproperty(z.optimality, key)
    arc = only(z.phases)
    @test z.method == :recursive_hddp
    @test z.f ≈ norm(target_error(i, arc.x[:, end])) atol = 1e-13
    @test all(>(0.), arc.x[7, :])
    if z.termination_reason == :criteria_met
        @test !isnothing(z.optimality)
        if !isnothing(z.criteria)
            for (key, limit) in pairs(z.criteria)
                @test key == :minimum_reduced_eigenvalue ? getmetric(key) > limit : getmetric(key) <= limit
            end
        end
    end
    return (; status, z.termination_reason, z.failure_reason, z.quality, z.second_order,
            checks = length(trace), accepted = count(a -> a.accepted, trace),
        f = z.f, violation = z.violation, mass_kg = M * arc.x[7, end],
        expected = getmetric(:expected_reduction), primal = getmetric(:primal_feasibility),
        kkt = getmetric(:kkt_residual), curvature = getmetric(:minimum_reduced_eigenvalue),
        sigma_out = z.σ)
end

function direct_trials(io)
    reference = TOML.parsefile(joinpath(@__DIR__, "..", "..", "..", "docs", "review",
        "2026-12-15-papers", "results", "verification.toml"))
    for (label, Δ, band) in ((:baseline, .01, .1), (:stop, .01, .1), (:radius, .1, .1),
                             (:wide, .1, .5), (:medium, .03, .5), (:large, .3, .5))
        for i in 0:4
            prob = i == 0 ? first(mars_case(; seed = :zero, λ_scale = ones(6))) :
                            multirev_case(REV_CASES[i])
            criteria = label == :baseline ? nothing : (; ROUGH..., kkt_residual = .01)
            status, trace, z = solve(prob; σ = .001, Δ_ini = Δ, ϵ2 = band, cutoff = 1e-8,
                safeguards = true, max_minor_iter = i == 0 ? 1500 : 300, record_policy = false,
                tol_feasible = 1e-5, tol_optimal = 1e-7, optimality = criteria)
            report = diagnostics(i, status, trace, z)
            if label == :baseline
                prev = reference[i == 0 ? "mars_zero" : "case$i"]
                @test report.f ≈ prev["f"] rtol = 1e-6
                @test status == :numerical_failure && string(z.failure_reason) == prev["status"]
            end
            write_row(io, (; case_id = i, label, radius = Δ, band, report...))
        end
    end
end

# q = F/(scale*T₀) (3 × N). Changing the physical limit alone keeps the units fixed.
# T₀ [N] は元の推力上限。制約の倍率 limit と無次元化の倍率 scale を独立に指定する。
function cartesian(i, ε; u = nothing, λ = nothing, limit = 1., scale = 1.)
    all(t -> isfinite(t) && t > 0, (limit, scale)) || throw(ArgumentError("invalid thrust scaling"))
    days, N, T₀, _ = orbit_data(i)
    unit_force = T₀ * scale
    bound2 = (limit / scale)^2
    dt = days * DAY * V / (L * N)
    function dynamics(x, q, w, k)
        dv = delta_v(x, unit_force, dt)
        rv = kepler(x[1:3], x[4:6] + dv * q, dt)
        return [rv; x[7] * exp(-V * dv * sqrt(dot(q, q) + ε) / (G0 * 2000))]
    end
    phase = HDDPPhase(isnothing(u) ? zeros(3, N) : u; initial = w -> EARTH, dynamics,
        λ = isnothing(λ) ? zeros(i == 0 ? 6 : 2) : λ,
        phase_cost = (x, w, xn, wn) -> 1 - x[7],
        equalities = (x, w, xn, wn) -> target_error(i, x),
        inequalities = (x, q, w, k) -> [dot(q, q) - bound2])
    return RecursiveHDDP(phase)
end

function cartesian_trial(io, i, label, ε, σ, Δ; u = nothing, λ = nothing,
                         cap = 600, max_radius = 1e6, tight = false)
    prob = cartesian(i, ε; u, λ)
    status, trace, z = solve(prob; σ, Δ_ini = Δ, Δ_max = max_radius, ϵ2 = .5,
        cutoff = tight ? 1e-11 : 1e-8, safeguards = true, max_minor_iter = cap,
        record_policy = tight, optimality = tight ? TIGHT : ROUGH)
    report = diagnostics(i, status, trace, z)
    arc = only(z.phases)
    # Replay raw commands, including any constraint error. Never differentiate at ε = 0.
    # 制約違反も含めて指令をそのまま再伝播。ゼロ推力のノルムを微分しない。
    physical = last(solve(cartesian(i, 0.; u = arc.u); max_minor_iter = 0))
    mf = M * only(physical.phases).x[7, end]
    peak = maximum(norm, eachcol(arc.u))
    @test mf >= report.mass_kg - 1e-8
    @test z.violation ≈ max(0., peak^2 - 1) atol = 1e-14
    write_row(io, (; case_id = i, label, epsilon = ε, sigma = σ, radius = Δ, max_radius,
                    cap, report..., peak, replay_f = physical.f, replay_kg = mf))
    println((; i, label, ε, status, report.checks, z.f, mf))
    flush(stdout)
    return status, z
end

function continuation(io)
    u = λ = nothing
    σ = 100.
    for ε in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-14)
        Δ = isnothing(u) ? .1 : .05
        status, z = cartesian_trial(io, 0, :continuation, ε, σ, Δ; u, λ)
        z.termination_reason == :criteria_met || error("continuation stopped at ε=$ε ($status)")
        arc = only(z.phases)
        u, λ = copy(arc.u), arc.λ
        # Restore feasible seeds between solves only / 次段の初期値だけ推力上限内に戻す。
        for q in eachcol(u)
            q ./= max(1., norm(q))
        end
        σ = min(1e5, max(σ, z.σ))
    end
    status, z = cartesian_trial(io, 0, :tight, 1e-14, σ, .05; u, λ, cap = 400, tight = true)
    @test is_converged(status)
    @test z.f < 1e-9
    return z
end

# Restore the original mass law. The local direction chart comes from this run alone.
# 元の指数型の質量則に戻す。各区間の方向基底は今回の直交成分解だけから決める。
function direction_case(previous, mode; limit = 1.)
    arc = only(previous.phases)
    days, N, Tmax, _ = MARS_CASE
    dt = days * DAY * V / (L * N)
    u = zeros(3, N)
    lo, hi = fill(-Inf, 3, N), fill(Inf, 3, N)
    frames = Matrix{Float64}[]
    for k in 1:N
        q = arc.u[:, k]
        n = iszero(norm(q)) ? [1., 0., 0.] : normalize(q)
        push!(frames, [n nullspace(n')])
        lo[1, k], hi[1, k] = 0., limit
        u[1, k] = min(limit, norm(q))
        if mode != :free && norm(q) <= 1e-5
            # Freeze just the direction, or the entire coast / 方向のみ固定、または惰行を固定。
            rows = mode == :directions ? (2:3) : (1:3)
            lo[rows, k] .= hi[rows, k] .= 0.
            u[1, k] = 0.
        end
    end
    direction(u, k) = normalize(frames[k] * [one(u[1]); u[2:3]])
    dynamics(x, u, w, k) = impulse(x, direction(u, k), delta_v(x, u[1] * Tmax, dt), dt)
    phase = HDDPPhase(u; initial = w -> EARTH, dynamics, λ = arc.λ,
        phase_cost = (x, w, xn, wn) -> 1 - x[7],
        equalities = (x, w, xn, wn) -> x[1:6] - MARS, u_lower = lo, u_upper = hi)
    return RecursiveHDDP(phase), direction, frames
end

function check_policy(dir, name, z)
    path = joinpath(dir, "$name-policy.toml")
    save_policy_to_toml(z.policy, path)
    saved = load_policy_from_toml(path)
    @test saved.dynamic.A == z.policy.dynamic.A
    @test saved.dynamic.D == z.policy.dynamic.D
    @test only(saved.phases).ref.u == only(z.phases).u
    @test only(saved.phases).ref.x == only(z.phases).x
end

function physical_mars(dir, io, previous, mode; limit = 1., tag = "mars-$mode", series = nothing)
    prob, direction, frames = direction_case(previous, mode; limit)
    criteria = mode == :free ? TIGHT : CURVED
    status, trace, z = solve(prob; σ = 100., Δ_ini = .05, ϵ2 = .5, cutoff = 1e-11,
        safeguards = true, max_minor_iter = 350, optimality = criteria)
    report = diagnostics(0, status, trace, z)
    arc = only(z.phases)
    days, N, Tmax, _ = MARS_CASE
    dt = days * DAY * V / (L * N)
    forces = hcat([Tmax * arc.u[1, k] * direction(arc.u[:, k], k) for k in 1:N]...)
    # Reconstruct the trajectory from F [N] alone / 出力する推力3成分だけで再構成する。
    x = copy(EARTH)
    total_dv = 0.
    open(joinpath(dir, "$tag.csv"), "w") do thrust
        for k in 1:N
            F = forces[:, k]
            dv = delta_v(x, norm(F), dt)
            total_dv += V * dv
            x = impulse(x, iszero(dv) ? [1., 0., 0.] : normalize(F), dv, dt)
            @test norm(F) <= limit * Tmax + 1e-12
            @test x ≈ arc.x[:, k + 1] atol = 1e-11
            write_row(thrust, (; k, start_day = (k - 1) * days / N, end_day = k * days / N,
                Fx_N = F[1], Fy_N = F[2], Fz_N = F[3], magnitude_N = norm(F),
                dv_km_s = V * dv, mass_end_kg = M * x[7], x_end_km = L * x[1],
                y_end_km = L * x[2], z_end_km = L * x[3]))
        end
    end
    r = target_error(0, x)
    @test M * x[7] ≈ M * exp(-total_dv / (G0 * 2000)) atol = 1e-9
    row = (; mode, report..., coast = count(iszero, arc.u[1, :]),
        replay_f = norm(r), replay_kg = M * x[7], position_km = norm(r[1:3]) * L,
        speed_m_s = norm(r[4:6]) * V * 1000, dv_km_s = total_dv)
    write_row(io, isnothing(series) ? row : (; series, tag, limit, Tmax_N = limit * Tmax, row...))
    println((; mode, report))
    flush(stdout)
    if isnothing(series) && (mode == :free || mode == :coasts)
        @test is_converged(status)
        @test norm(r) < 3e-10
        @test abs(M * x[7] - MARS_CASE[4]) < .1
    end
    is_converged(status) && check_policy(dir, tag, z)
    if mode == :free
        basis = isnothing(series) ? "frames.toml" : "$tag-frames.toml"
        open(joinpath(dir, basis), "w") do file
            TOML.print(file, Dict("column_major_3x3" => vec.(frames)))
        end
    end
    return row, z
end

function run_orbits(dir)
    ispath(dir) && error("choose a new output directory: $dir")
    mkpath(dir)
    @testset "Part 2, direct controls" begin
        open(direct_trials, joinpath(dir, "direct.csv"), "w")
    end
    @testset "Continuation and zero-leak replay" begin
        open(joinpath(dir, "cartesian.csv"), "w") do io
            mars = continuation(io)
            check_policy(dir, "cartesian", mars)
            open(joinpath(dir, "physical.csv"), "w") do physical
                for mode in (:free, :directions, :coasts)
                    physical_mars(dir, physical, mars, mode)
                end
            end
            for σ in (.001, 1., 10.)
                cartesian_trial(io, 0, :penalty, 1e-4, σ, .1)
            end
            for i in 1:4
                cartesian_trial(io, i, :multirev, 1e-4, 100., .1)
                cartesian_trial(io, i, :strong, .01, 1., .03; cap = 500, max_radius = .1)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    run_orbits(only(ARGS))
end
