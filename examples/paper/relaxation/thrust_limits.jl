# Part 2 Table 4. Physical cap vs. choice of force unit.
# 推力上限の変更を、制御と質量平滑化のスケール変更から切り分ける。
include(joinpath(@__DIR__, "multirev.jl"))
const PREVIOUS = joinpath(@__DIR__, "..", "..", "..", "docs", "review", "2026-12-15-relaxation", "results")

function capped_seed(arc, scale, limit)
    # Preserve the dimensional force where possible. Clip only the new seed.
    # 初期値は実推力を保ち、新しい上限を超えた区間だけ大きさを縮める。
    u = arc.u .* scale
    for q in eachcol(u)
        q ./= max(1., norm(q) / limit)
    end
    return u
end

function cap_trial(io, i, stage, limit, scale; from = 0., u = nothing, λ = nothing,
                   ε = .01, Δ = .03, cap = 500, criteria = ROUGH, cutoff = 1e-8)
    T₀ = REV_CASES[i][3]
    if !isnothing(u)
        @test maximum(norm, eachcol(u)) * scale <= limit + 1e-12
        iszero(ε) && @test minimum(norm, eachcol(u)) > 0
    end
    prob = cartesian(i, ε; u, λ, limit, scale)
    status, trace, z = solve(prob; σ = 1., Δ_ini = Δ, Δ_max = .1, ϵ2 = .5, cutoff,
        safeguards = true, max_minor_iter = cap, optimality = criteria)
    report = diagnostics(i, status, trace, z)
    arc = only(z.phases)
    peak = maximum(norm, eachcol(arc.u)) * scale
    @test report.violation ≈ max(0., (peak / scale)^2 - (limit / scale)^2) atol = 1e-13
    # Replay unmodified thrust without smoothing / 上限超過も含めて実推力のまま再伝播。
    replay = last(solve(cartesian(i, 0.; u = arc.u, limit, scale); max_minor_iter = 0))
    da, e2 = replay.residual
    mass = M * only(replay.phases).x[7, end]
    @test hypot(da, e2) ≈ replay.f
    @test mass >= report.mass_kg - 1e-8
    if iszero(ε)
        @test replay.f ≈ report.f
        @test mass ≈ report.mass_kg
    end
    row = (; case_id = i, stage, from, limit, scale, epsilon = ε, radius = Δ, cap,
            Tmax_N = T₀ * limit, force_unit_N = T₀ * scale, peak_N = T₀ * peak,
            report..., replay_f = replay.f, replay_kg = mass, da_km = da * L, eccentricity = sqrt(e2))
    write_row(io, row)
    println((; i, stage, limit, scale, status, report.checks, report.f, replay_f = replay.f, peak))
    flush(stdout)
    return row, z
end

function sweep_caps(io)
    keys, records... = split.(readlines(joinpath(PREVIOUS, "cartesian.csv")), ',')
    previous = [Dict(zip(keys, row)) for row in records if row[2] == "strong"]
    @test length(previous) == 4
    for i in 1:4
        baseline, ref = cap_trial(io, i, :original, 1., 1.)
        @test baseline.replay_f ≈ parse(Float64, previous[i]["replay_f"]) rtol = 1e-6
        @test String(baseline.status) == previous[i]["status"]
        for limit in (1.5, 2.)
            row, z = cap_trial(io, i, :cap_only, limit, 1.)
            @test row.f ≈ baseline.f rtol = 1e-6
            @test only(z.phases).u ≈ only(ref.phases).u atol = 1e-8
        end
        for limit in (1.25, 1.5, 2., 3.)
            row, z = cap_trial(io, i, :rescaled, limit, limit)
            arc = only(z.phases)
            u = capped_seed(arc, limit, 1.)
            cap_trial(io, i, :restore, 1., 1.; from = limit, u, λ = arc.λ,
                      Δ = .01, cap = 200, criteria = REV_LOOSE)
        end
    end
end

# Use the original throttle/angle dynamics; keep the initial physical forces equal.
# 推力率と方位角・仰角のモデル。初期実推力を全設定で揃え、リークは常にゼロ。
function angle_trial(io, i, stage, limit, scale; from = 0., seed = nothing)
    days, N, T₀, mref = REV_CASES[i]
    prob = multirev_case((days, N, T₀ * scale, mref); seed = 1e-5 / scale)
    phase = only(prob.phases)
    phase.u_upper[1, :] .= limit / scale
    if !isnothing(seed)
        phase.u .= seed.u
        phase.u[1, :] .= min.(phase.u[1, :] .* (stage == :restore_fixed ? 1. : from), limit) ./ scale
        phase.λ .= seed.λ
    end
    @test all(0 .<= phase.u[1, :] .<= phase.u_upper[1, :])
    status, trace, z = solve(prob; σ = .001, Δ_ini = .1, ϵ2 = .5, cutoff = 1e-8, safeguards = true,
        optimality = (; ROUGH..., kkt_residual = .01), max_minor_iter = 300)
    report = diagnostics(i, status, trace, z)
    arc = only(z.phases)
    peak = maximum(arc.u[1, :]) * scale
    @test peak <= limit + 1e-12
    @test minimum(arc.u[1, :]) >= 0
    # Check equivalent impulse and mass independently / 力積と質量比を独立に検算。
    dv = sum(T₀ * scale * arc.u[1, k] * (days * DAY / N) / (1000 * M * arc.x[7, k]) for k in 1:N)
    @test M * exp(-dv / (G0 * 2000)) ≈ report.mass_kg atol = 1e-9
    da, e2 = z.residual
    write_row(io, (; case_id = i, stage, from, limit, scale, Tmax_N = T₀ * limit,
              force_unit_N = T₀ * scale, peak_N = T₀ * peak, report...,
              da_km = da * L, eccentricity = sqrt(e2)))
    return arc
end

function angle_sweep(io)
    for i in 1:4
        angle_trial(io, i, :original, 1., 1.)
        for factor in (1.25, 1.5, 2., 3.)
            fixed = angle_trial(io, i, :cap_only, factor, 1.)
            angle_trial(io, i, :restore_fixed, 1., 1.; from = factor, seed = fixed)
            trial = angle_trial(io, i, :rescaled, factor, factor)
            angle_trial(io, i, :restore, 1., 1.; from = factor, seed = trial)
        end
    end
end

function warm_caps(io)
    arc = only(load_policy_from_toml(joinpath(PREVIOUS, "rev1-recheck-policy.toml")).phases).ref
    for ε in (0., 1e-10), Δ in (.0003, .003), limit in (1., 1.25, 1.5, 2.)
        row, z = cap_trial(io, 1, :warm, limit, 1.; ε, u = arc.u, λ = arc.λ, Δ, cap = 240,
                           criteria = REV_LOOSE, cutoff = 1e-11)
        if limit > 1 && row.accepted > 0
            candidate = only(z.phases)
            u = capped_seed(candidate, 1., 1.)
            cap_trial(io, 1, :back, 1., 1.; ε, u, λ = candidate.λ, from = limit,
                      Δ = .0003, cap = 240, criteria = REV_LOOSE, cutoff = 1e-11)
        end
    end
end

function limit_study(dir)
    ispath(dir) && error("choose a new output directory: $dir")
    mkpath(dir)
    @testset "Thrust caps, Part 2 Table 4" begin
        @test_throws ArgumentError cartesian(1, .01; limit = 0.)
        @test_throws ArgumentError cartesian(1, .01; scale = Inf)
        open(angle_sweep, joinpath(dir, "directions.csv"), "w")
        open(warm_caps, joinpath(dir, "warm.csv"), "w")
        open(sweep_caps, joinpath(dir, "limits.csv"), "w")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    limit_study(only(ARGS))
end
