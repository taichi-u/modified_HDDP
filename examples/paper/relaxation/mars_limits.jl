# Part 2 Table 2. Compare thrust limits at the same physical force scale.
# 地球・火星の全40区間を可変とし、推力の単位は元の 0.5 N に固定する。
include(joinpath(@__DIR__, "check_coasts.jl"))

function mars_seed(arc, limit)
    # Carry over physical commands, clipping only the initial guess for a smaller cap.
    # 実推力を引き継ぎ、上限を下げるときは初期推定のみ実行可能にする。
    u = copy(arc.u)
    for q in eachcol(u)
        q ./= max(1., norm(q) / limit)
    end
    return u
end

function ramp_mars(io, series, limit, seed)
    σ = 100.
    u = isnothing(seed) ? zeros(3, 40) : mars_seed(seed, limit)
    λ = isnothing(seed) ? zeros(6) : seed.λ
    for (j, ε) in enumerate((1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-14, 1e-14))
        tight = j == 9
        Δ = j == 1 ? .1 : .05
        @test maximum(norm, eachcol(u)) <= limit + 1e-12
        status, trace, z = solve(cartesian(0, ε; u, λ, limit); σ, Δ_ini = Δ, ϵ2 = .5,
            cutoff = tight ? 1e-11 : 1e-8, safeguards = true, max_minor_iter = tight ? 1200 : 600,
            record_policy = false, optimality = tight ? TIGHT : ROUGH)
        report = diagnostics(0, status, trace, z)
        arc = only(z.phases)
        peak = maximum(norm, eachcol(arc.u))
        @test z.violation ≈ max(0., peak^2 - limit^2) atol = 1e-13
        write_row(io, (; series, limit, step = j, epsilon = ε, sigma = σ, radius = Δ,
                      peak_N = MARS_CASE[3] * peak, report...))
        println((; series, limit, j, status, report.checks, z.f, report.mass_kg))
        flush(stdout)
        # A stalled run may still supply a physical initial guess. Never count it as solved.
        # 停止点は後続の初期値にのみ使い、当該段階の失敗を記録する。
        if tight || z.termination_reason != :criteria_met
            return z
        end
        u, λ = mars_seed(arc, limit), arc.λ
        σ = min(1e5, max(σ, z.σ))
    end
end

function finish_mars(dir, io, series, tag, limit, previous)
    row, z = physical_mars(dir, io, previous, :free; series, tag, limit)
    if is_converged(row.status)
        @test row.replay_f < 3e-10
        @test row.mass_kg ≈ row.replay_kg atol = 1e-8
        check_coasts(dir; tag, limit, outname = "$tag-slopes.csv", basis = "$tag-frames.toml")
    end
    return row, z
end

function restart_mars(dir, io, physical)
    # Recover F/T₀ from a converged, zero-leak flight and use the same multiplier.
    # リークなしの推力履歴と乗数を読み出し、0.75 N の初期値依存性を比べる。
    for origin in ("mars-200", "mars-125")
        path = joinpath(dir, "$origin-policy.toml")
        isfile(path) || continue
        arc = only(load_policy_from_toml(path).phases).ref
        data = readlines(joinpath(dir, "$origin.csv"))[2:end]
        u = reduce(hcat, (parse.(Float64, split(line, ',')[4:6]) for line in data)) / MARS_CASE[3]
        @test norm.(eachcol(u)) ≈ arc.u[1, :]
        tag = "$origin-to150"
        start = ramp_mars(io, tag, 1.5, (; u, arc.λ))
        row, _ = finish_mars(dir, physical, origin, tag, 1.5, start)
        if is_converged(row.status)
            restored = ramp_mars(io, "$tag-back", 1., only(start.phases))
            finish_mars(dir, physical, origin, "$tag-back", 1., restored)
        end
    end
end

function mars_limits(dir)
    mkpath(dir)
    log = joinpath(dir, "mars-ramp.csv")
    ispath(log) && error("existing file: $log")
    @testset "Mars cap continuation and unregularized checks" begin
        open(log, "w") do io
            open(joinpath(dir, "mars-check.csv"), "w") do physical
                for limit in (1., 1.1, 1.25, 1.5, 2.)
                    tag = "mars-$(round(Int, 100 * limit))"
                    start = ramp_mars(io, tag, limit, nothing)
                    row, _ = finish_mars(dir, physical, tag, tag, limit, start)
                    if limit == 1.
                        @test is_converged(row.status)
                        @test row.mass_kg ≈ 598.6415587340791 atol = 1e-5
                        continue
                    end
                    # Use the Cartesian endpoint for both branches. Count the high-cap
                    # zero-leak check separately / 上限変更前の平滑化終点から分岐する。
                    restored = ramp_mars(io, "$tag-back", 1., only(start.phases))
                    finish_mars(dir, physical, tag, "$tag-back", 1., restored)
                end
                restart_mars(dir, io, physical)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    mars_limits(only(ARGS))
end
