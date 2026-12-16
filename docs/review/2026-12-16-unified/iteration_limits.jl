# julia --project=. docs/review/2026-12-16-unified/iteration_limits.jl new-output-directory
# Reuse the original initial guesses and replay checks / 元の初期推定・再伝播検査を再利用
include(joinpath(@__DIR__, "../../../comparison/legacy_hddp/verify.jl"))

function check_limits(directory)
    ispath(directory) && error("choose a new output directory")
    BLAS.set_num_threads(1)
    rows = NamedTuple[]
    for (name, p, Δ_ini, baseline, tol_feasible) in cases()
        name in ("msjl4", "coast_sundman4", "coast_spiral4") || continue
        initial = deepcopy((p.x0, p.u_all_guess, p.λ))
        # The inner TRQP budget is fixed at 150. Only the outer limit changes.
        # 内側の信頼領域部分問題は150回に固定。上限比較では外側だけを変更。
        function trial(cap; τ_scale = 1., scaled_λ = false, σ = 1., tol_stationarity = 1e-5)
            recursive = (; u_scale = [τ_scale, 1., 1., 1.], sigma = σ, tol_stationarity)
            trust_region = (; Δ_ini, ϵ2 = name == "msjl4" ? .5 : .1, max_iter = 150,
                            acceptance_rule = :symmetric)
            if scaled_λ
                recursive = merge(recursive, (; lambda_scale = [fill(1e4, 3); fill(10., 3)]))
            else
                trust_region = merge(trust_region, (; scaling_for_λ = 1.))
            end
            st, t, z = solve(p; max_minor_iter = cap, tol_feasible, is_silent = true,
                             recursive, trust_region)
            m = metrics(p, (; st, t, z, ms = NaN, allocated = NaN, retained = NaN))
            @test z.method == :recursive_hddp
            @test (p.x0, p.u_all_guess, p.λ) == initial
            push!(rows, (; case = name, cap, τ_scale, scaled_λ, σ, tol_stationarity,
                m.status, m.quality, m.second_order, m.failure, m.iterations, m.accepted,
                m.equality_inf, m.inequality_max, m.kkt, m.replay_inf, m.objective,
                lambda_inf = norm(z.λ, Inf), radius = last(t, :trust_radius_after)[2],
                max_throttle = maximum(z.u_all[1, :])))
            println(last(rows))
            return (; st, t, z, m)
        end
        short = trial(baseline)
        long = trial(10_000)
        for key in (:update, :phase_constraint, :trust_radius_after, :ratio, :cost, :kkt_residual)
            @test isequal(values(short.t, key), values(long.t, key)[1:short.m.iterations])
        end
        if name != "msjl4"
            @test short.st == long.st == :trust_region_failed
            @test short.m.iterations == long.m.iterations < baseline
            @test last(long.t, :trust_radius_after)[2] == 1e-12
            continue
        end

        # At zero throttle a change of direction cannot change the trajectory.
        # τ = 0 では方向を変えても推力はゼロ。状態・乗数・採択を別々に確認。
        two = trial(2)
        @test short.st == long.st == :max_iterations
        @test long.m.iterations == long.m.accepted == 10_000
        @test two.z.x_all == short.z.x_all == long.z.x_all
        @test iszero(two.z.u_all[1, :]) && iszero(long.z.u_all[1, :])
        @test all(iszero, values(long.t, :state_step)[3:end])
        @test maximum(abs, values(long.t, :ratio)[3:end] .- 1.) < 1e-8
        @test norm(long.z.λ, Inf) > norm(short.z.λ, Inf)
        for cap in (500, 1000, 5000)
            middle = trial(cap)
            @test middle.z.x_all == long.z.x_all
        end

        # Factorial comparison / 2 × 2 × 2 で制御・乗数スケールと初期罰則を切り分ける。
        for τ_scale in (1., .1), scaled_λ in (false, true), σ in (1., 1e5)
            τ_scale == 1. && !scaled_λ && σ == 1. && continue  # already in short
            run = trial(baseline; τ_scale, scaled_λ, σ)
            if τ_scale == .1 && scaled_λ && σ == 1e5
                strict = trial(baseline; τ_scale, scaled_λ, σ, tol_stationarity = 1e-10)
                @test is_converged(run.st) && is_converged(strict.st)
                @test strict.m.equality_inf <= tol_feasible
                @test strict.m.kkt <= 1e-10
                @test strict.z.x_all == run.z.x_all
            elseif τ_scale == .1 && !scaled_λ
                trial(10_000; τ_scale, scaled_λ, σ)
            end
        end
    end
    @test length(rows) == 20
    mkpath(directory)
    save_csv(directory, "iteration_limits.csv", rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "Four-control HDDP iteration limits" begin
        check_limits(only(ARGS))
    end
end
