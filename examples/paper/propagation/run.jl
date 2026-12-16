# julia --project=. examples/paper/propagation/run.jl SETTINGS.toml NEW_DIRECTORY [case_ids...]
# 多周回の離散解から推力指令・乗数だけを引き継ぎ、指定した力学で再最適化する。
include(joinpath(@__DIR__, "..", "four_control", "model.jl"))

const DISCRETE_RUN = normpath(joinpath(@__DIR__, "../../../docs/review/2026-12-15-four-control/results"))

function propagate_seed(prob)
    phase = only(prob.phases)
    s = phase.initial(phase.w)
    for k in axes(phase.u, 2)
        s = phase.dynamics(s, phase.u[:, k], phase.w, k)
    end
    return s
end

function optimize_arc(io, i, mode, seed, stage, weight, cap)
    Δ = i == 3 ? .003 : .01
    p = four_case(i, :polar; seed.u, seed.λ, weight, propagation = mode)
    st, t, z = solve(p; σ = 1., Δ_ini = Δ, Δ_max = .1, ϵ2 = .5, cutoff = 1e-12,
        safeguards = true, max_minor_iter = cap, optimality = TIGHT, record_policy = iszero(weight))
    arc = only(z.phases)
    report = summary_row(st, t, z)
    row = (; case_id = i, propagation = mode, stage, weight, cap, radius = Δ,
            mass_kg = M * arc.x[4, end], report...)
    write_row(io, row)
    println((; i, mode, stage, weight, st, row.checks, row.mass_kg, row.primal, row.kkt))
    flush(stdout)
    all(isfinite, arc.u) && all(isfinite, arc.λ) && all(>(0), arc.x[4, :]) ||
        error("invalid intermediate seed")
    return z, row
end

function refit(io, i, mode, seed)
    z, row = optimize_arc(io, i, mode, seed, 0, 0., 420)
    direct = row.status
    checks = row.checks
    # Retry from the same paper controls. The auxiliary cost vanishes in the last solve.
    # 直接試行が停止した場合は元の指令から再出発。中間段の失敗も全て記録する。
    if !is_converged(direct) && mode != :impulse_kepler
        steps = i == 4 ? 13 : 7
        for j in 1:(steps + 1)
            weight = j > steps ? 0. : .02 * .5^(j - 1)
            cap = iszero(weight) ? 420 : (i == 4 ? 80 : 70)
            z, row = optimize_arc(io, i, mode, seed, j, weight, cap)
            checks += row.checks
            seed = only(z.phases)
        end
    end
    return z, (; row..., direct, total_checks = checks)
end

function write_solution(out, i, mode, z)
    arc = only(z.phases)
    days, N, Tmax, _ = REV_CASES[i]
    file = joinpath(out, "case$i-policy.toml")
    data = HybridDifferentialDynamicProgramming.recursive_policy_data(z.policy)
    data["dynamics"] = Dict("propagation" => string(mode))
    data["control_frame"] = "rtn"
    open(io -> TOML.print(io, data; sorted = true), file, "w")
    saved = only(load_policy_from_toml(file).phases).ref
    @test saved.x == arc.x && saved.u == arc.u && saved.λ == arc.λ
    @test dynamics_settings(file).propagation == mode
    dt = days * DAY / N
    open(joinpath(out, "case$i.csv"), "w") do io
        for (k, q) in enumerate(eachcol(cartesian_controls(saved.u)))
            τ, dR, dT, dN = q
            flow = Tmax * τ
            Fr, Ft, Fn = flow * q[2:4]
            m, mf = M .* saved.x[4, k:(k + 1)]
            A = flow * dt / (1000 * G0 * 2000)
            prediction = mode == :impulse_kepler ? m * exp(-A / m) : m - A
            @test mf ≈ prediction atol = 2e-10
            @test 0 <= τ <= 1 && norm(q[2:4]) <= 1 + 1e-13
            @test iszero(τ) || isapprox(norm(q[2:4]), 1.; atol = 1e-9)
            write_row(io, (; k, propagation = mode, frame = :rtn, start_day = (k-1)*days/N,
                end_day = k*days/N, throttle = τ, dR, dT, dN, Fr_N = Fr, Ft_N = Ft, Fn_N = Fn,
                magnitude_N = norm([Fr, Ft, Fn]), flow_equivalent_N = flow, mass_in_kg = m,
                mass_out_kg = mf, da_km = (saved.x[1, k+1] - 1)*R_TARGET*L,
                eccentricity = norm(saved.x[2:3, k+1])))
        end
    end
end

function run_comparison(settings, out, ids)
    mode = dynamics_settings(settings).propagation
    allunique(ids) && all(i -> i in eachindex(REV_CASES), ids) || error("invalid case indices")
    ispath(out) && error("choose a new output directory")
    mkpath(out)
    open(joinpath(out, "solutions.csv"), "w") do solutions
        open(joinpath(out, "path.csv"), "w") do path
            for i in ids
                days, intervals, Tmax_N, _ = REV_CASES[i]
                seed = only(load_policy_from_toml(joinpath(DISCRETE_RUN, "case$i-policy.toml")).phases).ref
                initial = propagate_seed(four_case(i, :polar; seed.u, seed.λ, propagation = mode))
                z, row = refit(path, i, mode, seed)
                arc = only(z.phases)
                s = arc.x[:, end]
                write_row(solutions, (; row..., days, intervals, Tmax_N, frame = :rtn,
                    discrete_kg = M * seed.x[4, end], initial_kg = M * initial[4],
                    initial_da_km = (initial[1] - 1) * R_TARGET * L,
                    initial_eccentricity = norm(initial[2:3]),
                    da_km = (s[1] - 1) * R_TARGET * L, eccentricity = norm(s[2:3])))
                @test is_converged(row.status) && iszero(row.weight)
                @test z.cost ≈ 1 - s[4] atol = 1e-13
                if mode == :impulse_kepler
                    @test seed.u == arc.u && seed.x ≈ arc.x
                else
                    @test norm(s[1:3] - [1., 0., 0.]) < norm(initial[1:3] - [1., 0., 0.])
                end
                write_solution(out, i, mode, z)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    length(ARGS) >= 2 || error("expected SETTINGS.toml NEW_DIRECTORY [case_ids...]")
    run_comparison(ARGS[1], ARGS[2], length(ARGS) == 2 ? (1:4) : parse.(Int, ARGS[3:end]))
end
