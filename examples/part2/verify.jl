# Run in a clean process. Outputs must have their own directory.
# 比較モジュールを使わない検証。反復上限と不成功の結果も保存する。
using LinearAlgebra, HybridDifferentialDynamicProgramming, TOML, Test
include("linear_quadratic.jl")
include("orbits.jl")
include("cycle.jl")
include("gtoc4.jl")

function report(st, t, z)
    out = Dict{String,Any}("status" => string(st),
        "termination_reason" => string(z.termination_reason), "failure_reason" => string(z.failure_reason),
        "quality" => string(z.quality), "second_order" => string(z.second_order), "iterations" => length(t),
        "accepted" => count(r -> r.accepted, t), "cost" => z.cost, "f" => z.f,
        "residual" => z.residual, "lambda" => [p.λ for p in z.phases],
        "w" => [p.w for p in z.phases], "cyclic_boundary" => string(z.cyclic_boundary))
    if !isnothing(z.optimality)
        out["optimality"] = Dict(string(k) => v for (k, v) in pairs(z.optimality))
    end
    return out
end

function check_lq(out)
    p, exact = paper_lq(), exact_lq()
    file = joinpath(out, "lq-policy.toml")
    st, t, z = solve(p; σ = .001, Δ_ini = 1e4, policy_file = file,
                     optimality = joinpath(@__DIR__, "optimality.toml"))
    u = hcat(z.phases[1].u, z.phases[2].u)
    x = hcat(z.phases[1].x, z.phases[2].x[:, 2:end])
    @test st == :optimal && count(r -> r.accepted, t) == 1
    @test z.cost ≈ exact.cost atol = 1e-11
    @test replay_policy(p, load_policy_from_toml(file)).f < 1e-10
    open(joinpath(out, "lq.csv"), "w") do io
        println(io, "stage,ux,uy,uz,rx_end,ry_end,rz_end,vx_end,vy_end,vz_end,control_error_inf,state_error_inf")
        for k in 1:10
            println(io, join([k; u[:, k]; x[:, k + 1]; norm(u[:, k] - exact.u[:, k], Inf);
                              norm(x[:, k + 1] - exact.x[:, k + 1], Inf)], ','))
        end
    end
    result = report(st, t, z)
    result["max_control_error"] = maximum(abs, u - exact.u)
    result["max_state_error"] = maximum(abs, x - exact.x)
    @test max(result["max_state_error"], result["max_control_error"]) < 1e-11
    return result
end

function check_cycle(out, mode)
    p = cycle_case()
    file = joinpath(out, "cycle-$(mode).toml")
    st, t, z = solve(p; cyclic_boundary = mode, Δ_ini = 100., policy_file = file,
                     optimality = (; kkt_residual = 1e-8, equality_feasibility = 1e-9,
                                    minimum_reduced_eigenvalue = 0.))
    @test is_converged(st) && abs(z.cost - 8.) < 2e-8
    @test vcat(z.phases[1].w, z.phases[2].w) ≈ [-1,1] / 14 atol = 1e-8
    @test !first(t).lagged && t[2].lagged == (mode == :paper)
    @test load_policy_from_toml(file).static.D == z.policy.static.D
    open(joinpath(out, "cycle-$(mode).csv"), "w") do io
        println(io, "iteration,lagged,accepted,cost,f,kkt_residual,ER")
        for r in t
            println(io, join((r.iteration, r.lagged, r.accepted, r.cost, r.f, r.kkt_residual, r.ER), ','))
        end
    end
    return report(st, t, z)
end

function check_mars(out)
    source = joinpath(@__DIR__, "..", "..", "docs", "review", "2026-12-15-theory", "results")
    # Convert the prior 0.05/kg objective multiplier to a 1/1000 kg⁻¹ cost.
    # 前の連続推力例から目的関数の倍率をそろえて乗数を初期化する。
    λ = TOML.parsefile(joinpath(source, "hddp-policy.toml"))["phase"][2]["lambda_reference"] / 50
    prob, direction = mars_case(; threshold = .1, λ, λ_scale = ones(6))
    file = joinpath(out, "mars-policy.toml")
    st, t, z = solve(prob; σ = 10., Δ_ini = .1, ϵ2 = .5, max_minor_iter = 250,
        optimality = (; expected_reduction = 1e-12, primal_feasibility = 1e-10,
                       kkt_residual = 1e-9, minimum_reduced_eigenvalue = 1e-11),
        cutoff = 1e-11, policy_file = file)
    arc, p = only(z.phases), only(prob.phases)
    @test is_converged(st) && z.f < 2e-10
    @test replay_policy(prob, load_policy_from_toml(file)).f < 1e-8
    @test all(diff(arc.x[7, :]) .<= 0)
    @test count(==(0.), p.u_upper[1,:]) == 18
    dt = 348.79 * DAY * V / (L * 40)
    open(joinpath(out, "mars.csv"), "w") do io
        println(io, "stage,start_day,end_day,Fx_N,Fy_N,Fz_N,magnitude_N,dv_km_s,mass_end_kg,x_end_km,y_end_km,z_end_km")
        for k in 1:40
            u, x = arc.u[:, k], arc.x[:, k]
            T = .5u[1]
            dv = V * delta_v(x, T, dt)
            @test arc.x[7,k + 1] ≈ x[7] * exp(-dv / (G0 * 2000.)) atol = 1e-13
            @test 0 <= T <= .5
            println(io, join([k; (k - 1) * 348.79 / 40; k * 348.79 / 40; T * direction(u, k);
                              T; dv; M * arc.x[7,k + 1]; L * arc.x[1:3,k + 1]], ','))
        end
    end
    result = report(st, t, z)
    result["mass_kg"] = arc.x[7,end] * M
    result["paper_mass_kg"] = 598.66
    result["delta_kg"] = result["mass_kg"] - result["paper_mass_kg"]
    result["fixed_coasts"] = findall(==(0.), p.u_upper[1,:])
    result["position_error_km"] = L * norm(z.residual[1:3])
    result["speed_error_km_s"] = V * norm(z.residual[4:6])
    return result
end

function cold(prob, cap)
    st, t, z = solve(prob; σ = .001, Δ_ini = .01, cutoff = 1e-8, max_minor_iter = cap,
        tol_feasible = 1e-5, tol_optimal = 1e-7, safeguards = true)
    result = report(st, t, z)
    result["limit"] = cap
    result["last_mass_kg"] = only(z.phases).x[7,end] * M
    return result
end

function verification(out)
    ispath(out) && error("use a new output directory")
    mkpath(out)
    @test !isdefined(Main, :Comparison)
    results = Dict{String,Any}("julia" => string(VERSION), "lq" => check_lq(out),
        "paper" => check_cycle(out, :paper), "coupled" => check_cycle(out, :coupled))
    results["mars_local"] = check_mars(out)
    results["mars_zero"] = cold(first(mars_case(; seed = :zero, λ_scale = ones(6))), 1500)
    for (i, case) in enumerate(REV_CASES)
        days, N, Tmax, mf = case
        result = cold(multirev_case(case), 300)
        results["case$i"] = merge(result, Dict("days" => days, "N" => N, "Tmax_N" => Tmax,
            "paper_mass_kg" => mf))
    end
    rows = gtoc_boundaries()
    @test length(rows) == 25 && sum(r -> r.constraints, rows) == 126
    @test all(r -> r.propagation_inf < 1e-10 && r.match_inf == 0., rows)
    open(joinpath(out, "gtoc4.csv"), "w") do io
        println(io, join(keys(first(rows)), ','))
        for r in rows
            println(io, join(values(r), ','))
        end
    end
    results["gtoc4"] = Dict("status" => "boundary_checks_only", "phases" => length(rows),
        "max_propagation_error" => maximum(r -> r.propagation_inf, rows))
    file = joinpath(out, "verification.toml")
    open(io -> TOML.print(io, results; sorted = true), file, "w")
    @test isequal(TOML.parsefile(file), results)
    for key in sort(collect(keys(results)))
        r = results[key]
        r isa AbstractDict || continue
        println(key, " ", r["status"], " ", get(r, "iterations", ""), " f=", get(r, "f", "n/a"))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("pass one new directory")
    BLAS.set_num_threads(1)
    @testset "Papers, HDDP only" begin
        verification(only(ARGS))
    end
end
