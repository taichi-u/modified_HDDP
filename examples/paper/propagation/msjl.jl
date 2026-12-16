# julia --project=. examples/paper/propagation/msjl.jl NEW_DIRECTORY
# 固定慣性系の1時間例を三方式で比較する。RTN 多周回の比較とは独立。
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML

function compare_msjl(dir)
    root = joinpath(@__DIR__, "../../missions/two_arc_rendezvous")
    cfg, ini, sup = joinpath.(root, ("config-native001.toml", "iniguess001.toml", "hddp-native001.toml"))
    ispath(dir) && error("choose a new output directory")
    mkpath(dir)
    open(joinpath(dir, "msjl.csv"), "w") do io
        println(io, "propagation,settings,radius,sigma,lambda_r,lambda_v,status,quality,checks,accepted,terminal_inf_scaled,stationarity,mass_used_kg,mass_error_kg")
        trials = (("continuous_thrust", false), ("impulse_kepler", false), ("sundman", false),
                  ("impulse_kepler", true), ("sundman", true))
        for (mode, tuned) in trials
            # All five trials use the same original guess, bounds and tolerances.
            # 付属例の入力は変更せず、比較用の補足設定だけを別名で生成する。
            extra = TOML.parsefile(sup)
            tag = tuned ? "$mode-tuned" : mode
            trust = extra["solver"]["trust_region"]
            recursion = extra["solver"]["recursive"]
            if tuned
                trust["Δ_ini"] = mode == "sundman" ? .1 : .05
                recursion["sigma"] = 1e4
                if mode == "impulse_kepler"
                    recursion["lambda_scale"] = [fill(1e3, 3); ones(3)]
                end
            end
            extra["dynamics"]["propagation"] = mode
            input = joinpath(dir, "$tag.toml")
            open(f -> TOML.print(f, extra), input, "w")
            c = load_msjl_case(cfg, ini, input)
            st, t, z = solve(c.problem; c.options...)
            files = save_msjl_result(c, st, t, z, joinpath(dir, tag))
            d = TOML.parsefile(files.supplement)["diagnostics"]
            @test d["propagation"] == mode
            @test abs(d["mass_balance_error_kg"]) < 1e-9
            cold = load_msjl_case(cfg, files.guess, files.supplement)
            @test cold.problem.model.params.propagation == Symbol(mode)
            replay = last(solve(cold.problem; is_silent = true, max_minor_iter = 0))
            @test replay.x_all ≈ z.x_all atol = 2e-12
            scales = recursion["lambda_scale"]
            row = (mode, tuned ? "adjusted" : "original", trust["Δ_ini"], recursion["sigma"],
                   scales[1], scales[4], st, z.quality, length(values(t, :update)), d["accepted_updates"],
                   d["residual_inf_scaled"], d["last_stationarity"], d["mass_used_kg"], d["mass_balance_error_kg"])
            println(io, join(row, ','))
            println(row)
            flush(io)
            flush(stdout)
            if tuned || mode == "continuous_thrust"
                @test is_converged(st)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    compare_msjl(only(ARGS))
end
