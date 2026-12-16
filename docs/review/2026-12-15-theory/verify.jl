# Reproducible HDDP-only verification. Run with a fresh output directory.
# 比較用のモジュールを読み込まず、単相と多相の結果を新規ディレクトリに保存する。
using LinearAlgebra, Test, TOML, HybridDifferentialDynamicProgramming
include("compare.jl")

const H = HybridDifferentialDynamicProgramming
const root = normpath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(root, "test", "integration", "recursive_pair.jl"))

function verify(directory)
    ispath(directory) && error("choose a new output directory")
    mkpath(directory)
    @test !isdefined(Main, :Comparison) && !isdefined(H, :Comparison)
    @test all(k -> !isdefined(H, k), (:solve_projected, :solve_throttle, :solve_shooting, :MultiPhaseProblem))
    msjl = joinpath(root, "data", "msjl")
    cfg = joinpath(msjl, "config-native001.toml")
    c = load_msjl_case(cfg, joinpath(msjl, "iniguess001.toml"), joinpath(msjl, "hddp-native001.toml"))
    @test_throws ArgumentError solve(c.problem; throttle_step = :projected)
    @test_throws ArgumentError solve(c.problem; throttle_step = :sqp)

    # Compare two HDDP sweeps starting from the same input / 初期指令と乗数を共通化する。
    initial, multipliers = copy(c.problem.u_all_guess), copy(c.problem.λ)
    tol = c.options.tol_feasible
    old, history, _ = H.solve_hddp(c.problem, true; max_minor_iter = 250,
                                    tol_feasible = tol, is_silent = true)
    st, trace, z = solve(c.problem; c.options...)
    @test initial == c.problem.u_all_guess && multipliers == c.problem.λ
    @test st == :solved && z.policy.method == :hddp
    @test last(trace, :phase_constraint)[2] < tol
    @test last(trace, :curvature)[2] > 0 && last(trace, :stationarity)[2] < 1e-10
    files = save_msjl_result(c, st, trace, z, joinpath(directory, "native"))
    restart = load_msjl_case(cfg, files.guess, files.supplement)
    restarted, again, replay = solve(restart.problem; restart.options...)
    @test restarted == :solved && !any(values(again, :update))
    @test replay.x_all ≈ z.x_all atol = 1e-10

    # τ is dimensionless. Keep stationarity and feasibility separate at small ER.
    # τ は無次元。予測変化が小さくても停留性と実行可能性を個別に記録する。
    function summary(status, t)
        return Dict{String, Any}("status" => string(status), "iterations" => length(t[:update]),
            "accepted" => count(values(t, :update)), "residual_inf" => last(t, :phase_constraint)[2])
    end
    function seed(τ)
        p = deepcopy(c.problem)
        p.u_all_guess .= [τ, 0., 0., 0.]
        status, rows, arc = solve(p; c.options...)
        result = summary(status, rows)
        result["throttle"] = τ
        result["stationarity"] = last(rows, :stationarity)[2]
        result["curvature"] = last(rows, :curvature)[2]
        result["residual_l2"] = norm(phase_constraint_func(p.model, arc.x_all[:, end], arc.p))
        @test status != :solved || (result["residual_l2"] < tol &&
            result["stationarity"] < 1e-10 && result["curvature"] > 1e-13)
        return result
    end
    samples = [seed(τ) for τ in (0., .005, .1)]
    @test samples[1]["status"] != "solved" && samples[2]["status"] == "solved"

    transfer = TheoryTransfer.run(joinpath(directory, "results"))
    @test !isdefined(TheoryTransfer, :Comparison)
    stored = TOML.parsefile(joinpath(TheoryTransfer.reference, "hddp-result.toml"))
    b = TheoryTransfer.transfer_problem(TheoryTransfer.read_reference(stored), stored["lagrange_multiplier"])
    function retained(prob, σ)
        points = H.recursive_rollout(prob.phases)
        return Base.summarysize(H.expand_trajectory(prob.phases, points, σ))
    end
    report = Dict("julia" => string(VERSION), "tol_feasible" => tol,
        "original_hddp" => summary(old, history), "native_hddp" => summary(st, trace),
        "restart" => summary(restarted, again), "zero_direction" => samples,
        "transfer_f" => transfer["f"], "transfer_mass_kg" => transfer["mass_final_kg"],
        "initial_derivatives_bytes" => Dict("native" => retained(RecursiveHDDP(c.problem), 1e5),
                                            "transfer" => retained(b, 1000.)))
    path = joinpath(directory, "verification.toml")
    open(io -> TOML.print(io, report; sorted = true), path, "w")
    saved = TOML.parsefile(path)
    @test saved["restart"]["status"] == "solved" && saved["restart"]["accepted"] == 0
    @test saved["native_hddp"]["status"] == "solved" && saved["native_hddp"]["residual_inf"] < tol
    @test saved["transfer_f"] == transfer["f"]
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("pass one new output directory")
    BLAS.set_num_threads(1)
    @testset "Single-phase and transfer HDDP without comparison solvers" begin
        verify(only(ARGS))
    end
end
