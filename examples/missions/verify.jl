# Run scripts/run-msjl.jl for case001 into OUTPUT/result first.
# 先に case001 を OUTPUT/result に保存し、CSV だけから独立に伝播する。
using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Test
include("rk4.jl")
include(joinpath(@__DIR__, "..", "paper", "four_control", "model.jl"))

const ROOT = normpath(@__DIR__, "../..")
const CASE = joinpath(@__DIR__, "case001")
const CFG, INI = joinpath.(CASE, ("config001.toml", "iniguess001.toml"))
numbers(path) = [parse.(Float64, split(line, ',')) for line in readlines(path)[2:end]]

function rk4_check(dir)
    # r [km], v [km/s], m [kg], F [N]. The commands in this example have unit
    # directions. 推力方向が単位長の例に限り、消費率を実推力の大きさから計算。
    states = numbers(joinpath(dir, "states.csv"))
    burns = numbers(joinpath(dir, "thrust.csv"))
    x = states[1][4:10]
    errors = Vector{Float64}[]
    for (i, u) in enumerate(burns)
        F = u[3:5]
        @test norm(F) ≈ u[6] ≈ u[7]
        x = rk4_endpoint(x, u[2] - u[1], (F,))
        # Keep both copies of the shared physical epoch / 接続点では両相の状態を確認。
        rows = filter(r -> abs(r[3] - u[12]) <= 1e-6, states)
        @test length(rows) == (i == 2 ? 2 : 1)
        for r in rows
            push!(errors, x - r[4:10])
        end
    end
    gap = states[3] - states[4]
    result = (; max_r_km = maximum(e -> norm(e[1:3]), errors),
        max_v_km_s = maximum(e -> norm(e[4:6]), errors), max_m_kg = maximum(e -> abs(e[7]), errors),
        link_r_km = norm(gap[4:6]), link_v_km_s = norm(gap[7:9]), link_m_kg = abs(gap[10]),
        link_t_s = abs(gap[3]))
    @test result.max_r_km < 1e-5 && result.max_v_km_s < 1e-10 && result.max_m_kg < 1e-8
    return result
end

function check_case(dest)
    dir = joinpath(dest, "result")
    saved = joinpath(dir, "hddp-result.toml")
    data = TOML.parsefile(saved)
    d = data["diagnostics"]
    c = load_msjl_case(CFG, INI, joinpath(CASE, "hddp001.toml"))
    st, trace, z = solve(c.problem; c.options..., workspace = HDDPWorkspace(storage = :recompute))
    @test is_converged(st) && string(st) == d["status"]
    @test [t.accepted for t in trace] == [h["accepted"] for h in data["history"]]
    @test z.optimality.kkt_residual ≈ d["returned_point"]["kkt_residual"] atol = 1e-14
    restart = load_msjl_case(CFG, joinpath(dir, "iniguess001.toml"), saved)
    replay = last(solve(restart.problem; max_minor_iter = 0))
    dx = maximum(norm(a.x - b.x, Inf) for (a, b) in zip(replay.phases, z.phases))
    @test dx < 1e-13
    return (; rk4_check(dir)..., restart_max_scaled = dx,
        recompute_kkt = z.optimality.kkt_residual, recompute_checks = length(trace))
end

function fuel_trial(dest)
    c = load_msjl_case(CFG, INI, joinpath(CASE, "fuel.toml"))
    run = solve(c.problem; c.options...)
    st, trace, z = run
    @test z.method == :recursive_hddp
    @test is_converged(st) || st == :max_iterations
    @test z.termination_reason != :criteria_met || z.residual_inf <= 1e-10
    files = save_msjl_result(c, run..., joinpath(dest, "fuel"))
    @test TOML.parsefile(files.supplement)["diagnostics"]["status"] == string(st)
    return (; status = string(st), checks = length(trace), residual = z.residual_inf,
        kkt = isnothing(z.optimality) ? NaN : z.optimality.kkt_residual)
end

function transfer_replay()
    c = load_msjl_case(joinpath(ROOT, "examples/missions/phases/config.toml"),
        joinpath(ROOT, "docs/review/2026-12-12-phases/results/transfer/iniguess.toml"),
        joinpath(@__DIR__, "transfer.toml"))
    _, trace, z = solve(c.problem; c.options...)
    @test isempty(trace) && z.method == :recursive_hddp
    a, b = z.phases
    δx = a.x[:, end] .* c.arcs[1].scale - b.x[:, 1] .* c.arcs[2].scale
    mf = b.x[7, end] * c.arcs[2].scale[7]
    @test mf ≈ 603.264130729545 atol = 1e-6
    @test z.residual_inf < 1e-7
    return (; checks = 0, mass_kg = mf, position_gap_km = norm(δx[1:3]),
        velocity_gap_km_s = norm(δx[4:6]), mass_gap_kg = abs(δx[7]), scaled = z.residual_inf)
end

function multi_rev(i)
    path = joinpath(ROOT, "docs/review/2026-12-15-four-control/results/case$i-policy.toml")
    ref = only(load_policy_from_toml(path).phases).ref
    p = four_case(i, :polar; ref.u, ref.λ)
    st, trace, z = solve(p; optimality = TIGHT, σ = 1., Δ_ini = (.01, .01, .003, .008)[i],
        Δ_max = .1, ϵ2 = .5, cutoff = 1e-12, safeguards = true, max_minor_iter = 1)
    @test is_converged(st) && !any(t -> t.accepted, trace)
    x = only(z.phases).x
    @test x ≈ ref.x atol = 1e-11
    return (; case = i, status = string(st), checks = length(trace), mass_kg = M * x[4, end],
        max_scaled_change = norm(x - ref.x, Inf), primal = z.residual_inf, kkt = z.optimality.kkt_residual)
end

function verify(dest)
    path = joinpath(dest, "verification.toml")
    (ispath(path) || ispath(joinpath(dest, "fuel"))) && error("use a new verification directory")
    results = Dict{String,Any}()
    @testset "Two arcs and stored controls" begin
        for (name, check) in (("rk4", () -> check_case(dest)), ("reference", transfer_replay),
                              ("fuel", () -> fuel_trial(dest)))
            results[name] = Dict(string(k) => v for (k, v) in pairs(check()))
            println(name, " ", results[name])
            flush(stdout)
        end
        results["multirevolution"] = [Dict(string(k) => v for (k, v) in pairs(multi_rev(i))) for i in 1:4]
    end
    open(io -> TOML.print(io, results; sorted = true), path, "w")
end

verify(only(ARGS))
