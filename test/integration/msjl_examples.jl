module MSJLExampleChecks
using HybridDifferentialDynamicProgramming, Test, TOML, LinearAlgebra
const H = HybridDifferentialDynamicProgramming
include(joinpath(@__DIR__, "../../scripts/run-msjl.jl"))

@testset "MSJL example names and portable inputs" begin
    @test allunique(e.id for e in example_catalog)
    @test allunique(e.title for e in example_catalog)
    @test_throws ArgumentError example_paths("../invalid")
    @test main(["--list"]) == :listed
    for e in example_catalog
        @testset "$(e.title)" begin
            @test all(isfile, e.paths)
            @test all(path -> TOML.parsefile(path) isa Dict, e.paths)
            @test isfile(first(example_paths(e.id)))
            !isnothing(e.legacy) && @test example_paths(e.legacy) == e.paths
            c = load_msjl_case(e.paths...)
            @test c.problem isa HDDP
        end
    end
end

function check_case(e, dir)
    cfg, ini, sup = prepare_example(e.id, dir)
    @test_throws Base.IOError prepare_example(e.id, dir)
    c = load_msjl_case(cfg, ini, sup)
    p, opts = c.problem, c.options
    m = p.model
    native = endswith(e.id, "_4")
    coast = occursin("_coast_", e.id)
    @test p.nᵤ == (native ? 4 : 3)
    @test p.n_λ == (m isa TwoBodySundman ? 5 : 1)
    @test m.params.Δν == c.extra["fixed_angle"]["step_rad"]
    @test p.n_stage == (coast ? 3 : 1)
    @test p.x0 ≈ only(c.guess["phase"])["state_node"] ./ c.scale
    @test m.params.max_thrust * c.force ≈ c.tmax
    @test m.params.dm_eps == (native ? 0. : 1e-6)
    if coast
        @test m.params.μ ≈ 1.
        @test m.params.xf_target ≈ (m isa TwoBodySundman ? [1., 1.] : 5/3)
        @test H.cartesian_thrust(m, p.u_all_guess)[2, :] ≈ fill(.01 * m.params.max_thrust, 3)
    end
    # Input epochs are the time of the supplied controls. Check all knots.
    # 初期推定の全時刻を角度積分した時刻と比較する。
    _, _, start = solve(p; max_minor_iter = 0, is_silent = true)
    clock = thrust_history(m, start).elapsed_s
    @test c.tof .* only(c.guess["phase"])["tau_fwd"] ≈ clock rtol=1e-12
    st, t, z = solve(p; opts...)
    @test coast ? is_converged(st) : st == :max_iterations
    @test z.method == :recursive_hddp
    @test !isnothing(z.policy)
    orig = deepcopy((c.guess, c.extra))
    folder = joinpath(dir, "result")
    f = save_msjl_result(c, st, t, z, folder)
    @test isequal(orig, (c.guess, c.extra))
    @test sort(readdir(folder)) == sort(["iniguess001.toml", "hddp-result.toml",
        "hddp-policy.toml", "states.csv", "thrust.csv", "convergence.csv"])
    @test load_policy_from_toml(joinpath(folder, "hddp-policy.toml")).β_all == z.policy.β_all
    ph = only(TOML.parsefile(f.guess)["phase"])
    @test !any(k -> haskey(ph, k), ("lagrange_multiplier", "fixed_angle", "target_rv"))
    @test ph["control_fwd"] isa Vector{Float64}
    @test ph["tau_fwd"] isa Vector{Float64}
    @test haskey(ph, "native_control_fwd") == native
    doc = TOML.parsefile(f.supplement)
    d = doc["diagnostics"]
    @test doc["fixed_angle"] == c.extra["fixed_angle"]
    @test d["time_grid"] == "fixed_angle" && d["propagation"] == "sundman"
    @test !haskey(d, "residual_rv")
    @test length(d["residual_names"]) == p.n_λ == length(doc["lagrange_multiplier"])
    @test d["residual_scaled"] ≈ phase_constraint_func(m, z.x_all[:,end], z.p)
    @test d["cost"] ≈ last(t, :cost)[2] atol=1e-13
    @test abs(d["mass_balance_error_kg"]) < 1e-9
    elapsed = ph["tof_fwd"] .* ph["tau_fwd"]
    @test ph["tof_fwd"] == d["duration_s"]
    @test elapsed ≈ doc["thrust"]["elapsed_s"]
    @test c.et .+ elapsed ≈ doc["trajectory"]["et_s"]
    @test all(>(0), diff(elapsed))
    if occursin("ellipse", e.id)
        @test maximum(diff(elapsed)) - minimum(diff(elapsed)) > 1
    end
    # Remove the HDDP angle parameterization. Replay in seconds with a
    # continuous-thrust map to detect mislabeled or uniformized time grids.
    # 角度設定を外し、出力された時刻と制御で時間領域の方程式を再積分する。
    again = load_msjl_case(cfg, f.guess, f.supplement)
    @test again.problem.model.params == m.params
    @test again.problem.u_all_guess ≈ z.u_all
    @test again.problem.λ == z.λ
    @test again.options == opts
    _, _, replay = solve(again.problem; max_minor_iter=0, is_silent=true)
    @test replay.x_all ≈ z.x_all atol=1e-12
    x = copy(p.x0)
    for (k, dt) in enumerate(diff(elapsed))
        x = H.low_thrust_step(m.super_model isa TwoBodyProblem ? m.super_model :
            m.super_model.super_model, x, again.problem.u_all_guess[:,k], dt / m.params.tsf)
        @test x ≈ z.x_all[:, k+1] atol=1e-10 rtol=0
    end
end

@testset "Fixed-angle orbit examples and restart in physical time" begin
    mktempdir() do dir
        for e in example_catalog
            haskey(TOML.parsefile(e.paths[3]), "fixed_angle") || continue
            @testset "$(e.title)" begin
                check_case(e, joinpath(dir, e.id))
            end
        end
        cfg, ini, sup = example_paths("circular_orbit_coast_4")
        for change in (d -> d["fixed_angle"]["step_rad"] = 0.,
                       d -> d["fixed_angle"]["terminal"] = "invalid",
                       d -> d["fixed_angle"]["node_radius_km"] = 1.,
                       d -> delete!(d["fixed_angle"], "radius_km"),
                       d -> d["target_rv"] = zeros(6),
                       d -> d["lagrange_multiplier"] = zeros(6),
                       d -> d["dynamics"]["propagation"] = "continuous_thrust")
            d = TOML.parsefile(sup)
            change(d)
            file = joinpath(dir, "bad.toml")
            open(io -> TOML.print(io, d), file, "w")
            @test_throws ArgumentError load_msjl_case(cfg, ini, file)
        end
        bad = TOML.parsefile(ini)
        only(bad["phase"])["tau_fwd"] = [0., .3, .3, 1.]
        file = joinpath(dir, "bad-grid.toml")
        open(io -> TOML.print(io, bad), file, "w")
        @test_throws ArgumentError load_msjl_case(cfg, file, sup)
    end
end
end
