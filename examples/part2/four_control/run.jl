# julia --project=. examples/part2/four_control/run.jl NEW_OUTPUT_DIRECTORY
# 新しい出力先に4変数の直接試行・初期化・再伝播の記録をまとめる。
include(joinpath(@__DIR__, "model.jl"))
include(joinpath(@__DIR__, "verify.jl"))
include(joinpath(@__DIR__, "..", "scaling", "replay.jl"))
include(joinpath(@__DIR__, "..", "scaling", "curvature.jl"))

function controls_only(io, i)
    # Standalone direct runs and separate checks of the previous solution.
    # 以前の解を使う比較は独立に実行し、新しい経路の初期値に使わない。
    four_trial(io, i, :direct, :cartesian)
    four_trial(io, i, :polar_direct, :polar)
    path = joinpath(@__DIR__, "..", "..", "..", "docs", "review", "2026-12-15-scaling",
                    "results", "case$i-policy.toml")
    old = only(load_policy_from_toml(path).phases).ref
    u = reduce(hcat, ([q[1]; heading(q)] for q in eachcol(old.u)))
    status, z = four_trial(io, i, :previous, :cartesian; u, λ = old.λ)
    @test is_converged(status)
    @test only(z.phases).u == u
    @test only(z.phases).x ≈ old.x atol = 1e-11
    return old.x[4, end] * M
end

function verify_solution(dir, io, i, z, old_mass)
    tag = "case$i"
    arc = only(z.phases)
    check_policy(dir, tag, z)
    saved = only(load_policy_from_toml(joinpath(dir, "$tag-policy.toml")).phases).ref
    directions = direction_audit(dir, i, saved)
    # ρ is verified above. Reuse the unit-direction check on the active face only.
    # 全噴射区間で ρ = 1 を確認した後に、方向角と推力率の接空間で曲率を調べる。
    physical = replay_orbit(dir, tag, i)
    face = face_curvature(i, (; saved.x, u = saved.u[1:3, :], saved.λ))
    @test physical.inertial_error <= TIGHT.kkt_residual
    @test physical.mass_kg ≈ M * arc.x[4, end] atol = 1e-8
    @test abs(physical.da_km) < .030
    @test physical.eccentricity < 1.5e-10
    @test face.min_face > 0
    @test face.fd ≈ face.min_face atol = 1e-8
    @test face.stationarity_face <= TIGHT.kkt_residual
    @test directions.firing + physical.coast_stages == physical.intervals

    # Recompute the four-control KKT conditions using dR,dT,dN with ||d|| ≤ 1.
    # 実際に最適化した解を方向3成分に戻し、同じ点のKKT条件を別座標で再評価。
    u = cartesian_controls(arc.u)
    status, raw = four_trial(io, i, :recheck, :cartesian; u, λ = arc.λ, cap = 1, record = true)
    @test is_converged(status)
    @test only(raw.phases).u == u
    @test only(raw.phases).x ≈ arc.x atol = 1e-11
    check_policy(dir, "$tag-cartesian", raw)
    return (; physical..., directions..., z.optimality..., face..., old_mass,
        delta_vs_angles_kg = physical.mass_kg - old_mass,
        cartesian_kkt = raw.optimality.kkt_residual,
        cartesian_curvature = raw.optimality.minimum_reduced_eigenvalue)
end

function four_study(dir)
    ispath(dir) && error("choose a new directory: $dir")
    mkpath(dir)
    @testset "Four controls and zero coast flow" begin
        test_commands()
    end
    open(joinpath(dir, "path.csv"), "w") do io
        open(joinpath(dir, "solutions.csv"), "w") do output
            for i in 1:4
                @testset "Case $i, four controls from a spiral seed" begin
                    status, z = four_path(io, i)
                    @test is_converged(status)
                    is_converged(status) || error("final stage failed, case $i")
                    old_mass = controls_only(io, i)
                    solution = verify_solution(dir, io, i, z, old_mass)
                    write_row(output, solution)
                    println(solution)
                    flush(stdout)
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    four_study(only(ARGS))
end
