# julia --project=. examples/part2/scaling/run.jl NEW_OUTPUT_DIRECTORY
# 新しい出力先を指定。対照試験・継続計算・保存後の三次元検算を順に行う。
include(joinpath(@__DIR__, "solve.jl"))
include(joinpath(@__DIR__, "compare.jl"))
include(joinpath(@__DIR__, "terms.jl"))
include(joinpath(@__DIR__, "replay.jl"))
include(joinpath(@__DIR__, "curvature.jl"))

function model_tests()
    @test_throws ArgumentError reduced_case(1, -1.)
    @test_throws ArgumentError reduced_case(1, .01; weights = [1., 0., 1.])
    @test_throws DimensionMismatch reduced_case(1, .01; u = zeros(3, 39))
    @test_throws DomainError local_state([1., 1., .5, 1.])
    for s in ([1., 0., 0., 1.], [.76, .1, -.24, .8], [.87, -.1, .21, .7])
        @test elements(local_state(s)) ≈ s atol = 1e-14
    end
    for i in 1:4
        @test 0 < spiral_seed(i) < 1
        days, N, Tmax, _ = REV_CASES[i]
        dt = days * DAY * V / (L * N)
        p = only(reduced_case(i, 0.).phases)
        x = EARTH
        for u in ([0., .4, .3], [.7, -.35, .6], [1., .2, -.8])
            y = p.dynamics(elements(x), u, p.w, 1)
            x = impulse(x, rtn_frame(x) * heading(u), delta_v(x, u[1] * Tmax, dt), dt)
            @test y ≈ elements(x) atol = 1e-13
        end
    end
end

function study(dir)
    ispath(dir) && error("choose a new output directory: $dir")
    mkpath(dir)
    @testset "Units, rank and rotation invariance" begin
        model_tests()
        terminal_check(dir)
    end
    @testset "Controlled first-stage comparisons" begin
        compare_all(dir)
    end
    open(joinpath(dir, "path.csv"), "w") do path
        open(joinpath(dir, "terms.csv"), "w") do terms
            open(joinpath(dir, "solutions.csv"), "w") do solutions
                for i in 1:4
                    @testset "Case $i, HDDP and Cartesian replay" begin
                        seed_terms(terms, i)
                        status, z = run_path(path, i)
                        @test is_converged(status)
                        is_converged(status) || error("final stage failed, case $i")
                        tag = "case$i"
                        arc = only(z.phases)
                        score = log_terms(terms, i, :final, local_state(arc.x[:, end]), arc.λ, z.σ, false)
                        @test score ≈ z.cost + z.dual + z.σ * z.f^2 atol = 1e-13
                        check_policy(dir, tag, z)
                        physical = replay_orbit(dir, tag, i)
                        face = face_curvature(i, arc)
                        @test physical.inertial_error <= TIGHT.kkt_residual
                        @test physical.mass_kg ≈ M * arc.x[4, end] atol = 1e-8
                        @test abs(physical.da_km) < .030
                        @test physical.eccentricity < 1.5e-10
                        @test face.min_face > 0
                        @test face.fd ≈ face.min_face atol = 1e-8
                        @test face.stationarity_face <= TIGHT.kkt_residual
                        write_row(solutions, (; physical..., z.optimality..., face...))
                    end
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    study(only(ARGS))
end
