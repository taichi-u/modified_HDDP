module PropagationChecks
include(joinpath(@__DIR__, "../../examples/paper/propagation/run.jl"))
const H = HybridDifferentialDynamicProgramming
const MODES = (:impulse_kepler, :continuous_thrust, :sundman)
const NATIVE = "magnitude_relaxed_direction"

@testset "Propagation is part of the dynamics" begin
    @test TwoBodyProblem().params.propagation == :continuous_thrust
    @test_throws ArgumentError TwoBodyProblem(; propagation = "unsupported")
    @test_throws ArgumentError TwoBodyProblem(; propagation = :impulse_kepler, μ = 0.)
    @test_throws ArgumentError TwoBodyProblem(; propagation = :sundman, dynamics = (; propagation = "impulse_kepler"))
    @test_throws ArgumentError TwoBodySundman(; propagation = :impulse_kepler)
    @test_throws ArgumentError DestinySpiral(; propagation = :continuous_thrust)
    @test_throws ArgumentError dynamics_settings((; propagation = "sundman", extra = true))
    @test_throws ArgumentError dynamics_settings(Dict("model" => "sundman"))
    @test_throws ArgumentError dynamics_settings(Dict("propagation" => true))
    @test_throws DomainError H.sundman_rate([1.,0.,0.,1.,0.,0.])
    @test_throws DomainError H.kepler_coast([1.,0.,0.], [0.,2.,0.], .1, 1.)
    for mode in MODES
        file = joinpath(@__DIR__, "../../examples/paper/propagation/$mode.toml")
        @test TwoBodyProblem(; dynamics_settings(file)...).params.propagation == mode
        @test TwoBodyProblem(; load_config_from_toml(file)...).params.propagation == mode
    end
end

@testset "Signed flow, mass law, derivatives in x, u and flight time" begin
    dt, limit = 2.5, .002
    common = (; lsf = L, tsf = L/V, msf = M, μ = MU, Δt = dt, max_thrust = limit,
                isp = .002, g0 = G0, dm_eps = 1e-10)
    for form in (NATIVE, "cartesian")
        u = form == NATIVE ? [.7, .6, -.8, 0.] : [.00084, -.00112, 0.]
        flow = form == NATIVE ? limit*u[1] : sqrt(dot(u,u) + common.dm_eps)
        A = flow * dt / (G0 * 2000 / V)
        jets = Dict()
        endpoints = Dict()
        for propagation in MODES
            m = TwoBodyProblem(; common..., propagation, control_formulation = form)
            F = TwoBodyMap(m, 1; duration_s = w -> w[1] * L/V)
            reverse = TwoBodyMap(m, 1; duration_s = dt * L/V, direction = :backward)
            x = F(EARTH, u, [dt], 1)
            @test reverse(x, u, [], 1) ≈ EARTH atol = 2e-11
            @test x[7] ≈ (propagation == :impulse_kepler ? exp(-A) : 1 - A) atol = 2e-13
            if form == NATIVE
                @test F(EARTH, [0., 0., 1., 0.], [dt], 1)[7] == 1.
                @test_throws DomainError F(EARTH, [1., 0., 2., 0.], [dt], 1)
                @test F(EARTH, [.7, .3, -.4, 0.], [dt], 1)[7] ≈ x[7] atol = 2e-13
            end
            jet = H.stage_transition(F, [EARTH; dt; u], 1:7, 8:8, 1)
            @test jet.D[:, 8] ≈ (F(EARTH, u, [dt+1e-5], 1) - F(EARTH, u, [dt-1e-5], 1)) / 2e-5 atol = 2e-9
            if propagation == :impulse_kepler
                @test jet.D2[7, 8, 8] ≈ x[7] * (A/dt)^2 atol = 2e-14
                @test jet.D[7, 7] ≈ x[7] * (1 + A) atol = 2e-14
            end
            df = dynamics_func_diff(m, reshape(EARTH, 7, 1), reshape(u, :, 1),
                                    0., [], H.DiffFxup(7, length(u), 0, 1))
            @test df.du[:, :, 1] ≈ jet.D[:, 9:end] rtol = 1e-9
            @test df.dxu[:, :, :, 1] ≈ jet.D2[:, 1:7, 9:end] rtol = 1e-9
            jets[propagation], endpoints[propagation] = jet, x
        end
        @test endpoints[:impulse_kepler][7] > endpoints[:continuous_thrust][7]
        @test norm(endpoints[:impulse_kepler] - endpoints[:continuous_thrust]) > 1e-4
        @test endpoints[:sundman] ≈ endpoints[:continuous_thrust] atol = 1e-11
        @test jets[:sundman].D ≈ jets[:continuous_thrust].D rtol = 1e-10
        @test jets[:sundman].D2 ≈ jets[:continuous_thrust].D2 rtol = 1e-10
    end
end

@testset "MSJL carries propagation across restarts" begin
    root = joinpath(@__DIR__, "../..", "examples", "missions", "two_arc_rendezvous")
    cfg, ini, sup = joinpath.(root, ("config-native001.toml", "iniguess001.toml", "hddp-native001.toml"))
    mktempdir() do dir
        file = joinpath(dir, "supplement.toml")
        extra = TOML.parsefile(sup)
        delete!(extra, "dynamics")
        write_extra() = open(io -> TOML.print(io, extra), file, "w")
        write_extra()
        @test load_msjl_case(cfg, ini, file).problem.model.params.propagation == :continuous_thrust
        for mode in MODES
            extra["dynamics"] = Dict("propagation" => string(mode))
            write_extra()
            c = load_msjl_case(cfg, ini, file)
            @test c.problem.model.params.propagation == mode
            @test_throws ArgumentError solve(c.problem; dynamics = (; propagation = mode))
            st, t, z = solve(c.problem; max_minor_iter = 0, is_silent = true)
            files = save_msjl_result(c, st, t, z, joinpath(dir, string(mode)))
            table = TOML.parsefile(files.supplement)
            @test table["diagnostics"]["propagation"] == string(mode)
            @test abs(table["diagnostics"]["mass_balance_error_kg"]) < 1e-9
            @test table["thrust"]["interpretation"] ==
                (mode == :impulse_kepler ? "equivalent_interval_force" : "constant_inertial_force")
            restart = load_msjl_case(cfg, files.guess, files.supplement)
            @test restart.problem.model.params.propagation == mode
            @test last(solve(restart.problem; max_minor_iter = 0, is_silent = true)).x_all ≈ z.x_all
        end
        config = TOML.parsefile(cfg)
        config["dynamics"]["propagation"] = "impulse_kepler"
        conflicting = joinpath(dir, "conflicting.toml")
        open(io -> TOML.print(io, config), conflicting, "w")
        @test_throws ArgumentError load_msjl_case(conflicting, ini, file)
    end
end

@testset "Part 2 §6, discrete warm start and fixed-time RTN" begin
    seed = only(load_policy_from_toml(joinpath(DISCRETE_RUN, "case1-policy.toml")).phases).ref
    @test_throws ArgumentError four_case(1, :polar; propagation = :unknown)
    s = Dict(mode => propagate_seed(four_case(1, :polar; seed.u, propagation = mode)) for mode in MODES)
    @test s[:impulse_kepler] ≈ seed.x[:, end] atol = 1e-12
    @test s[:continuous_thrust][4] * M ≈ 650.738 atol = 5e-4
    @test (s[:continuous_thrust][1] - 1) * R_TARGET * L ≈ 4467274.004 atol = .05
    @test s[:sundman] ≈ s[:continuous_thrust] atol = 1e-10
    @test propagate_seed(reduced_case(1, 0.; u = seed.u[1:3, :], propagation = :continuous_thrust)) ≈ s[:continuous_thrust]
    # Refit all four control rows. No earlier state or gain is supplied to the solver.
    # 初期値に状態・ゲインを含めず、終端残差と一次最適性の回復を検査する。
    z, row = optimize_arc(IOBuffer(), 1, :continuous_thrust, seed, 0, 0., 80)
    @test is_converged(row.status) && row.primal <= 1e-10 && row.kkt <= 1e-7
    @test row.mass_kg ≈ 655.8936 atol = 1e-3
    @test only(z.phases).u != seed.u
end
end
