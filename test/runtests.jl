using HybridDifferentialDynamicProgramming
using Test
using TOML


@testset "LQR Problem" begin

    # Load Data
    current_directory = dirname(abspath(@__FILE__))
    iniguess = load_trjdata_from_toml(current_directory * "/../data/lqr_traj_iniguess001.toml")
    config = load_config_from_toml(current_directory * "/../data/lqr_config001.toml")

    @testset "Run Linear-Quadratic Regurator Problem" begin
        # Solve Problem
        model = LQR()
        prob = HDDP(model, iniguess)
        hddp_status, trace, results = solve(prob; config...)

        @test hddp_status == :solved
        @test (length(trace[:cost]) - 1) == 1 # LQR must be solved by 1 iteration
        @test last(trace, :cost)[2] ≈ 14.393071762466771 atol = 1.0e-12
    end

    @testset "Run Constrained Linear-Quadratic Regurator Problem" begin
        # Solve Problem
        model = LQR(cxf=[1.0e-1, 1.0e-1], u_ub=0.8)
        prob = HDDP(model, iniguess)
        hddp_status, trace, results = solve(prob, max_minor_iter=1000, trust_region=(; Δ_ini=1.0e+5))

        @test hddp_status == :solved
        @test (length(trace[:cost]) - 1) == 5
        @test last(trace, :cost)[2] ≈ 14.467425073837655 atol = 1.0e-12
        @test last(trace, :phase_constraint)[2] ≈ 0.0 atol = 1.0e-12
    end
end


@testset "Double Integrator Problem" begin

    # Load Data
    current_directory = dirname(abspath(@__FILE__))
    iniguess = load_trjdata_from_toml(current_directory * "/../data/doubleinteg_traj_iniguess001.toml")
    config = load_config_from_toml(current_directory * "/../data/doubleinteg_config001.toml")

    # Load Model
    model = DoubleIntegrator()

    @testset "Test of model_double_integrator (Stage Cost)" begin

        u_all = reduce(hcat, iniguess["phase"][1]["control_fwd"])'
        l = model.stage_cost_func(NaN, u_all, NaN, NaN)

        @test size(u_all) == (1, 39)
        @test sum(l) == 0.03900000000000003
    end

    @testset "Test of model_double_integrator (Dynamics)" begin
        x_all = [-2.0 -2.0 -1.9625
            0.0 0.25 0.5]
        u_all = [1.0 1.0 1.0]

        x_next_all = model.dynamics_func(x_all, u_all, NaN, NaN)

        @test size(u_all) == (1, 3)
        @test x_next_all == [-2.0 -1.9625 -1.8875
            0.25 0.5 0.75]
    end

    @testset "Run Double Integrator Problem" begin
        # Solve Problem
        model = DoubleIntegrator()
        prob = HDDP(model, iniguess)
        hddp_status, trace, results = solve(prob; config...)
        iniguess_reopt = generate_trjdata(results, title="Reoptimization", comment="N/A")

        @test hddp_status == :solved
        # @test (length(trace[:cost]) - 1) == 229
        @test last(trace, :cost)[2] ≈ 17.714080848623343 atol = 1.0e-10
        @test last(trace, :phase_constraint)[2] ≈ 0.0 atol = 1.0e-10

        # Reoptimization
        prob_reopt = HDDP(model, iniguess_reopt)
        hddp_status, trace, results = solve(prob_reopt)

        @test hddp_status == :solved
        @test (length(trace[:cost]) - 1) == 0
        @test last(trace, :cost)[2] ≈ 17.714080848623343 atol = 1.0e-10
        @test last(trace, :phase_constraint)[2] ≈ 0.0 atol = 1.0e-10
    end
end
