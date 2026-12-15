using HybridDifferentialDynamicProgramming
using Test
using LinearAlgebra
using TOML
using ForwardDiff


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

        @test hddp_status == :optimal
        @test (length(trace[:cost]) - 1) == 1 # LQR must be solved by 1 iteration
        @test last(trace, :cost)[2] ≈ 14.393071762466771 atol = 1.0e-12
    end

    @testset "Run Constrained Linear-Quadratic Regurator Problem" begin
        # Solve Problem
        model = LQR(cxf=[1.0e-1, 1.0e-1], max_thrust=0.8)
        prob = HDDP(model, iniguess)
        hddp_status, trace, results = solve(prob, max_minor_iter=1000, trust_region=(; Δ_ini=1.0e+5), forward=(; is_saturated=false))

        @test hddp_status == :optimal
        # For the symmetric 39-stage problem, KKT gives u_k = clamp(c*(20-k), -T, T).
        # The first and last eight controls saturate. The terminal position fixes c.
        T = model.params.max_thrust
        c = (10 / (2 * 0.15 * 0.25) - T * sum(12:19)) / sum(abs2, 1:11)
        reference = clamp.(c .* (19:-1:-19), -T, T)
        @test c * 11 < T < c * 12
        @test maximum(abs, results.u_all) <= T + 1e-10
        @test vec(results.u_all) ≈ reference atol=1e-8
        @test last(trace, :cost)[2] ≈ sum(abs2, reference) atol=1e-10
        @test norm(results.x_all[:, end], Inf) < 1e-10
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
        l = stage_cost_func(model, NaN, u_all, NaN, NaN)

        @test size(u_all) == (1, 39)
        @test sum(l) ≈ 0.03900000000000003 atol = 1.0e-15
    end

    @testset "Test of model_double_integrator (Dynamics)" begin
        x_all = [-2.0 -2.0 -1.9625
            0.0 0.25 0.5]
        u_all = [1.0 1.0 1.0]

        x_next_all = dynamics_func(model, x_all, u_all, NaN, NaN)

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

        @test hddp_status == :optimal
        # @test (length(trace[:cost]) - 1) == 229
        @test last(trace, :cost)[2] ≈ 17.714080848623343 atol = 1.0e-10
        @test last(trace, :phase_constraint)[2] ≈ 0.0 atol = 1.0e-10

        # Reoptimization
        prob_reopt = HDDP(model, iniguess_reopt)
        hddp_status, trace, results = solve(prob_reopt)

        @test hddp_status == :optimal
        @test (length(trace[:cost]) - 1) == 0
        @test last(trace, :cost)[2] ≈ 17.714080848623343 atol = 1.0e-10
        @test last(trace, :phase_constraint)[2] ≈ 0.0 atol = 1.0e-10
    end

    @testset "Two Body Problem Analytical Differentiation" begin

        # Load Model
        model = TwoBodyProblem()

        # Set parameters
        nₓ = 7
        nᵤ = 3
        nₚ = 1
        n_g = 1
        n_λ = 6
        n_stage = 1

        # Dynamics Differentiation
        @testset "Dynamics Function" begin
            # Conditions
            x_all = [1.05782e8, -2.05782e8, 5000.0, 15.0, 15.0, 1.0, 100.0]
            u_all = rand(Float64, (nᵤ, 1))

            # Analytical Differentiation
            df = HybridDifferentialDynamicProgramming.DiffFxup(nₓ, nᵤ, nₚ, n_stage)
            df = dynamics_func_diff(model, x_all, u_all, NaN, NaN, df)

            # Autonomous Differentiation
            function func_fy_dyn(y_)
                x_all_ = y_[1:nₓ]
                u_all_ = y_[nₓ+1:nₓ+nᵤ]
                return dynamics_func(model, x_all_, u_all_, NaN, NaN)
            end

            y = vcat(x_all, u_all)
            df_dy_autodiff = ForwardDiff.jacobian(func_fy_dyn, y)
            d2f_dy2_autodiff = reshape(ForwardDiff.jacobian(y -> ForwardDiff.jacobian(func_fy_dyn, y), y), nₓ, nₓ + nᵤ, nₓ + nᵤ)

            @test df_dy_autodiff[1:nₓ, 1:nₓ] ≈ df.dx atol = 1.0e-13
            @test df_dy_autodiff[1:nₓ, nₓ+1:nₓ+nᵤ] ≈ df.du atol = 1.0e-13
            @test d2f_dy2_autodiff[1:nₓ, 1:nₓ, 1:nₓ] ≈ df.dxx atol = 1.0e-13
            @test d2f_dy2_autodiff[1:nₓ, 1:nₓ, nₓ+1:nₓ+nᵤ] ≈ df.dxu atol = 1.0e-13
            @test d2f_dy2_autodiff[1:nₓ, nₓ+1:nₓ+nᵤ, nₓ+1:nₓ+nᵤ] ≈ df.duu atol = 1.0e-13

        end

        # Stage Cost Differentiation
        @testset "Stage Cost Function" begin
            # Conditions
            u_all = rand(Float64, (nᵤ, 1))

            # Analytical Differentiation
            dl = HybridDifferentialDynamicProgramming.DiffLxup(nₓ, nᵤ, nₚ, n_stage)
            dl = stage_cost_func_diff(model, NaN, u_all, NaN, NaN, dl)

            # Autonomous Differentiation
            function func_fy_cost(y_)
                return stage_cost_func(model, NaN, y_, NaN, NaN)
            end

            df_dy_autodiff = ForwardDiff.jacobian(func_fy_cost, u_all)
            d2f_dy2_autodiff = ForwardDiff.jacobian(u_all -> ForwardDiff.jacobian(func_fy_cost, u_all), u_all)

            @test vec(df_dy_autodiff) ≈ dl.du[1:nᵤ, 1] atol = 1.0e-13
            @test d2f_dy2_autodiff ≈ dl.duu[1:nᵤ, 1:nᵤ, 1] atol = 1.0e-13
        end

        # Terminal Cost Differentiation
        @testset "Terminal Cost Function" begin
            # Conditions
            xf = rand(Float64, nₓ)

            # Analytical Differentiation
            dϕ = HybridDifferentialDynamicProgramming.Diffϕx(nₓ)
            dϕ = phase_cost_func_diff(model, xf, NaN, dϕ)

            # Autonomous Differentiation
            function func_fy_pcost(y_)
                return phase_cost_func(model, y_, NaN)
            end

            df_dy_autodiff = ForwardDiff.gradient(func_fy_pcost, xf)
            d2f_dy2_autodiff = ForwardDiff.jacobian(xf -> ForwardDiff.gradient(func_fy_pcost, xf), xf)

            @test df_dy_autodiff ≈ dϕ.dx atol = 1.0e-15
            @test d2f_dy2_autodiff ≈ dϕ.dxx atol = 1.0e-15
        end

        # Stage Constraint Differentiation
        @testset "Stage Constraint Function" begin
            u_all = rand(Float64, (nᵤ, 1))

            # Analytical Differentiation                
            dg = HybridDifferentialDynamicProgramming.DiffGxup(nₓ, nᵤ, nₚ, n_g, n_stage)
            dg = stage_constraint_func_diff(model, NaN, u_all, NaN, NaN, dg)

            # Autonomous Differentiation
            function func_fy_sconstr(y_)
                return stage_constraint_func(model, NaN, y_, NaN, NaN)
            end
            fy_autodiff = func_fy_sconstr(u_all)
            df_dy_autodiff = ForwardDiff.jacobian(func_fy_sconstr, u_all)

            @test df_dy_autodiff ≈ dg.du[:, :, n_stage] atol = 1.0e-15
        end

        # Terminal Constraint Differentiation
        @testset "Terminal Constraint Function" begin
            xf = rand(Float64, nₓ)

            # Analytical
            dψ = HybridDifferentialDynamicProgramming.Diffψx(n_λ, nₓ)
            dψ = phase_constraint_func_diff(model, xf, NaN, dψ)

            # Autonomous Differentiation
            function func_fy_pconstr(y_)
                return phase_constraint_func(model, y_, NaN)
            end
            df_dy_autodiff = ForwardDiff.jacobian(func_fy_pconstr, xf)
            d2f_dy2_autodiff = reshape(ForwardDiff.jacobian(xf -> ForwardDiff.jacobian(func_fy_pconstr, xf), xf), n_λ, nₓ, nₓ)

            @test df_dy_autodiff ≈ dψ.dx atol = 1.0e-15
            @test d2f_dy2_autodiff ≈ dψ.dxx atol = 1.0e-15
        end

    end


    @testset "Two Body Problem (with Sundman Transformation) Analytical Differentiation" begin

        # Load Model
        model = TwoBodySundman()

        # Set parameters
        nₓ = 7
        nᵤ = 3
        nₚ = 1
        n_g = 1
        n_λ = 5
        n_stage = 1

        # Dynamics Differentiation
        @testset "Dynamics Function" begin
            # Conditions
            x_all = [+4.21650, 0.001, 0.001, 0.1, 3.0746297994327265, 0.1, 1000.0]
            u_all = 2.0 * rand(Float64, (nᵤ, 1))

            # Analytical Differentiation
            df = HybridDifferentialDynamicProgramming.DiffFxup(nₓ, nᵤ, nₚ, n_stage)
            df = dynamics_func_diff(model, x_all, u_all, NaN, NaN, df)

            # Autonomous Differentiation
            function func_fy_dyn(y_)
                x_all_ = y_[1:nₓ]
                u_all_ = y_[nₓ+1:nₓ+nᵤ]
                return dynamics_func(model, x_all_, u_all_, NaN, NaN)
            end

            y = vcat(x_all, u_all)
            df_dy_autodiff = ForwardDiff.jacobian(func_fy_dyn, y)
            d2f_dy2_autodiff = reshape(ForwardDiff.jacobian(y -> ForwardDiff.jacobian(func_fy_dyn, y), y), nₓ, nₓ + nᵤ, nₓ + nᵤ)

            @test df_dy_autodiff[1:nₓ, 1:nₓ] ≈ df.dx atol = 1.0e-13
            @test df_dy_autodiff[1:nₓ, nₓ+1:nₓ+nᵤ] ≈ df.du atol = 1.0e-13
            @test d2f_dy2_autodiff[1:nₓ, 1:nₓ, 1:nₓ] ≈ df.dxx atol = 1.0e-13
            @test d2f_dy2_autodiff[1:nₓ, 1:nₓ, nₓ+1:nₓ+nᵤ] ≈ df.dxu atol = 1.0e-13
            @test d2f_dy2_autodiff[1:nₓ, nₓ+1:nₓ+nᵤ, nₓ+1:nₓ+nᵤ] ≈ df.duu atol = 1.0e-13

        end

        # Terminal Cost Differentiation
        @testset "Terminal Cost Function" begin
            # Conditions
            xf = rand(Float64, nₓ)

            # Analytical Differentiation
            dϕ = HybridDifferentialDynamicProgramming.Diffϕx(nₓ)
            dϕ = phase_cost_func_diff(model, xf, NaN, dϕ)

            # Autonomous Differentiation
            function func_fy_pcost(y_)
                return phase_cost_func(model, y_, NaN)
            end

            df_dy_autodiff = ForwardDiff.gradient(func_fy_pcost, xf)
            d2f_dy2_autodiff = ForwardDiff.jacobian(xf -> ForwardDiff.gradient(func_fy_pcost, xf), xf)

            @test df_dy_autodiff ≈ dϕ.dx atol = 1.0e-14
            @test d2f_dy2_autodiff ≈ dϕ.dxx atol = 1.0e-13
        end


        # Terminal Constraint Differentiation
        @testset "Terminal Constraint Function" begin
            xf = rand(Float64, nₓ)

            # Analytical
            dψ = HybridDifferentialDynamicProgramming.Diffψx(n_λ, nₓ)
            dψ = phase_constraint_func_diff(model, xf, NaN, dψ)

            # Autonomous Differentiation
            function func_fy_pconstr(y_)
                return phase_constraint_func(model, y_, NaN)
            end
            df_dy_autodiff = ForwardDiff.jacobian(func_fy_pconstr, xf)
            d2f_dy2_autodiff = reshape(ForwardDiff.jacobian(xf -> ForwardDiff.jacobian(func_fy_pconstr, xf), xf), n_λ, nₓ, nₓ)

            @test df_dy_autodiff ≈ dψ.dx atol = 1.0e-14
            @test d2f_dy2_autodiff ≈ dψ.dxx atol = 1.0e-14
        end

    end



    @testset "DESTINY+ Cost Analytical Differentiation" begin

        # Load Model
        model = DestinySpiral()

        # Set parameters
        nₓ = 7
        nᵤ = 3
        nₚ = 1
        n_g = 1
        n_λ = 1
        n_stage = 1

        # Stage Cost Differentiation
        @testset "Stage Cost Function" begin
            # Conditions
            x_all = [ -2.804519931452000e-01, 3.639610237859236e-01, -5.023527225575104e-01, -2.057809630000000e+00, 7.171722612004633e-02, -3.000720708944175e-02, 4.558732000000000 ]
            u_all = rand(Float64, (nᵤ, 1))

            # Analytical Differentiation
            dl = HybridDifferentialDynamicProgramming.DiffLxup(nₓ, nᵤ, nₚ, n_stage)
            dl = stage_cost_func_diff(model, x_all, u_all, NaN, NaN, dl)

            # Autonomous Differentiation
            function func_fy_cost(y_)
                return stage_cost_func(model, y_, u_all, NaN, NaN)
            end

            df_dy_autodiff = ForwardDiff.jacobian(func_fy_cost, x_all)
            d2f_dy2_autodiff = ForwardDiff.jacobian(x_all -> ForwardDiff.jacobian(func_fy_cost, x_all), x_all)

            @test vec(df_dy_autodiff) ≈ dl.dx[1:nₓ, 1] atol = 1.0e-13
            @test d2f_dy2_autodiff ≈ dl.dxx[1:nₓ, 1:nₓ, 1] atol = 1.0e-13
        end

    end
end

include("regressions.jl")
include("msjl.jl")
include(joinpath(@__DIR__, "..", "comparison", "Comparison.jl"))
using .Comparison
include("thrust.jl")
include("msjl_thrust.jl")
include("physics.jl")
include("policy.jl")
include("static_parameters.jl")
include("reverse_time.jl")
include("multiphase.jl")
include("shooting_derivatives.jl")
include("msjl_phases.jl")
include("restart.jl")
include("smooth_controls.jl")
include("guards.jl")
include("recursive.jl")
include("paper_audit.jl")
include("termination.jl")
include("acceptance.jl")
include("paper_orbits.jl")
include("propagation.jl")
