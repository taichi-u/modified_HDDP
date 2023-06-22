using HybridDifferentialDynamicProgramming
using Test
using TOML

@testset "HybridDifferentialDynamicProgramming.jl" begin

    # Load Data
    current_directory = dirname(abspath(@__FILE__))
    iniguess = TOML.parsefile(current_directory * "/../data/doubleinteg_traj_iniguess001.toml")

    # Load Model
    include(current_directory *"/../src/model_double_integrator.jl")
    using .DoubleIntegrator
    
    @testset "Test of model_double_integrator (Stage Cost)" begin

        u_all = iniguess["phase"][1]["control_fwd"]'
        l = stage_cost_func(NaN,u_all,NaN,NaN)

        @test size(u_all) == (1, 39)
        @test sum(l) == 16.88427038312816
    end

    @testset "Test of model_double_integrator (Dynamics)" begin
        x_all = [-2.0 -2.0 -1.9625
                  0.0 0.25 0.5]
        u_all = [1.0 1.0 1.0]

        x_next_all = dynamics_func(x_all,u_all,NaN,NaN)

        @test size(u_all) == (1, 3)
        @test x_next_all == [ -2.0  -1.9625  -1.8875
                              0.25  0.5  0.75]
    end

end
