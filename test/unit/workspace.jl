module WorkspaceChecks
using HybridDifferentialDynamicProgramming, Test, LinearAlgebra, ForwardDiff
const H = HybridDifferentialDynamicProgramming
include("../../examples/paper/linear_quadratic.jl")
include("../../examples/paper/cycle.jl")

@testset "Stored and regenerated derivatives preserve the complete policy" begin
    @test_throws ArgumentError HDDPWorkspace(storage = :unknown)
    a, b = HDDPWorkspace(), HDDPWorkspace(storage = :recompute)
    for mode in (:paper, :coupled), prob in (paper_lq(), cycle_case())
        options = (; cyclic_boundary = mode, Δ_ini = 1e4, σ = .001)
        st, trace, z = solve(prob; options..., workspace = a)
        status, history, v = solve(prob; options..., workspace = b)
        @test status == st
        if mode == :paper && !isempty(prob.phases[1].w)
            # Includes a rejection sequence at the radius floor / 縮小限界までの棄却も比較。
            @test st in (:trust_region_failed, :first_order_converged)
            @test z.optimality.kkt_residual < 1e-7
        else
            @test is_converged(st)
        end
        @test isequal(history, trace)
        @test v.cost == z.cost && v.residual == z.residual
        @test v.optimality == z.optimality
        @test H.recursive_policy_data(v.policy) == H.recursive_policy_data(z.policy)
        @test isempty(b.stages)
        @test !isempty(a.products) && length(a.stages) == 2
        for (p, stage) in zip(prob.phases, first.(a.stages))
            n = size(stage.transition.D2, 1) + length(p.w) + size(p.u, 1)
            @test size(stage.transition.D2)[2:3] == (n, n)
        end
        copy_policy = deepcopy(H.recursive_policy_data(z.policy))
        solve(prob; workspace = a, max_minor_iter = 1)
        @test H.recursive_policy_data(z.policy) == copy_policy
        empty!(a)
        @test isempty(a.products) && isempty(a.stages)
    end
end

@testset "Control coordinates and both fixed-angle models" begin
    q = [.7, .2, -.3, .85]
    @test angle_command(q, 1) ≈ [.7, .85sin(.2)*cos(.3), .85cos(.2)*cos(.3), -.85sin(.3)]
    @test norm(thrust_heading(.5, .7)) ≈ 1
    @test_throws DimensionMismatch angle_command(zeros(3), 1)
    @test all(isfinite, ForwardDiff.jacobian(v -> angle_command(v, 1), q))
    for model in (TwoBodySundman(), DestinySpiral(r_min = .05)), native in (false, true)
        m = native ? (model isa TwoBodySundman ?
            TwoBodySundman(control_formulation = :magnitude_relaxed_direction) :
            DestinySpiral(r_min = .05, control_formulation = :magnitude_relaxed_direction)) : model
        x = [.4, .05, -.03, .1, 3.1, .3, 1.2]
        u = native ? [.15, 0., 1., 0.] : [0., .15m.params.max_thrust, 0.]
        prob = HDDP(m, Dict("phase" => [Dict("state_node" => x,
            "control_fwd" => [[v] for v in u], "lagrange_multiplier" => zeros(m.num_phase_constraints),
            "static_param" => Float64[])]))
        r = RecursiveHDDP(prob)
        st, trace, z = solve(r; max_minor_iter = 1, Δ_ini = .01)
        @test st != :numerical_failure && length(trace) == 1
        p = only(r.phases)
        @test p.dynamics(x, u, Float64[], 1) ≈ dynamics_func(m, x, u, 1, Float64[])
        @test p.stage_cost(x, u, Float64[], 1) ≈ only(stage_cost_func(m, reshape(x, :, 1),
            reshape(u, :, 1), NaN, Float64[]))
        @test z.method == :recursive_hddp && all(isfinite, only(z.phases).x)
    end
end
end
