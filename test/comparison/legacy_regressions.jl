@testset "Legacy HDDP / Accepted state differences and trust-region boundaries" begin
    H = HybridDifferentialDynamicProgramming
    init = load_analytical_case("lqr").guess
    @testset "F01 accepted trajectory" begin
        old = [1. 2. 3.; 0. -4. 2.]
        candidate = [1. 3. 5.; 0. 4. -2.]
        delta = similar(old)
        expected = candidate - old
        Comparison.accept_states!(old, candidate, delta)
        @test delta == expected
        @test old == candidate
        @test old !== candidate
    end
    @testset "F04, F05 and F12 trust region" begin
        opt = (; κ_easy=1e-3, λ_max=1e25, nearly_zero=1e-15, max_iter=1000,
               ϵ_svd=1e-8, scaling_for_λ=10.)
        @test Comparison.feasible_boundary([1.], ones(1,1), [.5], ones(1,1), [0.]) == [-1.]
        @test Comparison.feasible_boundary([1.], ones(1,1), [1.], ones(1,1), [0.]) == [1.]
        A = [-1. 0.; 0. -1.]
        constrained = Comparison.constrained_boundary(A, zeros(2), [1. 0.], [.6], 1., opt)
        @test constrained[1][1] ≈ .6
        @test norm(constrained[1]) ≈ 1
        @test isnothing(Comparison.constrained_boundary(A, zeros(2), [1. 0.], [1.1], 1., opt))

        # Test the backward policy / 後退計算で返す制御則も検査する。
        d = deepcopy(init)
        d["phase"][1]["state_node"] = zeros(2)
        d["phase"][1]["control_fwd"] = [[0.]]
        p = HDDP(LQR(cu=-.5, cxf=zeros(2)), d)
        z = Trajectory(zeros(2,2), zeros(1,1), zeros(2), [10.])
        policy = ControlPolicy(zeros(1,1), zeros(1,2,1), zeros(1,2,1))
        dif = Differentials(H.DiffFxup(2,1,1,1), H.DiffLxup(2,1,1,1), H.Diffϕx(2),
                            H.DiffGxup(2,1,1,1,1), H.Diffψx(2,2))
        options = (; trust_region=opt, backward=(; near_zero_s=1e-20, is_silent_quadprog=true, safe_guard_param=1e3))
        Comparison.forward_sweep_diff(p, z, dif, options)
        st, _, _, policy, _ = Comparison.backward_sweep(p, Comparison.OSQP.Model(), z, zeros(2,2), dif, 1.,
            zeros(2,2), H.DiffVxλ(2,2,1), policy, zeros(2), options)
        @test st == :backward_success
        @test abs(only(policy.α_all)) ≈ 1
    end
end
