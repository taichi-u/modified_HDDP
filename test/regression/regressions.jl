using LinearAlgebra

@testset "HDDP regression tests" begin
    H = HybridDifferentialDynamicProgramming
    init = load_trjdata_from_toml(joinpath(@__DIR__, "../../data/lqr_traj_iniguess001.toml"))
    config = load_config_from_toml(joinpath(@__DIR__, "../../data/lqr_config001.toml"))
    prob = HDDP(LQR(), init)

    @testset "F01 accepted trajectory" begin
        old = [1. 2. 3.; 0. -4. 2.]
        candidate = [1. 3. 5.; 0. 4. -2.]
        delta = similar(old)
        expected = candidate - old
        Comparison.accept_states!(old, candidate, delta)
        @test delta == expected
        @test old == candidate
        @test old !== candidate
        status, t, z = solve(prob; config..., is_silent=true)
        @test status == :optimal
        _, _, first_step = solve(prob; config..., is_silent=true, max_minor_iter=1)
        @test first(t, :state_step)[2] ≈ norm(first_step.x_all .- prob.x0)
        @test last(t, :state_step)[2] ≈ norm(z.x_all - first_step.x_all)
        @test last(t, :cost)[2] ≈ 14.394961763382803 atol=1e-12
    end

    @testset "F02 signed and cancelling residuals" begin
        for x0 in ([-1e-8, 0.], [1e-8, 0.], [6.85e-8, -1e-8])
            data = deepcopy(init)
            data["phase"][1]["state_node"] = x0
            st, trace, z = solve(HDDP(LQR(), data); is_silent=true)
            r = phase_constraint_func(prob.model, z.x_all[:, end], z.p)
            @test st == :optimal
            @test norm(r, Inf) < 1e-10
            @test last(trace, :phase_constraint)[2] == norm(r, Inf)
            @test length(trace[:cost]) >= 2
        end
    end

    @testset "F07 and F09 trajectory I/O" begin
        _, _, z = solve(prob; config..., is_silent=true)
        data = generate_trjdata(z)
        @test data["title"] == "HDDP solution"
        @test generate_trjdata(z; title="demo")["title"] == "demo"
        roundtrip = HDDP(LQR(), data)
        @test roundtrip.u_all_guess == z.u_all
        @test roundtrip.x0 == z.x_all[:, 1]
        push!(data["phase"], deepcopy(only(data["phase"])))
        @test_throws ArgumentError HDDP(LQR(), data)
        empty!(data["phase"])
        @test_throws ArgumentError HDDP(LQR(), data)
    end

    @testset "F10 and F14 solver termination" begin
        mktemp() do _, io
            st, t, _ = redirect_stdout(io) do
                solve(prob; config..., max_minor_iter=1)
            end
            @test st == :max_iterations
            @test length(t[:cost]) == 1 && last(t, :update)[2]
            @test occursin(r"Iterations:\s+1\b", read(seekstart(io), String))
        end
        @test first(solve(prob; max_minor_iter=0, is_silent=true)) == :max_iterations
        # Original empty-history reproducer, now also solvable by the flat QP path.
        flat = HDDP(LQR(cu=0., cxf=zeros(2)), init)
        settings = (; trust_region=(; Δ_ini=1e-8, Δ_min=1e-8), max_minor_iter=1)
        @test first(solve(flat; settings..., is_silent=true)) ==
              first(solve(flat; settings..., is_silent=false))
        radius = (; Δ_ini=1e-8, Δ_min=1e-8, Δ_max=1e-8, λ_max=0.)
        for silent in (true, false)
            st, t, _ = solve(prob; trust_region=radius, is_silent=silent, max_minor_iter=1)
            @test st == :trust_region_failed
            @test !haskey(t, :cost)
        end
    end

    @testset "F03 and F13 control limits" begin
        for model in (LQR, DoubleIntegrator)
            @test_throws ArgumentError model(max_thrust=-0.1)
            @test_throws ArgumentError model(max_thrust=NaN)
            m = model(max_thrust=0.8)
            g = stage_constraint_func(m, NaN, [-0.8 0. 0.8 0.81], NaN, NaN)
            @test g[1:3] ≈ [0., -0.64, 0.]
            @test g[4] > 0
        end
        for input in (0., 1.)
            d = deepcopy(init)
            d["phase"][1]["control_fwd"][1] .= input
            _, _, z = solve(HDDP(LQR(max_thrust=0.), d); max_minor_iter=0, is_silent=true)
            @test iszero(z.u_all)
            @test all(isfinite, z.x_all)
        end
        @test !H.controls_feasible(LQR(max_thrust=.8), [0. .81], 1e-10)
        @test !H.controls_feasible(LQR(), [0. NaN], 1e-10)
        @test_throws ArgumentError H.saturate!([0.], -1.)
        @test H.saturate!([3., 4.], 1.) ≈ [0.6, 0.8]
        @test H.saturate!([0.1], 1.) == [0.1]
    end

    @testset "F04, F05 and F12 trust region" begin
        opt = (; κ_easy=1e-3, λ_max=1e25, nearly_zero=1e-15, max_iter=1000,
               ϵ_svd=1e-8, scaling_for_λ=10.)
        qp(A, b, r=1.) = H.trustregion_quadprog(A, b, r, opt)
        for (A, b, s) in ((zeros(1, 1), [1.], [-1.]),
                          (zeros(2, 2), [3., 4.], [-.6, -.8]),
                          ([2. 0.; 0. 0.], [1., 0.], [-.5, 0.]),
                          (zeros(2, 2), zeros(2), zeros(2)),
                          ([3. 0.; 0. 2.], [0., 1.], [0., -.5]))
            B, st, step = qp(A, b)
            @test st == :optimal
            @test step ≈ s
            @test norm(B * step + b) < 1e-10
        end
        for (A, b) in (([2. 0.; 0. 0.], [1., 1.]), ([-1. 0.; 0. 1.], [0., 1.]),
                       ([-2. 0.; 0. -2.], [0., 0.]), ([-1. 0.; 0. 3.], [.05, 1.]))
            B, st, step = qp(A, b)
            @test st == :optimal
            @test norm(step) ≈ 1 atol=2e-8
            @test norm(B * step + b) < 1e-10
            @test eigmin(B) >= -1e-12
        end
        for bad in (NaN, Inf, -Inf)
            @test qp(ones(1,1), [bad])[2] == :inf_nan
            @test qp(fill(bad,1,1), [1.])[2] == :inf_nan
            @test qp(ones(1,1), [1.], bad)[2] == :inf_nan
        end
        @test qp(ones(1,1), [1.], 0.)[2] == :invalid_radius
        @test qp(ones(1,1), [1.], -1.)[2] == :invalid_radius
        @test abs(only(qp(fill(-1.,1,1), [0.])[3])) == 1
        @test qp(ones(1,1), [3.])[3] ≈ [-1.]
        @test Comparison.feasible_boundary([1.], ones(1,1), [.5], ones(1,1), [0.]) == [-1.]
        @test Comparison.feasible_boundary([1.], ones(1,1), [1.], ones(1,1), [0.]) == [1.]
        A = [-1. 0.; 0. -1.]
        constrained = Comparison.constrained_boundary(A, zeros(2), [1. 0.], [.6], 1., opt)
        @test constrained[1][1] ≈ .6
        @test norm(constrained[1]) ≈ 1
        @test isnothing(Comparison.constrained_boundary(A, zeros(2), [1. 0.], [1.1], 1., opt))

        # Exercise the policy actually used by backward_sweep, not just its QP.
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

    @testset "F06 and F11 propagation endpoints and STM ownership" begin
        D = H.Dynamics
        y = [1., 0., 0., 0., 1., 0., 1., 0., 0., 0.]
        for ctor in (D.TwoBodyPropagator, D.TwoBodySundmanPropagator)
            for stm in (true, false)
                initial = copy(y)
                tbp = ctor(initial, (0., .1); μ=1., need_stm=stm)
                out = D.propagate(tbp)
                again = D.propagate(tbp)
                @test last(out[1]) == .1
                @test initial == y == tbp.x0
                @test out[2][1:3,end] ≈ [cos(.1), sin(.1), 0.] atol=1e-9
                @test out[2] == again[2]
                if stm
                    @test out[3] == again[3]
                    @test out[4] == again[4]
                end
                @test_throws D.PropagationError D.propagate(tbp; maxiters=1, dt=.01, adaptive=false)
            end
            tbp = ctor(copy(y), (0., 1.); μ=1., need_stm=false)
            @test_throws D.PropagationError D.propagate(tbp; save_end=false, saveat=[.3])
        end
    end

    @testset "F08 undefined node and ordinary inclination" begin
        m = DestinySpiral(μ=1.)
        equator = [1.,0.,0.,0.,1.,0.,1.]
        @test_throws DomainError phase_constraint_func(m, equator, NaN)
        @test_throws DomainError phase_cost_func_diff(m, equator, NaN, H.Diffϕx(7))
        @test_throws DomainError phase_constraint_func_diff(m, equator, NaN, H.Diffψx(1,7))
        @test_throws DomainError phase_constraint_func(m, [1.,0.,0.,0.,-1.,1e-12,1.], NaN)
        cusp = [1.,0.,0.,0.,0.,1.,1.]
        @test isfinite(only(phase_constraint_func(m, cusp, NaN)))
        @test_throws DomainError phase_constraint_func_diff(m, cusp, NaN, H.Diffψx(1,7))
        inclined = [1.,0.,0.,0.,1.,.5,1.]
        @test only(phase_constraint_func(m, inclined, NaN)) ≈ .75*m.params.xf_target - 1.25
        d = phase_constraint_func_diff(m, inclined, NaN, H.Diffψx(1,7))
        @test all(isfinite, d.dx) && all(isfinite, d.dxx)
    end

    @testset "Rejection preserves the reference and reports no step" begin
        st, t, z = solve(prob; max_minor_iter=1, forward=(; safe_guard_param = .01), is_silent=true)
        @test st == :max_iterations
        @test !last(t, :update)[2] && !haskey(t, :state_step)
        @test iszero(z.u_all)
        @test iszero(z.x_all .- prob.x0)
        @test last(t, :phase_constraint)[2] == 10
    end

    @testset "LQR, bounded LQR and double integrator / Returned trajectories and restart costs" begin
        for (name, model, data, options) in (
            ("standard", LQR(), init, config),
            ("bounded", LQR(cxf=[.1,.1], max_thrust=.8), init,
                (; max_minor_iter=1000, trust_region=(; Δ_ini=1e5), forward=(; is_saturated=false))),
            ("integrator", DoubleIntegrator(), load_trjdata_from_toml(
                joinpath(@__DIR__, "../../data/doubleinteg_traj_iniguess001.toml")), (; max_minor_iter=1000)))
            st, t, z = solve(HDDP(model, data); options..., is_silent=true)
            @test st == :optimal
            @test norm(z.x_all[:,end], Inf) < get(options, :tol_feasible, 1e-10)
            @test maximum(abs, z.u_all) <= model.params.max_thrust + 1e-10
            states = dynamics_func(model, z.x_all[:,1:end-1], z.u_all, NaN, z.p)
            @test states ≈ z.x_all[:,2:end] atol=1e-12
            J = sum(stage_cost_func(model, z.x_all, z.u_all, NaN, z.p)) +
                phase_cost_func(model, z.x_all[:,end], z.p)
            @test J ≈ last(t, :cost)[2] atol=1e-12
            if name == "integrator"
                st2, t2, z2 = solve(HDDP(model, generate_trjdata(z)); is_silent=true)
                @test st2 == :optimal
                # Compare like-for-like totals exactly. The independent array sum above
                # can round differently from the solver's stage-by-stage accumulation.
                # 再開前後の逐次和は完全一致を要求。配列の独立総和は上の許容差で検査する。
                @test last(t2, :cost)[2] == last(t, :cost)[2]
                @test z.x_all == z2.x_all && z.u_all == z2.u_all
            end
        end
    end
end
