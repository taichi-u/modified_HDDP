module UnifiedSolverChecks
using HybridDifferentialDynamicProgramming, Test, LinearAlgebra, TOML
const H = HybridDifferentialDynamicProgramming
const data = joinpath(@__DIR__, "..", "..", "data")

function check_model(prob; Δ_ini = .01)
    # Explicit unit scales isolate the input adapter / 単位スケールで入口の差だけを検査
    initial = deepcopy((prob.x0, prob.u_all_guess, prob.λ, prob.p))
    u_scale, λ_scale = ones(prob.nᵤ), ones(prob.n_λ)
    phase = HDDPPhase(prob; u_scale, λ_scale)
    phases = HDDP([phase])
    @test prob isa HDDP && phases isa HDDP && phases isa RecursiveHDDP
    @test only(HDDP(phase).phases) === phase
    @test phase.u == only(RecursiveHDDP(prob).phases).u
    workspace = HDDPWorkspace()
    common = (; max_minor_iter = 1, Δ_ini, ϵ2 = .1, σ = 1., tol_stationarity = 1e-5,
                tol_feasible = 1e-10, workspace)
    events = NamedTuple[]
    st, t, z = solve(prob; common..., recursive = (; u_scale, lambda_scale = λ_scale),
                     is_silent = true, on_iteration = event -> push!(events, event))
    @test !isempty(workspace.stages)
    st2, rows, r = solve(phases; common...)
    point = only(r.phases)
    @test st == st2 && st != :numerical_failure
    @test z.method == r.method == :recursive_hddp
    @test z.x_all == point.x && z.u_all == point.u && z.λ == point.λ
    @test z.p == prob.p && (prob.x0, prob.u_all_guess, prob.λ, prob.p) == initial
    @test z.quality == r.quality && isequal(z.optimality, r.optimality)
    @test length(rows) == length(t[:update]) == length(events) == 1
    @test only(events) == (; iteration = 1, r.cost, r.residual_inf, accepted = only(rows).accepted)
    @test last(t, :decision)[2] == string(only(rows).decision)
    @test last(t, :trust_radius_after)[2] == only(rows).Δ_next
    @test last(t, :cost)[2] == r.cost && last(t, :phase_constraint)[2] == r.residual_inf
    @test isnothing(z.policy) == isnothing(r.policy)
    if !isnothing(z.policy)
        for name in (:dynamic, :static, :multiplier)
            @test getproperty(z.policy, name) == getproperty(r.policy, name)
        end
        @test z.policy.x_ref == only(r.policy.phases).ref.x
        if z.policy.outcome == :accepted
            for k in axes(z.u_all, 2)
                @test policy_control(prob.model, z.policy, k, z.x_all[:, k]) ≈ z.u_all[:, k] atol = 1e-13
            end
        end
    end
end

@testset "Model, explicit phase and phase vector use one recursive solver" begin
    for sym in (:solve_hddp, :solve_native, :backward_sweep, :forward_sweep_diff,
                :solve_projected, :solve_shooting, :OSQP, :Comparison)
        @test !isdefined(H, sym)
    end
    @test_throws ArgumentError HDDP(HDDPPhase[])
    for (model, file) in ((LQR(), "lqr"), (DoubleIntegrator(), "doubleinteg"))
        check_model(HDDP(model, load_trjdata_from_toml(joinpath(data, file * "_traj_iniguess001.toml"))))
    end
    ms(file) = joinpath(data, "msjl", file * "001.toml")
    for s in ("", "-native")
        c = load_msjl_case(ms("config" * s), ms("iniguess"), ms("hddp" * s))
        check_model(c.problem)
        status, trace, traj = solve(c.problem; c.options...)
        @test is_converged(status)
        @test H.msjl_diagnostics(c, status, trace, traj)["diagnostics"]["method"] == "recursive_hddp"
        @test traj.optimality.primal_feasibility <= c.options.tol_feasible
    end
    for form in (:cartesian, :magnitude_relaxed_direction)
        for m in (TwoBodySundman(control_formulation = form), DestinySpiral(r_min = .05, control_formulation = form))
            u = form == :cartesian ? [0., .15m.params.max_thrust, 0.] : [.15, 0., 1., 0.]
            check_model(HDDP(m, Dict("phase" => [Dict("state_node" => [.4, .05, -.03, .1, 3.1, .3, 1.2],
                "control_fwd" => [[v] for v in u], "lagrange_multiplier" => zeros(m.num_phase_constraints),
                "static_param" => Float64[])])))
        end
    end
end

@testset "Shared options, callbacks and two linked phases" begin
    p = HDDP(LQR(), load_trjdata_from_toml(joinpath(data, "lqr_traj_iniguess001.toml")))
    @test_throws ArgumentError solve(HDDP(HDDPPhase(p)); tol_optimal = -1.)
    for settings in ((; recursive = (; sigma = 2.), σ = 3.),
                     (; recursive = (; lambda_scale = ones(2)), trust_region = (; scaling_for_λ = 1.)),
                     (; Δ_ini = .1, trust_region = (; Δ_ini = .2)),
                     (; trust_region = (; max_iter = -1)), (; trust_region = (; λ_max = -1.)),
                     (; trust_region = (; κ_easy = 1.)))
        @test_throws ArgumentError solve(p; settings...)
    end
    for storage in (:store, :recompute)
        events = NamedTuple[]
        st, t, z = solve(p; is_silent = true, workspace = HDDPWorkspace(; storage),
            on_iteration = e -> push!(events, e), recursive = (; sigma = 1., scaling = "fixed"),
            trust_region = (; scaling_for_λ = 1., Δ_ini = 1e5))
        @test st == :optimal && z.method == :recursive_hddp
        @test [e.accepted for e in events] == values(t, :update)
        @test [e.cost for e in events] == values(t, :cost)
        @test [e.residual_inf for e in events] == values(t, :phase_constraint)
        @test last(events).iteration == z.policy.iteration && !last(events).accepted
    end
    arcs = [HDDPPhase(zeros(1, 1); w = i == 1 ? Float64[] : [0.], λ = [0.],
        initial = w -> i == 1 ? [0.] : w, dynamics = (x, u, w, k) -> x + u,
        stage_cost = (x, u, w, k) -> u[1]^2,
        equalities = (x, w, xn, wn) -> i == 1 ? x - xn : x .- 1) for i in 1:2]
    st, rows, r = solve(HDDP(arcs))
    @test is_converged(st) && r.method == :recursive_hddp
    @test only(r.phases[2].w) ≈ .5 atol = 1e-9
    @test r.cost ≈ .5 atol = 1e-9
    @test r.residual_inf < 1e-9 && length(r.policy.phases) == 2
    @test isequal(rows, solve(RecursiveHDDP(arcs))[2])
end
end
