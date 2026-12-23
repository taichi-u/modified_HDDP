@testset "Archived HDDP and model adapter under matched terminal conditions" begin
    root = joinpath(@__DIR__, "..", "..")
    p = load_analytical_case("lqr").problem
    @test Comparison.legacy_violation(LQR(max_thrust = 0.), [1e-6;;], [1e-12;;]) == 1e-6
    old = load_config_from_toml(joinpath(root, "comparison", "legacy_hddp", "lqr_config001.toml"))
    st, trace, z = solve_legacy(p; old..., is_silent = true)
    @test st == :optimal && z.method == :legacy_hddp
    @test count(values(trace, :update)) == 1
    @test last(trace, :cost)[2] ≈ 14.393071762466771 atol = 1e-12
    @test 1e-10 < last(trace, :phase_constraint)[2] <= old.tol_feasible
    common = (; is_silent = true, tol_feasible = 1e-10, trust_region = (; Δ_ini = 1e5,
        Δ_max = 1e6, scaling_for_λ = 1., κ_easy = 1e-10, ϵ_svd = 1e-13))
    st1, t1, old_z = solve_legacy(p; common...)
    st2, t2, new_z = solve(p; common...)
    @test st1 == st2 == :optimal
    @test old_z.x_all ≈ new_z.x_all atol = 1e-10
    @test old_z.u_all ≈ new_z.u_all atol = 1e-10
    @test last(t1, :cost)[2] ≈ last(t2, :cost)[2] atol = 1e-12
    @test max(last(t1, :phase_constraint)[2], last(t2, :phase_constraint)[2]) <= common.tol_feasible
    @test all(m -> m.module !== Comparison, methods(solve))
end

@testset "Bounded LQR / roundoff at the last feasibility correction" begin
    c = load_analytical_case("bounded_lqr")
    trust = (; c.options.trust_region..., Δ_max = 1e6, Δ_min = 1e-12,
             scaling_for_λ = 1., ϵ_svd = 1e-13, κ_easy = 1e-10, max_iter = 150)
    # A few ulps used to change the decision at ER ≈ −5e−14.
    # 初期位置の数ulpの違いで最終補正が棄却されたケースを再検査する。
    for offset in (-6, 0, 3, 5)
        p = deepcopy(c.problem)
        p.x0[1] += offset * eps(abs(p.x0[1]))
        st, t, z = solve_legacy(p; c.options..., trust_region = trust, is_silent = true)
        @test st == :optimal
        @test norm(z.x_all[:, end] - p.model.params.xf_target, Inf) <= c.options.tol_feasible
        @test maximum(abs, z.u_all) <= p.model.params.max_thrust + c.options.tol_feasible
        @test last(t, :cost)[2] ≈ 14.845076855511643 atol = 1e-10
        flags = values(t, :ratio_cancelled)
        @test any(flags) && !first(flags) && !last(flags)
        @test all(values(t, :update)[flags]) && all(==(1.), values(t, :ratio)[flags])
        @test maximum(abs, values(t, :dj_exp)[flags]) < 1e-12
    end
end
