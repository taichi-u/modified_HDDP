@testset "Projected policy and MSJL coast / Comparison only" begin
    H = HybridDifferentialDynamicProgramming
    root = joinpath(@__DIR__, "../../examples/missions/two_arc_rendezvous")
    @testset "Projected controls have a separate regularized local policy" begin
        c = load_msjl_case(joinpath(root, "config-native001.toml"),
                           joinpath(root, "iniguess001.toml"),
                           joinpath(@__DIR__, "../../comparison/hddp-native001.toml"))
        st,t,z = solve_projected(c.problem;is_silent=true,tol_feasible=1e-12)
        s = z.policy
        @test st == :solved && s.method == :linearized && s.outcome == :postsolve
        @test s.x_ref == z.x_all && s.u_ref == z.u_all
        @test s.coordinates == :cone && s.regularization == 1.0
        @test size(s.β_all) == (4,7,2) && size(s.γ_all) == (4,6,2)
        @test norm(s.γ_all) > 0 && norm(s.β_all) > 0
        m = c.problem.model
        J = Comparison.thrust_jacobian(m,s.x_ref[:,2],s.u_ref[:,2])
        A,B = J[:,1:7],J[:,8:11]
        E = Matrix{Float64}(I,6,7)
        Q = 2E' * Diagonal(m.params.cxf) * E
        R = I+B'*Q*B
        @test R*s.β_all[:,:,2] ≈ -B'*Q*A atol=1e-12
        @test R*s.γ_all[:,:,2] ≈ -B'*E' atol=1e-12
        @test H.throttle_feasible(reference_control(m,s,2,fill(1e6,7)),1e-13)
        @test_throws ArgumentError reference_control(LQR(),s,2,s.x_ref[:,2])
        mktempdir() do dir
            @test_throws ArgumentError save_msjl_result(c,st,t,z,joinpath(dir,"result"))
            f = save_reference(c,st,t,z,joinpath(dir,"result"))
            diag = TOML.parsefile(f.supplement)["diagnostics"]
            @test diag["step_method"] == "projected"
            @test diag["policy_method"] == "linearized"
            saved = load_policy_from_toml(joinpath(dirname(f.guess),diag["policy_file"]))
            @test saved.γ_all == s.γ_all
            @test load_msjl_case(joinpath(root, "config-native001.toml"),f.guess,f.supplement).problem.p == z.p
        end
        st0,t0,z0 = solve_projected(c.problem;is_silent=true,tol_feasible=1e-12,record_policy=false)
        @test st0 == st && z0.x_all == z.x_all && isnothing(z0.policy)
        short = last(solve_projected(c.problem;is_silent=true,tol_feasible=1e-12,max_minor_iter=1))
        @test short.policy.x_ref == short.x_all && short.policy.u_ref == short.u_all
    end

    @testset "Compare the projected coast with HDDP from the supplied guess" begin
        cfg, ini, sup = joinpath.(root, ("config-native001.toml", "iniguess001.toml", "hddp-native001.toml"))
        c = load_msjl_case(cfg, ini, sup)
        previous = load_msjl_case(cfg, ini, joinpath(@__DIR__, "../../comparison/hddp-native001.toml"))
        @test_throws ArgumentError solve(previous.problem; previous.options...)
        @test !any(m -> m.module === Comparison, methods(solve))
        status, _, z = solve(c.problem; c.options...)
        @test is_converged(status)
        mktempdir() do tmp
            path = joinpath(tmp, "coast.toml")
            b = deepcopy(c.guess)
            q = only(b["phase"])
            q["control_formulation"] = "magnitude_relaxed_direction"
            q["control_fwd"] = zeros(6)
            q["native_control_fwd"] = zeros(8)
            open(io -> TOML.print(io, b), path, "w")
            coast = load_msjl_case(cfg,path,sup)
            stc,tc,zc = solve_projected(coast.problem; is_silent = true, tol_feasible = 1e-12)
            @test stc == :solved
            @test all(>(0),zc.u_all[1,:])
            @test last(tc,:phase_constraint)[2] < coast.options.tol_feasible
            @test zc.x_all ≈ z.x_all atol=1e-10
        end
    end
end
