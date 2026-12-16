@testset "太陽中心・2区間ランデブー（3 変数） / MSJL forward arc and HDDP supplement" begin
    H = HybridDifferentialDynamicProgramming
    root = joinpath(@__DIR__, "../..", "examples", "missions", "two_arc_rendezvous")
    cfg, ini, sup = [joinpath(root, name * "001.toml") for name in ("config", "iniguess", "hddp")]
    c = H.load_msjl_case(cfg, ini, sup)
    prob = c.problem
    @test prob.x0 ≈ [1., 0., 0., 0., .3643, 0., 1.]
    @test prob.n_stage == 2
    @test prob.u_all_guess ≈ [.1 .2; -.03 .04; .01 -.02] / 100
    @test prob.model.params.Δt ≈ .0018
    @test prob.model.params.max_thrust ≈ .005
    @test prob.model.params.g0 == .00981
    @test prob.model.params.isp == .002
    @test prob.model.params.dm_eps == 1e-7
    @test c.guess["datetime"] == "2026-12-12T09:00:00+09:00"
    @test c.options.tol_feasible == 1e-7

    @testset "Original two-body propagation and physical mass flow" begin
        m = TwoBodyProblem()
        x = [1., 0., 0., 0., .3, 0., 1000.]
        u = [.02, -.01, .01]
        tb = H.Dynamics.TwoBodyPropagator(vcat(x, u), (0., m.params.Δt), μ=m.params.μ,
            isp=m.params.isp, g0=9.8e-3/(m.params.lsf/m.params.tsf^2), need_stm=false)
        @test dynamics_func(m, x, u, NaN, prob.p) == H.Dynamics.propagate(tb)[2][1:7,end]
        x1 = dynamics_func(prob.model, prob.x0, prob.u_all_guess[:,1], NaN, prob.p)
        dm = 1800 * sqrt(.1^2 + .03^2 + .01^2 + 100^2 * 1e-7) / (2000 * 9.81)
        @test x1[7]*1000 ≈ 1000-dm atol=1e-10
    end

    st, trace, z = solve(prob; c.options...)
    @test is_converged(st)
    @test last(trace, :phase_constraint)[2] < c.options.tol_feasible
    @test last(trace, :phase_constraint)[2] < first(trace, :phase_constraint)[2]
    @test count(values(trace, :update)) > 0
    # The conventional HDDP interface should solve the same scaled problem.
    native = generate_trjdata(Trajectory(repeat(prob.x0, 1, 3), prob.u_all_guess, prob.λ, prob.p))
    st0, trace0, z0 = solve(HDDP(prob.model, native); c.options...)
    @test st == st0
    @test z0.x_all ≈ z.x_all
    @test z0.u_all ≈ z.u_all
    @test last(trace0, :cost) == last(trace, :cost)

    mktempdir() do dir
        original = read(ini)
        out = joinpath(dir, "solution")
        initial_inputs = deepcopy((c.guess,c.extra))
        files = H.save_msjl_result(c, st, trace, z, out)
        @test isequal(initial_inputs,(c.guess,c.extra))
        @test_throws Base.IOError H.save_msjl_result(c, st, trace, z, out)
        @test read(ini) == original
        shared = TOML.parsefile(files.guess)
        @test basename(files.guess) == basename(ini)
        @test length(readlines(joinpath(out, "states.csv"))) == size(z.x_all, 2) + 1
        @test length(readlines(joinpath(out, "convergence.csv"))) == length(values(trace, :update)) + 1
        @test shared["title"] == c.guess["title"]
        @test !haskey(shared["phase"][1], "lagrange_multiplier")
        @test !haskey(shared, "diagnostics")
        @test shared["phase"][1]["control_fwd"] ≈ vec(permutedims(z.u_all .* 100))
        result = TOML.parsefile(files.supplement)
        d = result["diagnostics"]
        @test d["status"] == string(st) && d["quality"] == string(z.quality)
        @test d["residual_inf_scaled"] == last(trace, :phase_constraint)[2]
        @test d["cost"] == last(trace, :cost)[2]
        @test d["accepted_updates"] == count(values(trace, :update))
        @test d["max_thrust_N"] ≈ 100 * maximum(norm, eachcol(z.u_all))
        @test result["trajectory"]["et_s"] == [8e8, 8e8+1800, 8e8+3600]
        @test hcat(result["trajectory"]["state_by_node"]...) ≈ z.x_all .* c.scale
        @test result["history"]["state_step"]["iteration"] == get(trace, :state_step)[1]
        again = H.load_msjl_case(cfg, files.guess, files.supplement)
        @test again.problem.x0 == z.x_all[:,1]
        @test again.problem.u_all_guess ≈ z.u_all
        @test again.problem.λ == z.λ
        @test again.problem.p == z.p
        @test again.options == c.options
        @test again.problem.model.params == prob.model.params

        @testset "Nested and column-major controls, phase overrides, other arcs" begin
            a = TOML.parsefile(cfg)
            b = deepcopy(c.guess)
            s = TOML.parsefile(sup)
            for dct in (a, b)
                push!(dct["phase"], deepcopy(dct["phase"][1]))
            end
            a["phase"][2]["auxdata"] = Dict("engine" => Dict("Isp" => 2700.))
            s["phase_index"] = 2
            delete!(s, "static_param")
            delete!(s, "lagrange_multiplier")
            p = b["phase"][2]
            p["control_back"] = [.1, 0., 0.]
            p["tau_back"] = [0., 1.]
            p["tof_back"] = -100.
            for (idx, ctrl) in enumerate(([[.1,.2],[-.03,.04],[.01,-.02]], [.1,-.03,.01,.2,.04,-.02]))
                p["control_fwd"] = ctrl
                idx == 2 && (p["physical_control_layout"] = "column_major")
                paths = [joinpath(dir, string(j)*".toml") for j in 1:3]
                for (path, data) in zip(paths,(a,b,s))
                    open(io -> TOML.print(io, data), path, "w")
                end
                v = H.load_msjl_case(paths...)
                @test v.problem.u_all_guess ≈ prob.u_all_guess
                @test v.problem.model.params.isp == .0027
                @test v.problem.model.params.max_thrust == .005
                @test v.problem.λ == zeros(6)
                @test isempty(v.problem.p)
                status, t, tr = solve(v.problem; max_minor_iter=0, is_silent=true)
                f = H.save_msjl_result(v, status, t, tr, joinpath(dir, "case$idx"))
                copydata = TOML.parsefile(f.guess)
                @test copydata["phase"][1] == b["phase"][1]
                @test copydata["phase"][2]["control_back"] == p["control_back"]
                expected = idx == 2 ? ctrl : [.1,.2,-.03,.04,.01,-.02]
                @test copydata["phase"][2]["control_fwd"] == expected
                @test copydata["phase"][2]["control_fwd"] isa Vector{Float64}
                @test load_msjl_case(paths[1], f.guess, f.supplement).problem.u_all_guess ≈ v.problem.u_all_guess
                @test isempty(TOML.parsefile(f.supplement)["history"])
                @test TOML.parsefile(f.supplement)["diagnostics"]["status"] == "max_iterations"
            end
        end

        @testset "Native throttle, direction and unsupported cases" begin
            b = deepcopy(c.guess)
            p = b["phase"][1]
            p["control_formulation"] = "magnitude_relaxed_direction"
            p["physical_control_layout"] = "column_major"
            p["native_control_fwd"] = [.5,1.,0.,0., 0.,0.,1.,0.]
            p["control_fwd"] = [.25,0.,0., 0.,0.,0.]
            path = joinpath(dir, "native.toml")
            open(io -> TOML.print(io,b), path, "w")
            v = H.load_msjl_case(cfg, path, sup)
            @test v.problem.u_all_guess == [.0025 0.; 0. 0.; 0. 0.]
            # Exercise stale native fields after changing the physical controls.
            f = H.save_msjl_result(v, st, trace, z, joinpath(dir, "changed"))
            @test H.load_msjl_case(cfg, f.guess, f.supplement).problem.u_all_guess ≈ z.u_all
            q = reshape(TOML.parsefile(f.guess)["phase"][1]["native_control_fwd"], 4, :)
            @test .5 .* q[1:1,:] .* q[2:4,:] ≈ 100 .* z.u_all
            p["native_control_fwd"][2] = .4
            @test_throws ArgumentError H.msjl_thrust(p, 2, .5)
            p["native_control_fwd"][2] = -1.
            @test_throws ArgumentError H.msjl_thrust(p, 2, .5)
            for (file, key, val) in ((ini, "0.5, 1.0", "0.3, 1.0"), (ini, "0.1, 0.2", "1.0, 0.2"),
                    (ini, "0.1, 0.2", "nan, 0.2"), (cfg, "[10]", "[10, 399]"),
                    (cfg, "model = \"nbp\"", "model = \"nbp\"\nflyby = { state = \"vinf_rsw\" }"),
                    (sup, "phase_index = 1", "phase_index = 2"), (sup, "ECLIPJ2000", "J2000"),
                    (sup, "tol_feasible", "tol_feasble"))
                write(path, replace(read(file, String), key=>val))
                @test_throws ArgumentError H.load_msjl_case((x == file ? path : x for x in (cfg,ini,sup))...)
            end
        end
    end
end
