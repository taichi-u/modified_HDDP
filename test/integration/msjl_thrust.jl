@testset "太陽中心・2区間ランデブー（4 変数） / MSJL restart and physical thrust" begin
    H = HybridDifferentialDynamicProgramming
    root = joinpath(@__DIR__, "../..", "data", "msjl")
    cfg, ini, sup = [joinpath(root,name) for name in
        ("config-native001.toml","iniguess001.toml","hddp-native001.toml")]
    form = "magnitude_relaxed_direction"
    c = load_msjl_case(cfg,ini,sup)
    p = c.problem
    @test size(p.u_all_guess) == (4,2)
    @test p.model.params.dm_eps == 0.
    @test p.model.params.control_formulation == form
    @test p.u_all_guess ≈ throttle_controls([.1 .2; -.03 .04; .01 -.02],.5)
    @test load_msjl_case(cfg,ini,joinpath(root,"hddp001.toml")).problem.nᵤ == 4
    @test load_msjl_case(joinpath(root,"config001.toml"),ini,sup).problem.nᵤ == 4
    @testset "1時間の惰行での質量変化 / Smoothed Cartesian vs zero throttle" begin
        for (configuration,settings,native) in
                ((cfg,sup,true),(joinpath(root,"config001.toml"),joinpath(root,"hddp001.toml"),false))
            given = load_msjl_case(configuration,ini,settings)
            given.problem.u_all_guess .= 0.
            st0,t0,z0 = solve(given.problem;is_silent=true,max_minor_iter=0)
            h = thrust_history(given.problem.model,z0)
            expected = native ? 0.0 : sqrt(1e-7)*100*3600/(9.81*2000)
            @test all(iszero,h.components_N)
            @test sum(h.mass_used_kg) ≈ expected atol=1e-11
            @test sum(h.predicted_mass_used_kg) ≈ expected atol=1e-12
            @test all(iszero,h.mass_used_kg) == native
            d = H.msjl_diagnostics(given,st0,t0,z0)["diagnostics"]
            @test d["coast_mass_loss_kg"] ≈ expected atol=1e-11
            @test d["step_method"] == "none"
        end
    end
    st,t,z = solve(p;c.options...)
    @test is_converged(st)
    @test z.policy.method == :hddp && z.policy.coordinates == :native
    @test !haskey(t, :stationarity_gap)
    @test last(t, :curvature)[2] > 0
    @test !isdefined(H, :solve_throttle) && !isdefined(H, :MultiPhaseProblem)
    @test !isdefined(H, :solve_projected) && !isdefined(H, :solve_shooting)
    @test !isdefined(H, :project_terminal)
    previous = load_msjl_case(cfg, ini, joinpath(root, "..", "..", "comparison", "hddp-native001.toml"))
    @test_throws ArgumentError solve(previous.problem; previous.options...)
    @test !any(m -> m.module === Comparison, methods(solve))
    for method in (:projected, "projected", :sqp, "sqp")
        @test_throws ArgumentError solve(p; throttle_step = method)
        @test_throws ArgumentError solve(p; method)
    end
    @test_throws ArgumentError solve(p; recursive = (; unsupported = true))
    plain, tr, cold = solve(p; is_silent = true, tol_feasible = 1e-12)
    @test is_converged(plain) && cold.policy.method == :hddp
    @test cold.u_all == z.u_all && cold.λ == z.λ
    @test sum(values(tr, :update)) == length(tr[:state_step]) > 0
    @test last(t,:phase_constraint)[2] < c.options.tol_feasible
    @test last(t,:stationarity)[2] < 1e-10
    @test z.x_all[7,end]*1000 ≈ 999.997219335 atol=1e-7
    @test maximum(norm,eachcol(cartesian_thrust(p.model,z.u_all))) <= p.model.params.max_thrust
    @test H.controls_feasible(p.model,z.u_all,1e-13)
    @test count(values(t,:update)) > 0
    mktempdir() do dir
        files = save_msjl_result(c,st,t,z,joinpath(dir,"new"))
        raw = only(TOML.parsefile(files.guess)["phase"])
        @test raw["native_control_fwd"] == vec(z.u_all)
        @test raw["control_formulation"] == form
        @test raw["effective_dm_eps"] == 0.
        @test raw["massflow_model"] == "native"
        @test raw["control_fwd"] ≈ vec(permutedims(100 .* cartesian_thrust(p.model,z.u_all)))
        out = TOML.parsefile(files.supplement)
        d = out["diagnostics"]
        @test d["step_method"] == d["policy_method"] == "hddp"
        @test d["recursion"] == "part1"
        saved = load_policy_from_toml(joinpath(dirname(files.guess), d["policy_file"]))
        @test saved.α_all == z.policy.α_all
        @test saved.β_all == z.policy.β_all
        @test saved.γ_all == z.policy.γ_all
        @test saved.Δλ == z.policy.Δλ
        @test d["hddp_dm_eps"] == 0.
        @test d["hddp_control_formulation"] == form
        @test d["residual_inf_scaled"] == last(t,:phase_constraint)[2]
        @test d["last_stationarity"] == last(t,:stationarity)[2]
        @test abs(d["mass_balance_error_kg"]) < 1e-10
        @test d["coast_mass_loss_kg"] == 0.
        @test d["relaxation_gap_kg"] < 1e-12
        @test d["max_thrust_N"] ≈ maximum(out["thrust"]["magnitude_N"])
        @test out["thrust"]["elapsed_s"] == [0.,1800.,3600.]
        @test hcat(out["thrust"]["components_N"]...) ≈ 100 .* cartesian_thrust(p.model,z.u_all)
        rows = readlines(joinpath(dir,"new","thrust.csv"))
        @test length(rows) == 3
        for i in 1:2
            numbers = parse.(Float64,split(rows[i+1],','))
            @test numbers[1:2] == out["thrust"]["elapsed_s"][i:i+1]
            @test numbers[3:5] == out["thrust"]["components_N"][i]
            @test norm(numbers[3:5]) ≈ numbers[6]
            @test numbers[8] ≈ numbers[9] atol=1e-12
        end
        again = load_msjl_case(cfg,files.guess,files.supplement)
        @test again.problem.u_all_guess == z.u_all
        @test again.problem.λ == z.λ
        st2,t2,z2 = solve(again.problem;again.options...)
        @test is_converged(st2)
        @test z2.x_all ≈ z.x_all atol=1e-10
        @test !any(values(t2,:update))
        corrupt = deepcopy(z)
        corrupt.u_all[1,1] = -.1
        @test_throws ArgumentError save_msjl_result(c,st,t,corrupt,joinpath(dir,"bad"))
        @test !isdir(joinpath(dir,"bad"))

        # A native phase uses a common formulation tag for both arcs.
        b = deepcopy(c.guess)
        phase = only(b["phase"])
        phase["tau_back"] = [0.,1.]
        phase["tof_back"] = -600.
        phase["control_back"] = [0.,.2,0.]
        path = joinpath(dir,"native.toml")
        writecase() = open(io -> TOML.print(io,b),path,"w")
        writecase()
        v = load_msjl_case(cfg,path,sup)
        saved = H.msjl_updated_guess(v,z)["phase"][1]
        @test saved["control_back"] == phase["control_back"]
        @test saved["native_control_back"] == [.4,0.,1.,0.]
        phase["control_formulation"] = form
        phase["physical_control_layout"] = "column_major"
        phase["native_control_fwd"] = [0.,.1,-.3,.5, .5,0.,.5,0.]
        phase["control_fwd"] = [0.,0.,0., 0.,.125,0.]
        phase["native_control_back"] = [.8,0.,.5,0.]
        writecase()
        slack = load_msjl_case(cfg,path,sup)
        st0,t0,z0 = solve(slack.problem;is_silent=true,max_minor_iter=0)
        @test z0.x_all[7,2] == z0.x_all[7,1]
        @test z0.u_all == reshape(phase["native_control_fwd"],4,2)
        f = save_msjl_result(slack,st0,t0,z0,joinpath(dir,"slack"))
        d = TOML.parsefile(f.supplement)["diagnostics"]
        @test d["max_thrust_N"] == .125
        @test d["coast_mass_loss_kg"] == 0.
        @test d["relaxation_gap_kg"] ≈ 1800*.125/(9.81*2000)
        @test d["mass_used_kg"] ≈ 2*d["relaxation_gap_kg"] atol=1e-11
        @test only(TOML.parsefile(f.guess)["phase"])["native_control_back"] == phase["native_control_back"]
        @test load_msjl_case(cfg,f.guess,f.supplement).problem.u_all_guess == z0.u_all
        phase["native_control_fwd"][7] = .4
        writecase()
        @test_throws ArgumentError load_msjl_case(cfg,path,sup)
        phase["native_control_fwd"][7] = .5
        delete!(phase,"native_control_back")
        writecase()
        @test_throws ArgumentError load_msjl_case(cfg,path,sup)
        write(path,replace(read(cfg,String),"\"native\""=>"\"physical_norm\""))
        @test_throws ArgumentError load_msjl_case(path,ini,sup)
        write(path,replace(read(sup,String),form=>"bad"))
        @test_throws ArgumentError load_msjl_case(cfg,ini,path)

        @testset "Flat MSJL output for nested controls and integer grids" begin
            for (k,layout) in enumerate(("component_major", "column_major"))
                nested = deepcopy(c.guess)
                phase = only(nested["phase"])
                phase["physical_control_layout"] = layout
                phase["tau_fwd"] = [0,1]
                phase["control_fwd"] = [[.1],[-.03],[.01]]
                phase["tau_back"] = [0.,.25,1.]
                phase["tof_back"] = -600.
                phase["control_back"] = [[.1,0.],[0.,.2],[.05,0.]]
                open(io -> TOML.print(io,nested),path,"w")
                input = load_msjl_case(cfg,path,sup)
                st0,t0,z0 = solve(input.problem;max_minor_iter=0,is_silent=true)
                f = save_msjl_result(input,st0,t0,z0,joinpath(dir,"flat$k"))
                out = only(TOML.parsefile(f.guess)["phase"])
                @test out["tau_fwd"] isa Vector{Float64}
                @test out["tau_fwd"] == [0.,1.]
                @test out["tau_back"] == phase["tau_back"]
                @test out["control_fwd"] ≈ [.1,-.03,.01]
                @test out["control_back"] isa Vector{Float64}
                @test out["control_back"] == (k == 1 ? [.1,0.,0.,.2,.05,0.] : [.1,0.,.05,0.,.2,0.])
                @test out["physical_control_layout"] == layout
                reopened = load_msjl_case(cfg,f.guess,f.supplement)
                @test reopened.problem.u_all_guess == input.problem.u_all_guess
                @test reopened.native_back == input.native_back
                @test phase["control_back"] == only(input.guess["phase"])["control_back"]
                for grid in ([0.,.25,.25], [0.,1.,1.], [0.,1.25,1.], [0.,NaN,1.], [0.,1.])
                    phase["tau_back"] = grid
                    open(io -> TOML.print(io,nested),path,"w")
                    @test_throws ArgumentError load_msjl_case(cfg,path,sup)
                end
            end
        end

        @testset "Preserved backward arc with either forward formulation" begin
            # The native fields describe both arcs even with a Cartesian
            # forward solver. Slack on the backward arc must be preserved.
            valid = deepcopy(c.guess)
            leg = only(valid["phase"])
            leg["control_formulation"] = form
            leg["control_fwd"] = [.25,0.,0.,0.,0.,.25]
            leg["native_control_fwd"] = [.5,1.,0.,0., .5,0.,0.,1.]
            leg["tau_back"] = [0,1]
            leg["tof_back"] = -900.
            leg["control_back"] = [.1,0.,0.]
            leg["native_control_back"] = [.4,.5,0.,0.]
            write_leg(d) = open(io -> TOML.print(io,d),path,"w")
            for (tag,config,settings) in (("three",joinpath(root,"config001.toml"),
                                             joinpath(root,"hddp001.toml")), ("four",cfg,sup))
                write_leg(valid)
                c0 = load_msjl_case(config,path,settings)
                @test c0.native_back == leg["native_control_back"]
                st0,t0,z0 = solve(c0.problem;max_minor_iter=0,is_silent=true)
                files0 = save_msjl_result(c0,st0,t0,z0,joinpath(dir,tag))
                leg0 = only(TOML.parsefile(files0.guess)["phase"])
                @test leg0["tau_back"] isa Vector{Float64}
                @test leg0["control_back"] == leg["control_back"]
                @test leg0["native_control_back"] == leg["native_control_back"]
                @test leg0["tof_back"] == leg["tof_back"]
                @test load_msjl_case(config,files0.guess,files0.supplement).native_back == c0.native_back
                for (key,value) in (("native_control_back",[.4,0.,.5,0.]),
                                    ("native_control_back",[1.2,1/6,0.,0.]),
                                    ("native_control_back",nothing),
                                    ("native_control_back",.2),
                                    ("tau_fwd",.2), ("tau_back",.2),
                                    ("control_fwd",nothing), ("control_fwd",.2),
                                    ("control_back",.2), ("tof_back",NaN), ("tof_back",Inf))
                    bad = deepcopy(valid)
                    arc = only(bad["phase"])
                    isnothing(value) ? delete!(arc,key) : (arc[key] = value)
                    write_leg(bad)
                    @test_throws ArgumentError load_msjl_case(config,path,settings)
                end
                for key in ("control_back","native_control_back")
                    bad = deepcopy(valid)
                    arc = only(bad["phase"])
                    delete!(arc,"control_formulation")
                    delete!(arc,"native_control_fwd")
                    if key == "control_back"
                        delete!(arc,"native_control_back")
                        arc[key] = [.51,0.,0.]
                    end
                    write_leg(bad)
                    @test_throws ArgumentError load_msjl_case(config,path,settings)
                end
            end
        end

        # A native coast with no useful direction must still be able to turn on.
        b = deepcopy(c.guess)
        q = only(b["phase"])
        q["control_formulation"] = form
        q["control_fwd"] = zeros(6)
        q["native_control_fwd"] = zeros(8)
        writecase()
        coast = load_msjl_case(cfg,path,sup)
        stc,tc,zc = solve_projected(coast.problem; is_silent = true, tol_feasible = 1e-12)
        @test stc == :solved
        @test all(>(0),zc.u_all[1,:])
        @test last(tc,:phase_constraint)[2] < coast.options.tol_feasible
        @test zc.x_all ≈ z.x_all atol=1e-10
        # With no initial steering authority, the quadratic pass must not
        # report the infeasible coast as solved.
        stq,tq,zq = solve(coast.problem;throttle_step="hddp",max_minor_iter=3,
                          forward=(is_saturated=false,), is_silent=true)
        @test !is_converged(stq)
        @test all(diff(zq.x_all[7,:]) .<= 0)
        # A positive throttle seed restores ∂F/∂d, even with d = 0.
        # ゼロ方向でも τ > 0 を初期値に与えれば方向感度が戻る。
        coast.problem.u_all_guess[1, :] .= .1
        # With τ = 0.1 the residual alone can pass while stationarity fails.
        # 機種による丸めの差があっても、停留性と曲率を満たす場合だけ収束とする。
        status, rows, candidate = solve(coast.problem; coast.options...)
        r = phase_constraint_func(p.model, candidate.x_all[:, end], candidate.p)
        certified = norm(r) < coast.options.tol_feasible && last(rows, :stationarity)[2] < 1e-10 &&
            last(rows, :curvature)[2] > 1e-13 && abs(last(rows, :dj_exp)[2]) < 1e-10
        @test !is_converged(status) || certified
        @test candidate.policy.method == :hddp
        coast.problem.u_all_guess[1, :] .= .005
        seeded, _, arc = solve(coast.problem; coast.options...)
        @test is_converged(seeded) && arc.policy.method == :hddp
        @test arc.x_all ≈ z.x_all atol = 1e-10
    end
end
