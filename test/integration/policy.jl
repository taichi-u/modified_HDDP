@testset "Recoverable policy snapshots" begin
    lqr = load_analytical_case("lqr")
    cfg, p = lqr.options, lqr.problem
    mktempdir() do dir
        f = joinpath(dir,"policy.toml")
        st,t,z = solve(p;cfg..., is_silent=true, max_minor_iter=1, policy_file=f)
        @test st == :max_iterations && last(t,:update)[2]
        @test z.status == st && z.optimality.equality_feasibility == last(t, :phase_constraint)[2]
        @test z.optimality.equality_feasibility < last(t, :equality_feasibility)[2]
        s = load_policy_from_toml(f)
        @test s.method == :hddp && s.outcome == :accepted && s.iteration == 1
        @test size(s.α_all) == (1,39)
        @test size(s.β_all) == (1,2,39)
        @test size(s.γ_all) == (1,2,39)
        for key in fieldnames(PolicySnapshot)
            @test getfield(s,key) == getfield(z.policy,key)
        end
        @test norm(s.α_all)>0 && norm(s.β_all)>0 && norm(s.γ_all)>0
        @test s.λ_ref+s.Δλ == z.λ
        @test s.u_ref ≈ p.u_all_guess
        @test s.x_ref != z.x_all && s.p == z.p
        # Replay the *entire* accepted closed loop, using no returned nodes.
        X = zeros(size(z.x_all))
        U = zeros(size(z.u_all))
        X[:,1] .= p.x0
        for k in axes(U,2)
            U[:,k] = policy_control(p.model,s,k,X[:,k])
            X[:,k+1] = dynamics_func(p.model,X[:,k],U[:,k],NaN,s.p)
        end
        @test X ≈ z.x_all atol=1e-12 rtol=1e-12
        @test U ≈ z.u_all atol=1e-12 rtol=1e-12
        dx,dl = [.1,-.2], [.4,.6]
        @test policy_delta(s,3,s.x_ref[:,3]+dx;Δλ=dl) ≈
            s.α_all[:,3]+s.β_all[:,:,3]*dx+s.γ_all[:,:,3]*dl
        @test_throws ArgumentError save_policy_to_toml(z,f)
        @test_throws ArgumentError solve(p; record_policy=false, policy_file=f)
        @test_throws ArgumentError solve(p; policy_file=f)
        st2,t2,z2 = solve(p;cfg...,is_silent=true)
        @test st2 == :optimal && z2.policy.outcome == :converged
        @test z2.policy.x_ref == z2.x_all
        @test z2.policy.iteration == length(t2[:update]) && z2.policy.λ_ref == z2.λ
        plain = last(solve(p;cfg...,is_silent=true,record_policy=false))
        @test isnothing(plain.policy)
        @test plain.u_all == z2.u_all && plain.x_all == z2.x_all && plain.λ == z2.λ
        none = joinpath(dir,"none.toml")
        r = last(solve(p;max_minor_iter=0,is_silent=true,policy_file=none))
        @test isnothing(r.policy) && !ispath(none)
        @test_throws ArgumentError save_policy_to_toml(r,none)
        r = last(solve(p;max_minor_iter=1,is_silent=true,forward=(; safe_guard_param = .01)))
        @test isnothing(r.policy)
        path = joinpath(dir,"traj.toml")
        save_trjdata_to_toml(z2,path)
        @test load_policy_from_toml(path).β_all == z2.policy.β_all
        @test HDDP(p.model,load_trjdata_from_toml(path)).u_all_guess == z2.u_all
        @test !haskey(save_trjdata_to_toml(z2,path;include_policy=false),"policy")
        for (key,value,error) in (("format","bogus",ArgumentError),("gamma",Float64[],DimensionMismatch),
                ("alpha",[Inf],ArgumentError),("nx",true,ArgumentError),("order","row-major",ArgumentError),
                ("method","projected",ArgumentError),("saturated",1,ArgumentError))
            d = TOML.parsefile(f)
            if key in ("gamma", "alpha")
                d["dynamic"][key == "alpha" ? "A" : "D"] = value
            else
                d[key] = value
            end
            open(io->TOML.print(io,d),path,"w")
            @test_throws error load_policy_from_toml(path)
        end
        z.x_all[1,1]=0.0
        z.p[1]+=1.
        @test z.policy.x_ref == s.x_ref && z.policy.p == s.p
    end
end
