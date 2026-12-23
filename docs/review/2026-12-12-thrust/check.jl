# From the repository root, supply a NEW output directory.
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const H = HybridDifferentialDynamicProgramming
const data = normpath(joinpath(@__DIR__, "..", "..", "..", "data"))
const native = "magnitude_relaxed_direction"

# An independent audit in physical units, with classical fixed-step RK4.
# Use mass flow from the original controls, not the stored mass or CSV.
function physical_rhs(x, F, h, gm, exhaust)
    r, v = x[1:3], x[4:6]
    return [v; -gm*r/norm(r)^3 + F/(1000*x[7]); -h/exhaust]
end

function integrate(m, z, subdivisions)
    p = m.params
    scale = [fill(p.lsf,3); fill(p.lsf/p.tsf,3); p.msf]
    gm = p.μ * p.lsf^3 / p.tsf^2
    fs = 1000 * p.lsf * p.msf / p.tsf^2
    exhaust = 1000 * p.g0 * p.isp * p.tsf
    step = p.Δt * p.tsf / subdivisions
    X = zeros(size(z.x_all))
    x = X[:,1] = z.x_all[:,1] .* scale
    for (j,q) in enumerate(eachcol(z.u_all))
        if length(q) == 4
            h = fs * p.max_thrust * q[1]
            F = h * q[2:4]
        else
            F = fs * q
            h = sqrt(dot(F,F) + p.dm_eps * fs^2)
        end
        rhs(y) = physical_rhs(y, F, h, gm, exhaust)
        for _ in 1:subdivisions
            a = rhs(x)
            b = rhs(x + step/2*a)
            c = rhs(x + step/2*b)
            d = rhs(x + step*c)
            x += step/6 * (a + 2b + 2c + d)
        end
        X[:,j+1] = x
    end
    return X, scale
end

function audit(prob, st, t, z; tol)
    m, p = prob.model, prob.model.params
    u = z.u_all
    hist = thrust_history(m,z)
    coarse, scale = integrate(m,z,128)
    fine, _ = integrate(m,z,256)
    err = fine - scale .* z.x_all
    r = phase_constraint_func(m,z.x_all[:,end],z.p)
    gap = max.(0, hist.flow_equivalent_N - hist.magnitude_N)
    mass = p.msf*(z.x_all[7,1]-z.x_all[7,end])
    mass_err = mass - sum(hist.predicted_mass_used_kg)
    off = iszero.(hist.flow_equivalent_N)
    @test st == :solved
    @test isfinite(last(t,:cost)[2])
    @test last(t,:cost)[2] ≈ -p.cmf*z.x_all[7,end]+dot(p.cxf,r.^2) atol=1e-13
    @test last(t,:phase_constraint)[2] == norm(r,Inf) < tol
    @test maximum(stage_constraint_func(m, z.x_all,u,NaN,z.p)) < 1e-12
    @test maximum(hist.magnitude_N) <= 1000*p.lsf*p.msf/p.tsf^2*p.max_thrust + 1e-14
    @test all(>=(0),hist.mass_used_kg)
    @test all(iszero,hist.mass_used_kg[off])
    @test abs(mass_err)<1e-9
    @test maximum(abs,err[1:3,:]) < 1e-3 # km
    @test maximum(abs,err[4:6,:]) < 1e-9 # km/s
    @test maximum(abs,err[7,:]) < 1e-8
    @test maximum(abs,coarse[1:3,:]-fine[1:3,:]) < 1e-3
    summary = Dict{String,Any}(
        "status"=>string(st), "iterations"=>length(t[:update]),
        "accepted"=>count(values(t,:update)), "cost"=>last(t,:cost)[2],
        "intervals"=>prob.n_stage, "days"=>hist.elapsed_s[end]/86400,
        "max_thrust_N"=>maximum(hist.magnitude_N),
        "mass_used_kg"=>mass, "final_mass_kg"=>p.msf*z.x_all[7,end],
        "mass_balance_error_kg"=>mass_err, "maximum_mass_error_per_interval_kg"=>
        maximum(abs,hist.mass_used_kg-hist.predicted_mass_used_kg),
        "zero_thrust_intervals"=>count(iszero,hist.magnitude_N),
        "residual_inf_scaled"=>norm(r,Inf), "residual_rv"=>r .* scale[1:6],
        "independent_max_position_error_km"=>maximum(abs,err[1:3,:]),
        "independent_max_velocity_error_km_s"=>maximum(abs,err[4:6,:]),
        "independent_max_mass_error_kg"=>maximum(abs,err[7,:]),
        "rk4_max_position_change_km"=>maximum(abs,coarse[1:3,:]-fine[1:3,:]))
    if size(u,1) == 4
        @test maximum(gap) < 1e-10
        @test last(t,:stationarity_gap)[2] < 1e-10
        summary["max_relaxation_gap_N"] = maximum(gap)
        summary["stationarity_gap"] = last(t,:stationarity_gap)[2]
        summary["coast_loss_kg"] = sum(hist.mass_used_kg[off])
    end
    return summary
end

function save_run(dir, prob, st, t, z)
    mkdir(dir)
    save_trjdata_to_toml(z,joinpath(dir,"restart.toml");
        title="Two-body low-thrust solution",comment=prob.model.params.control_formulation)
    save_thrust_history(prob.model,z,joinpath(dir,"thrust.csv"))
    scale = prob.model.params
    state_scale = [fill(scale.lsf,3); fill(scale.lsf/scale.tsf,3); scale.msf]
    open(joinpath(dir,"states.csv"),"w") do io
        println(io,"time_s,x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s,mass_kg")
        for (j,x) in enumerate(eachcol(z.x_all))
            println(io,join(((j-1)*scale.tsf*scale.Δt, (state_scale .* x)...),','))
        end
    end
    open(joinpath(dir,"iterations.csv"),"w") do io
        println(io,"iteration,updated,cost,residual_inf_scaled,stationarity_gap_before_step")
        for j in eachindex(values(t,:cost))
            gap = haskey(t,:stationarity_gap) ? values(t,:stationarity_gap)[j] : ""
            println(io,join((j,values(t,:update)[j],values(t,:cost)[j],
                             values(t,:phase_constraint)[j],gap),','))
        end
    end
    saved = HDDP(prob.model,load_trjdata_from_toml(joinpath(dir,"restart.toml")))
    @test saved.u_all_guess == z.u_all
    @test saved.λ == z.λ
    @test saved.p == z.p
    _,_,replay = solve_reference(saved;is_silent=true,max_minor_iter=0)
    @test replay.x_all ≈ z.x_all atol=1e-9
end

function check_msjl(directory, result)
    for (suffix, tag) in (("", "msjl-cartesian"), ("-native", "msjl-native"))
        cfg = joinpath(@__DIR__, "../../../examples/missions/two_arc_rendezvous","config"*suffix*"001.toml")
        ini = joinpath(@__DIR__, "../../../examples/missions/two_arc_rendezvous","iniguess001.toml")
        sup = isempty(suffix) ? joinpath(@__DIR__, "../../../examples/missions/two_arc_rendezvous","hddp001.toml") :
            joinpath(data, "..", "comparison", "hddp-native001.toml")
        c = load_msjl_case(cfg,ini,sup)
        st,t,z = solve_reference(c.problem;c.options...)
        result[tag] = audit(c.problem,st,t,z;tol=c.options.tol_feasible)
        files = save_reference(c,st,t,z,joinpath(directory,tag))
        saved = load_msjl_case(cfg,files.guess,files.supplement)
        @test saved.problem.u_all_guess ≈ z.u_all
        @test saved.problem.λ == z.λ
        @test abs(TOML.parsefile(files.supplement)["diagnostics"]["mass_balance_error_kg"]) < 1e-10
    end
end

function check_transfer(directory, result)
    reference = nothing
    for (form, source, tag) in ((native,"iniguess","transfer-native"),
            (native,"optimal","transfer-restart"), ("cartesian","iniguess","transfer-cartesian"))
        ini = load_trjdata_from_toml(joinpath(data,"twobody_traj_"*source*"001.toml"))
        prob = HDDP(TwoBodyProblem(control_formulation=form),ini)
        opts = load_config_from_toml(joinpath(data,"twobody_config001.toml"))
        st,t,z = solve_reference(prob;opts...,is_silent=true)
        report = audit(prob,st,t,z;tol=opts.tol_feasible)
        if form == native && reference !== nothing
            a = cartesian_thrust(prob.model,reference.u_all)
            b = cartesian_thrust(prob.model,z.u_all)
            @test maximum(abs,a-b) < 1e-5
            @test maximum(abs,reference.x_all-z.x_all) < 1e-4
            @test abs(z.x_all[7,end]-reference.x_all[7,end]) < 1e-7
            report["max_physical_thrust_difference_N"] = .1*maximum(abs,a-b)
        else
            save_run(joinpath(directory,tag),prob,st,t,z)
        end
        reference = z
        result[tag] = report
        println(tag,"  ",st,"   residual=",report["residual_inf_scaled"],
                "   mass used [kg]=",report["mass_used_kg"])
        flush(stdout)
    end
end

function main(directory)
    mkdir(directory)
    result = Dict{String,Any}()
    @testset "Physical units, independent RK4 and restarts" begin
        check_msjl(directory,result)
        check_transfer(directory,result)
        @test isempty(Test.detect_ambiguities(H;recursive=true))
    end
    open(io -> TOML.print(io,result;sorted=true), joinpath(directory,"checks.toml"),"w")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || throw(ArgumentError("specify a new output directory"))
    main(only(ARGS))
end
