# Verify a saved set of results without repeating optimization. Execute from
# the package root, optionally passing a directory produced by check-phases.jl.
module RestartAudit
using HybridDifferentialDynamicProgramming, Test, LinearAlgebra, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison
const H=HybridDifferentialDynamicProgramming
const data=normpath(joinpath(@__DIR__,"..","..","..","examples", "missions", "two_arc_rendezvous"))

function read_csv(path)
    lines=readlines(path)
    @test first(lines)=="start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,flow_equivalent_N,mass_used_kg,predicted_mass_used_kg"
    hcat([parse.(Float64,split(l,',')) for l in lines[2:end]]...)
end

function check_history(dir, h, z, scales)
    csv=read_csv(joinpath(dir,"thrust.csv"))
    t=h.elapsed_s
    @test size(csv)==(9,length(t)-1)
    @test all(isfinite,csv) && all(>(0),diff(t)) && iszero(first(t))
    @test csv[1,:] ≈ t[1:end-1] atol=1e-6 rtol=0.
    @test csv[2,:] ≈ t[2:end] atol=1e-6 rtol=0.
    @test csv[3:5,:] ≈ h.components_N atol=1e-13
    @test csv[6,:] ≈ norm.(eachcol(csv[3:5,:])) atol=1e-14
    @test csv[7,:] ≈ h.flow_equivalent_N atol=1e-13
    @test csv[8,:] ≈ csv[9,:] atol=1e-9
    @test csv[8,:] ≈ h.mass_used_kg atol=1e-9
    @test csv[9,:] ≈ h.predicted_mass_used_kg atol=1e-9
    @test sum(csv[8,:]) ≈ sum((a.x_all[7,1]-a.x_all[7,end])*s[7] for (a,s) in zip(z,scales)) atol=1e-9
    return csv
end

function check_gain(path,t,method,direction)
    p=load_policy_from_toml(path)
    @test p.direction==direction && p.method==method
    @test size(p.u_ref)==size(t.u_all)
    @test size(p.x_ref)==size(t.x_all)
    @test size(p.γ_all)==(size(t.u_all,1),length(t.λ),size(t.u_all,2))
    @test all(isfinite,p.α_all) && all(isfinite,p.β_all) && all(isfinite,p.γ_all)
    @test p.p==t.p
    @test p.outcome in (:converged,:postsolve)
    @test p.u_ref ≈ t.u_all atol=1e-13 rtol=0.
    @test p.x_ref ≈ t.x_all atol=1e-11 rtol=0.
    @test p.λ_ref==t.λ
end

function single(root,suffix)
    dir=joinpath(root,"result"*suffix)
    guess=joinpath(dir,"iniguess001.toml")
    sup=joinpath(dir,"hddp-result.toml")
    d=TOML.parsefile(sup)
    c=load_msjl_case(joinpath(data,"config"*suffix*"001.toml"),guess,sup)
    _,_,z=solve_reference(c.problem;c.options...,max_minor_iter=0)
    info=d["diagnostics"]
    @test info["status"]=="solved"
    @test d["lagrange_multiplier"]==z.λ
    @test info["accepted_updates"]==count(d["history"]["update"]["value"])
    states=hcat(d["trajectory"]["state_by_node"]...)
    @test states ≈ z.x_all.*c.scale rtol=0. atol=1e-7
    @test info["residual_rv"] ≈ states[1:6,end]-d["target_rv"] atol=2e-8
    @test info["residual_inf_scaled"] <= d["solver"]["tol_feasible"]
    h=thrust_history(c.problem.model,z)
    csv=check_history(dir,h,[z],[c.scale])
    @test csv[3:5,:]==hcat(d["thrust"]["components_N"]...)
    @test abs(info["mass_balance_error_kg"])<1e-9
    @test isapprox(info["mass_used_kg"],sum(csv[8,:]);atol=1e-10)
    check_gain(joinpath(dir,info["policy_file"]),z,isempty(suffix) ? :hddp : :linearized,:forward)
end

function transfer(root,folder,updates,coasts)
    dir=joinpath(root,folder)
    sup=joinpath(dir,"hddp-result.toml")
    d=TOML.parsefile(sup)
    c=load_msjl_phases(joinpath(data, "..", "phases", "config.toml"),joinpath(dir,"iniguess.toml"),sup)
    _,_,z=solve_reference(c.problem;c.options...,max_minor_iter=0)
    info=d["diagnostics"]
    @test info["status"]=="solved"
    @test d["lagrange_multiplier"]==z.λ
    @test d["node"][2]["state"]==z.nodes[:,2]
    @test info["durations_s"]==z.durations_s
    @test info["epochs_s"]==z.epoch_s
    @test info["parameters"]==Dict(string(k)=>v for (k,v) in pairs(z.parameters))
    @test info["accepted_updates"]==count(d["history"]["update"]["value"])==updates
    @test info["last_checked_gap"]==last(d["history"]["stationarity_gap"]["value"])<d["solver"]["tol_optimal"]
    @test info["residual_inf_scaled"]==norm(z.residual,Inf)<d["solver"]["tol_feasible"]
    @test info["residual"]==z.residual
    @test info["objective"]==z.cost
    @test abs(info["mass_balance_error_kg"])<1e-9
    @test info["coast_mass_loss_kg"]==0.
    @test info["relaxation_gap_kg"]<1e-9
    scales=[Comparison.state_units(a.model) for a in c.problem.phases]
    h=thrust_history(c.problem,z)
    csv=check_history(dir,h,z.phases,scales)
    @test sum(csv[8,:]) ≈ info["mass_used_kg"] atol=1e-10
    @test sum(csv[9,:]) ≈ info["predicted_mass_used_kg"] atol=1e-10
    @test count(iszero,csv[6,:])==coasts
    @test maximum(csv[6,:])<=.5+eps()
    for (i,t) in enumerate(z.phases)
        r=d["trajectory"][i]
        states=hcat(r["state_by_node"]...)
        @test states==t.x_all.*scales[i]
        @test first(r["et_s"])==z.epoch_s[i] && last(r["et_s"])==z.epoch_s[i+1]
        @test all(diff(r["et_s"]).>0.)
        dirn=c.problem.phases[i].direction
        @test r["direction"]==string(dirn)
        destination=dirn==:forward ? size(states,2) : 1
        @test r["match_error_physical"]==states[:,destination]-z.nodes[:,2]
        check_gain(joinpath(dir,r["policy_file"]),t,:linearized,dirn)
    end
end

function run(dir)
    @testset "Replay saved files without changing the controls" verbose=true begin
        @testset "Single arc $suffix" for suffix in ("","-native")
            single(dir,suffix)
        end
        @testset "Two arcs, both directions" begin
            transfer(dir,"transfer",29,17)
        end
        if isdir(joinpath(dir,"free"))
            @testset "Two arcs with free boundaries and date of arrival" begin
                transfer(dir,"free",55,25)
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    run(isempty(ARGS) ? joinpath(@__DIR__,"results") : only(ARGS))
end
end
