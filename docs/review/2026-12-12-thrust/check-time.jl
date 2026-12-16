# Use the elapsed seconds and signed thrust in the CSV. Integrate the
# physical time equations directly instead of differentiating with respect to ν.
module TimeReplay
using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Test

function physical_rate(x, force, flow, gm, exhaust)
    r = sqrt(x[1]^2+x[2]^2+x[3]^2)
    a = -gm/r^3
    b = 1/(1000*x[7]) # N / kg to km / s²
    return (x[4],x[5],x[6],a*x[1]+b*force[1],a*x[2]+b*force[2],
            a*x[3]+b*force[3],-flow/exhaust)
end

function time_propagate(values::AbstractMatrix{Float64}, x0::AbstractVector{Float64}, gm, exhaust, subdivisions)
    trajectory = Matrix{Float64}(undef,7,size(values,1)+1)
    trajectory[:,1] .= x0
    x = ntuple(i->x0[i],Val(7))
    correction = ntuple(_->0.,Val(7))
    for j in axes(values,1)
        h = (values[j,2]-values[j,1])/subdivisions
        force = (values[j,3],values[j,4],values[j,5])
        flow = values[j,7]

        for _ in 1:subdivisions
            a = physical_rate(x,force,flow,gm,exhaust)
            b = physical_rate(x .+ (h/2) .* a,force,flow,gm,exhaust)
            c = physical_rate(x .+ (h/2) .* b,force,flow,gm,exhaust)
            d = physical_rate(x .+ h .* c,force,flow,gm,exhaust)
            # Compensated addition reduces round-off over millions of steps.
            inc = (h/6) .* (a .+ 2 .* b .+ 2 .* c .+ d) .- correction
            next = x .+ inc
            correction = (next .- x) .- inc
            x = next
        end
        trajectory[:,j+1] .= x
    end
    return trajectory
end

# An independent time reference from the initial state and continuous
# state/time integration. The other option reproduces the original clock
# implementation at ce4b41b, restarting each stage from its saved node.
function angle_replay(model, z, scale; restart=false)
    H = HybridDifferentialDynamicProgramming
    D = H.Dynamics
    function rhs!(dy,y,params,ν)
        r,v = view(y,1:3),view(y,4:6)
        D.eom_tbp_sundman!(view(dy,1:11),view(y,1:11),params,ν)
        dy[12] = norm(r)^2/norm(cross(r,v))
        return nothing
    end
    w = similar(z.x_all)
    w[:,1] = z.x_all[:,1]
    seconds = zeros(size(z.u_all,2))
    for k in axes(z.u_all,2)
        x = restart ? z.x_all[:,k] : w[:,k]
        arc = H.make_propagator(model,[x;z.u_all[:,k]],false)
        ode = D.ODEProblem(rhs!,[arc.x0;0.],arc.νspan,arc.kwargs)
        sol = D.solve_to_endpoint(ode;abstol=restart ? 1e-12 : 1e-13,
            reltol=restart ? 1e-11 : 1e-13, save_everystep=false)
        w[:,k+1] = sol.u[end][1:7]
        seconds[k] = sol.u[end][12]*model.params.tsf
    end
    return scale .* w, cumsum(seconds)
end

function replay(path, model, isp, msf)
    p = HDDP(model,load_trjdata_from_toml(joinpath(path,"restart.toml")))
    _,_,z = solve(p;max_minor_iter=0,is_silent=true)
    rows = readlines(joinpath(path,"thrust.csv"))
    values = permutedims(reduce(hcat,[parse.(Float64,split(row,',')) for row in rows[2:end]]))
    @test size(values) == (p.n_stage,9)
    scale = [1e5,1e5,1e5,1.,1.,1.,msf]
    reference = scale .* z.x_all
    gm, exhaust = 398600.4354360959, 9.8*isp
    prev = nothing
    report = Dict{String,Any}()
    for n in (8,16,32,64,128,256)
        test = time_propagate(values,reference[:,1],gm,exhaust,n)
        Δ = test - reference
        r = phase_constraint_func(model,test[:,end] ./ scale,p.p)
        d = Dict("max_position_km"=>maximum(abs,Δ[1:3,:]),
            "max_velocity_km_s"=>maximum(abs,Δ[4:6,:]),
            "max_mass_kg"=>maximum(abs,Δ[7,:]),
            "final_position_km"=>maximum(abs,Δ[1:3,end]),
            "final_velocity_km_s"=>maximum(abs,Δ[4:6,end]),
            "residual_inf_scaled"=>norm(r,Inf))
        if prev !== nothing
            d["max_position_change_km"] = maximum(abs,test[1:3,:]-prev[1:3,:])
        end
        @test all(isfinite,test)
        @test all(diff(test[7,:]) .<= 0)
        report[string(n)] = d
        println(basename(path), "   RK4/", n, "   ", d)
        flush(stdout)
        prev = test
    end
    fine = report["256"]
    @test fine["residual_inf_scaled"] < 1e-5
    @test fine["max_position_km"] < 1e-3
    @test fine["max_velocity_km_s"] < 1e-7
    @test fine["max_mass_kg"] < 1e-8
    @test fine["max_position_change_km"] < 1e-3
    @test fine["max_position_km"] < report["16"]["max_position_km"]
    angular, epochs = angle_replay(model,z,scale)
    report["angle"] = Dict("max_position_km"=>maximum(abs,angular[1:3,:]-reference[1:3,:]),
        "max_epoch_change_s"=>maximum(abs,epochs-values[:,2]))
    @test report["angle"]["max_epoch_change_s"] < 1e-6
    @test report["angle"]["max_position_km"] < 1e-4
    # Change only the switching times. Keep the physical forces, integrator
    # and reference nodes identical for the before/after comparison.
    _,original = angle_replay(model,z,scale;restart=true)
    shift = maximum(abs,original-values[:,2])
    values[:,2] = original
    values[2:end,1] = original[1:end-1]
    old = time_propagate(values,reference[:,1],gm,exhaust,256)
    report["before"] = Dict("max_epoch_change_s"=>shift,
        "max_position_km"=>maximum(abs,old[1:3,:]-reference[1:3,:]),
        "max_velocity_km_s"=>maximum(abs,old[4:6,:]-reference[4:6,:]),
        "max_mass_kg"=>maximum(abs,old[7,:]-reference[7,:]))
    @test report["before"]["max_position_km"] > fine["max_position_km"]
    @test shift < 1e-3
    println("Clock comparison   ", report["angle"], "   ",report["before"])
    return report
end

function run_replay(root, output)
    ispath(output) && throw(ArgumentError("choose a new report path"))
    report = Dict{String,Any}()
    @testset "Long histories in physical time" begin
        for (name,C,T,isp,msf) in (
            ("twobodysundman_traj_optimal103",TwoBodySundman,.07,2000.,1000.),
            ("destiny_spiral_optimal203",DestinySpiral,.04,3000.,100.))
            m = C(;control_formulation=:magnitude_relaxed_direction,max_thrust=T)
            report[name] = replay(joinpath(root,name),m,isp,msf)
        end
    end
    open(io->TOML.print(io,report;sorted=true),output,"w")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==2 || throw(ArgumentError("pass the results directory and a new report path"))
    run_replay(ARGS...)
end
end
