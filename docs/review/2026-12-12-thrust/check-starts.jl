# Independently initialize the two long examples from *_iniguess*.toml.
# The reference restarts are used only *after* each independent solve.
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML

const input_dir = normpath(joinpath(@__DIR__, "..", "..", "..", "data"))
const native_form = "magnitude_relaxed_direction"

function prepare_sundman()
    m = TwoBodySundman(control_formulation=native_form, max_thrust=.07)
    raw = load_trjdata_from_toml(joinpath(input_dir,"twobodysundman_traj_iniguess103.toml"))
    @test_throws ArgumentError HDDP(m,raw)
    # The original driver saturates this guess before the first propagation.
    # Do the same explicitly on a copy, preserving the input file.
    a = only(raw["phase"])
    u = permutedims(hcat(a["control_fwd"]...))
    magnitudes = norm.(eachcol(u))
    @test count(>(m.params.max_thrust),magnitudes) == 1778
    for (k,h) in enumerate(magnitudes)
        h > m.params.max_thrust && (u[:,k] .*= m.params.max_thrust/h)
    end
    a["control_fwd"] = collect.(eachrow(u))
    return HDDP(m,raw), Dict("clipped_intervals"=>1778,
        "input_peak_N"=>maximum(magnitudes) * 1000*m.params.lsf*m.params.msf/m.params.tsf^2)
end

# At the start of each stage use the local velocity direction. Bracket
# the target node radius by varying one common throttle for all 120 orbits.
function prograde(m, x, throttle, n)
    q = zeros(4,n)
    for j in 1:n
        q[:,j] = [throttle; normalize(x[4:6])]
        x = dynamics_func(m,x,q[:,j],NaN,Float64[])
    end
    return q, only(phase_constraint_func(m,x,Float64[]))
end

function prepare_spiral()
    m = DestinySpiral(control_formulation=native_form)
    raw = load_trjdata_from_toml(joinpath(input_dir,"destiny_spiral_iniguess203.toml"))
    a = only(raw["phase"])
    x0, n = a["state_node"], 12000
    lo,hi = .35,.50
    @test last(prograde(m,x0,lo,n)) > 0
    @test last(prograde(m,x0,hi,n)) < 0
    local q, residual, throttle
    for i in 1:14
        throttle = (lo+hi)/2
        q, residual = prograde(m,x0,throttle,n)
        if residual>0
            lo = throttle
        else
            hi = throttle
        end
    end
    @test abs(residual) < 1e-3
    a["control_fwd"] = collect.(eachrow(q))
    return HDDP(m,raw), Dict("initial_throttle"=>throttle)
end

function independent_solve(p, reference, extra)
    m = p.model
    _,_,start = solve(p;max_minor_iter=0,is_silent=true)
    initial = norm(phase_constraint_func(m,start.x_all[:,end],start.p),Inf)
    st,t,z = solve(p;max_minor_iter=300,tol_feasible=1e-5,is_silent=true)
    @test st == :solved
    r = norm(phase_constraint_func(m,z.x_all[:,end],z.p),Inf)
    @test r < initial && r < 1e-5
    @test last(t,:stationarity_gap)[2] < 1e-10
    hist = thrust_history(m,z)
    @test maximum(abs,hist.mass_used_kg-hist.predicted_mass_used_kg) < 1e-9
    @test all(iszero,hist.mass_used_kg[iszero.(z.u_all[1,:])])
    @test all(>=(0),hist.mass_used_kg)
    @test maximum(stage_constraint_func(m,z.x_all,z.u_all,NaN,z.p)) < 1e-12
    # Compare against the four-variable solution obtained from the old optimum.
    saved = HDDP(m,load_trjdata_from_toml(reference))
    @test saved.x0 == p.x0
    _,_,base = solve(saved;max_minor_iter=0,is_silent=true)
    fs = 1000*m.params.lsf*m.params.msf/m.params.tsf^2
    dx = maximum(abs,base.x_all-z.x_all)
    du = fs*maximum(abs,cartesian_thrust(m,base.u_all)-cartesian_thrust(m,z.u_all))
    dm = m.params.msf*abs(base.x_all[7,end]-z.x_all[7,end])
    @test dm < 1e-4
    @test dx < 1e-3
    @test du < 1e-3
    return merge(Dict{String,Any}("status"=>string(st),"iterations"=>length(t[:update]),
        "initial_residual_inf_scaled"=>initial,"residual_inf_scaled"=>r,
        "stationarity_gap"=>last(t,:stationarity_gap)[2],
        "mass_used_kg"=>sum(hist.mass_used_kg),"coast_intervals"=>count(iszero,z.u_all[1,:]),
        "max_state_difference_scaled"=>dx,"max_thrust_component_difference_N"=>du,
        "final_mass_difference_kg"=>dm),extra)
end

function check_initialization(directory, output)
    ispath(output) && throw(ArgumentError("choose a new output file"))
    results = Dict{String,Any}()
    @testset "Long arcs with independent initial controls" begin
        for (name,prepare) in (("twobodysundman_traj_optimal103",prepare_sundman),
                              ("destiny_spiral_optimal203",prepare_spiral))
            p,extra = prepare()
            results[name] = independent_solve(p,joinpath(directory,name,"restart.toml"),extra)
            println(name,"   ",results[name])
            flush(stdout)
        end
    end
    open(io->TOML.print(io,results;sorted=true),output,"w")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || throw(ArgumentError("pass the results directory from check-long.jl and a new TOML path"))
    check_initialization(ARGS...)
end
