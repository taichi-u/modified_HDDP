const H = HybridDifferentialDynamicProgramming
const MSJL = joinpath(@__DIR__, "..", "data", "msjl")
const EXAMPLES = joinpath(@__DIR__, "examples")
const PRESETS = Dict(
    "solar" => (joinpath(MSJL,"config001.toml"), joinpath(EXAMPLES,"transfer-guess.toml"),
                joinpath(EXAMPLES,"transfer-hddp.toml")),
    "cartesian" => joinpath.(MSJL, ("config001.toml","iniguess001.toml","hddp001.toml")),
    "native" => joinpath.(MSJL, ("config-native001.toml","iniguess001.toml","hddp-native001.toml")))
const INPUTS = ("config.toml", "iniguess.toml", "hddp.toml")
const OUTPUTS = ("iniguess.toml", "hddp-result.toml", "thrust.csv", "hddp-policy.toml",
                 "states.csv", "convergence.csv")
const WORK = get(ENV, "HDDP_STUDIO_WORK", joinpath(@__DIR__, "work"))

function snapshot(id)
    occursin(r"\A[0-9a-f]{24}\z", id) || throw(ArgumentError("ケース ID が不正です"))
    dir = joinpath(WORK,id)
    isfile(joinpath(dir,"info.toml")) || throw(ArgumentError("ケースが見つかりません"))
    dir
end

function inputs(source)
    if haskey(source, "files")
        files = source["files"]
        files isa Vector && length(files) == 3 && all(x -> x isa String, files) ||
            throw(ArgumentError("3 つの TOML が必要です"))
        return files
    end
    id = source["id"]
    if haskey(PRESETS, id)
        return read.(PRESETS[id], String)
    end
    dir = snapshot(id)
    files = get(source,"restart",false) ?
        (joinpath(dir,INPUTS[1]), joinpath(dir,"result",OUTPUTS[1]), joinpath(dir,"result",OUTPUTS[2])) :
        joinpath.(dir,INPUTS)
    return read.(files, String)
end

write_toml(path, data) = open(io -> TOML.print(io, data; sorted=true), path, "w")

# Only edit the selected forward arc. Keep unknown keys and other phases intact.
function configure!(paths, edits)
    cfg, guess = H.msjl_toml.(paths[1:2])
    extra = TOML.parsefile(paths[3])
    haskey(extra,"phase_index") || throw(ArgumentError("Studio は phase_index で選ぶ単一の前進区間に対応しています"))
    i = extra["phase_index"]
    phase = guess["phase"][i]
    aux = get!(cfg["phase"][i], "auxdata", Dict{String,Any}())
    engine = get!(aux, "engine", Dict{String,Any}())
    solver = get!(extra, "solver", Dict{String,Any}())
    trust = H.trust_table(extra)
    isnothing(trust) && (trust = get!(solver, "trust_region", Dict{String,Any}()))
    for (key,value) in edits
        if key == "propagation"
            for d in (get(cfg,"dynamics",Dict()), cfg["phase"][i]["dynamics"])
                haskey(d,key) && (d[key] = value)
            end
            get!(extra,"dynamics",Dict{String,Any}())[key] = value
        elseif key in ("Tmax","Isp")
            engine[key] = value
        elseif key in ("tof_fwd","state_node")
            phase[key] = value
        elseif key == "target_rv"
            extra[key] = value
        elseif key in ("max_minor_iter","tol_optimal","tol_feasible","record_policy")
            solver[key] = value
        elseif key in ("acceptance_rule","Δ_ini")
            trust[key] = value
        else
            throw(ArgumentError("未対応の設定項目 $key"))
        end
    end
    # A restart is a new input. Never re-export stale trajectories as its solution.
    for k in ("diagnostics","thrust","history","trajectory")
        delete!(extra,k)
    end
    write_toml.(paths, (cfg, guess, extra))
end

function prepare(dir, request)
    paths = joinpath.(dir,INPUTS)
    write.(paths, inputs(request["source"]))
    edits = get(request,"edits",Dict())
    if !isempty(edits) || get(request["source"],"restart",false)
        configure!(paths, edits)
    end
    c = load_msjl_case(paths...)
    c.problem isa H.ModelHDDP || throw(ArgumentError("Studio は phase_index で選ぶ単一の前進区間に対応しています"))
    n = get(c.options, :max_minor_iter, 300)
    n <= 100000 || throw(ArgumentError("反復上限は 100000 以下で指定してください"))
    c
end

function settings(c)
    m = c.problem.model.params
    t = get(c.options, :trust_region, (;))
    native = size(c.problem.u_all_guess,1) == 4
    filter = get(get(c.options,:recursive,(;)),:use_filter,false)
    return (; state_node=c.guess["phase"][c.i]["state_node"], target_rv=c.extra["target_rv"],
            Tmax=c.tmax, Isp=m.isp*m.tsf, tof_fwd=c.tof, propagation=string(m.propagation),
            max_minor_iter=get(c.options,:max_minor_iter,300),
            tol_optimal=get(c.options,:tol_optimal,1e-10), tol_feasible=get(c.options,:tol_feasible,1e-10),
            Δ_ini=get(t,:Δ_ini,native ? 0.2 : 0.1), record_policy=get(c.options,:record_policy,true),
            acceptance_rule=string(get(t,:acceptance_rule,filter ? :symmetric_filter : :symmetric)))
end

function describe(c)
    return (; fields=settings(c), frame=c.extra["target_frame"], center=c.extra["center_id"],
        phase=c.i, nodes=c.problem.n_stage + 1, controls=c.problem.nᵤ,
        custom_stop=haskey(c.options,:optimality) || haskey(c.options,:quality))
end

function preview(c)
    p = c.problem
    states = [p.x0]
    for u in eachcol(p.u_all_guess)
        push!(states, dynamics_func(p.model,last(states),u,nothing,p.p))
    end
    trajectory = Trajectory(reduce(hcat,states),copy(p.u_all_guess),copy(p.λ),copy(p.p))
    h = thrust_history(p.model,trajectory)
    return (; describe(c)..., states=[x .* c.scale for x in states],
        thrust=collect.(eachcol(h.components_N)), magnitudes=h.magnitude_N)
end

function result(id)
    dir = snapshot(id)
    out = joinpath(dir,"result")
    c = load_msjl_case(joinpath.(dir, INPUTS)...)
    doc = TOML.parsefile(joinpath(out,"hddp-result.toml"))
    return (; describe(c)..., states=doc["trajectory"]["state_by_node"],
        thrust=doc["thrust"]["components_N"], magnitudes=doc["thrust"]["magnitude_N"],
        diagnostics=doc["diagnostics"], history=doc["history"],
        files=filter(name -> isfile(joinpath(out,name)),OUTPUTS))
end
