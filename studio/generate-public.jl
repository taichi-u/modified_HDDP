# Regenerate only the bundled presets. Never read the user's Studio workspace.
using JSON, TOML, LinearAlgebra
pushfirst!(LOAD_PATH,dirname(@__DIR__))
using HybridDifferentialDynamicProgramming
BLAS.set_num_threads(1)
include("cases.jl")

function generate(out)
    mkpath(out)
    tojson(path,x) = write(joinpath(out,path*".json"),
        JSON.json(x; allownan=true,nan="null",inf="null",ninf="null"))
    rows = NamedTuple[]
    for prop in ("continuous_thrust","impulse_kepler","sundman"),
        model in ("solar","cartesian","native"), rule in ("symmetric","one_sided","symmetric_filter")
        id = join((model,prop,rule),"-")
        mktempdir() do folder
            c = prepare(folder,Dict("source"=>Dict("id"=>model),
                        "edits"=>Dict("propagation"=>prop,"acceptance_rule"=>rule)))
            input = read.(joinpath.(folder,INPUTS),String)
            initial = preview(c)
            status,trace,z = solve(c.problem;c.options...,is_silent=true)
            dest = joinpath(folder,"result")
            saved = save_msjl_result(c,status,trace,z,dest)
            doc = TOML.parsefile(saved.supplement)
            d = doc["diagnostics"]
            hist = get(doc,"history",Dict())
            history = Dict(k=>hist[k] for k in ("phase_constraint","cost","update") if haskey(hist,k))
            names = filter(f->isfile(joinpath(dest,f)),OUTPUTS)
            files = Dict(f=>read(joinpath(dest,f),String) for f in names)
            result = (; describe(c)..., states=doc["trajectory"]["state_by_node"],
                      thrust=doc["thrust"]["components_N"], magnitudes=doc["thrust"]["magnitude_N"],
                      diagnostics=d, history, files=names)
            tojson(id,(;preview=initial,result,inputs=input,files))
            push!(rows,(;id,model,propagation=prop,rule,status=string(status),converged=is_converged(status),
                       state="done",controls=initial.controls,cost=d["cost"],
                       residual=d["residual_inf_scaled"],mass=d["mass_used_kg"]))
            println(id,"  ",status)
        end
    end
    tojson("index",rows)
end

generate(isempty(ARGS) ? joinpath(@__DIR__,"public","examples") : only(ARGS))
