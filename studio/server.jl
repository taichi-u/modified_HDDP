using HTTP, JSON, TOML, Dates, Random
using HybridDifferentialDynamicProgramming
Base.include(@__MODULE__, joinpath(@__DIR__, "cases.jl"))

const WEB = joinpath(@__DIR__, "web")
const ASSETS = Dict("/"=>"index.html", "/app.js"=>"app.js", "/plots.js"=>"plots.js",
                    "/style.css"=>"style.css", "/mark.svg"=>"mark.svg")
const joblock = ReentrantLock()
const current = Ref{Union{Nothing,Dict{String,Any}}}(nothing)
struct Cancelled <: Exception end

function save_info(dir, info)
    write_toml(joinpath(dir,"next.toml"), info)
    mv(joinpath(dir,"next.toml"), joinpath(dir,"info.toml"); force=true)
end

function index()
    entries = Dict{String,Any}[]
    for id in readdir(WORK)
        file = joinpath(WORK,id,"info.toml")
        isfile(file) || continue
        entry = TOML.parsefile(file)
        job = current[]
        if entry["state"] == "running" && (isnothing(job) || job["info"]["id"] != id)
            entry["state"] = "interrupted"
        end
        push!(entries,entry)
    end
    sort!(entries,by=x -> x["created"],rev=true)
end

function progress()
    lock(joblock) do
        job = current[]
        isnothing(job) && return nothing
        return (; info=copy(job["info"]), rows=copy(job["rows"]),
                 stopping=job["stopping"], seconds=time()-job["start"])
    end
end

function cancel(id)
    lock(joblock) do
        job = current[]
        if !isnothing(job) && job["info"]["id"] == id
            job["stopping"] = true
        end
    end
    return (; ok=true)
end

function execute(job, c, dir)
    observe = row -> lock(joblock) do
        job["stopping"] && throw(Cancelled())
        push!(job["rows"],row)
    end
    info = copy(job["info"])
    try
        status, trace, traj = solve(c.problem; c.options..., is_silent=true, on_iteration=observe)
        lock(joblock) do
            job["stopping"] && throw(Cancelled())
        end
        isempty(traj.x_all) && error("軌道を取得できませんでした ($status, $(traj.failure_reason))")
        files = save_msjl_result(c,status,trace,traj,joinpath(dir,"result"))
        d = TOML.parsefile(files.supplement)["diagnostics"]
        merge!(info, Dict("state"=>"done", "status"=>string(status), "converged"=>is_converged(status),
            "cost"=>d["cost"], "residual"=>d["residual_inf_scaled"], "mass"=>d["mass_used_kg"]))
    catch err
        if err isa Cancelled
            info["state"] = "stopped"
        else
            info["state"] = "error"
            info["error"] = sprint(showerror,err)
            @error "HDDP" exception=(err, catch_backtrace())
        end
    finally
        info["seconds"] = time()-job["start"]
        info["iterations"] = length(job["rows"])
        lock(joblock) do
            current[] = nothing
            save_info(dir,info)
        end
    end
end

function submit(request, run)
    name = strip(request["name"])
    1 <= length(name) <= 80 || throw(ArgumentError("ケース名は 1〜80 文字で入力してください"))
    mktempdir(WORK) do temp
        c = prepare(temp, request)
        # Keep snapshot IDs independent of numerical random seeds. / 数値計算の乱数シードと保存IDを分離する。
        id = bytes2hex(rand(RandomDevice(), UInt8, 12))
        info = Dict{String,Any}("id"=>id, "name"=>name, "created"=>string(now()),
            "state"=>run ? "running" : "saved", "max"=>settings(c).max_minor_iter,
            "propagation"=>settings(c).propagation, "controls"=>c.problem.nᵤ)
        lock(joblock) do
            run && !isnothing(current[]) && throw(ArgumentError("実行中の計算があります"))
            dir = joinpath(WORK,id)
            mkdir(dir)
            for name in INPUTS
                cp(joinpath(temp,name),joinpath(dir,name))
            end
            save_info(dir,info)
            if run
                job = Dict{String,Any}("info"=>info, "start"=>time(), "rows"=>NamedTuple[], "stopping"=>false)
                current[] = job
                Threads.@spawn execute(job,c,dir)
            end
        end
        return info
    end
end

function api(route, req)
    if route == "/api/preview"
        return mktempdir(dir -> preview(prepare(dir,req)), WORK)
    elseif route == "/api/save" || route == "/api/run"
        return submit(req,route == "/api/run")
    elseif route == "/api/stop"
        return cancel(req["id"])
    elseif route == "/api/active"
        return progress()
    elseif route == "/api/index"
        return lock(index,joblock)
    elseif route == "/api/result"
        return result(req["id"])
    end
    throw(ArgumentError("未対応のリクエスト"))
end

function respond(status, body, mime; headers=Pair{String,String}[])
    HTTP.Response(status, ["Content-Type"=>mime, "Cache-Control"=>"no-store",
        "X-Content-Type-Options"=>"nosniff", "Cross-Origin-Resource-Policy"=>"same-origin",
        "Content-Security-Policy"=>"default-src 'self'; object-src 'none'; frame-ancestors 'none'; base-uri 'none'",
        headers...],body)
end
json_response(data, status=200) = respond(status,
    JSON.json(data; allownan=true,nan="null",inf="null",ninf="null"),"application/json; charset=utf-8")

function handle(request,port)
    host = HTTP.header(request,"Host")
    origin = HTTP.header(request,"Origin")
    if !(host in ("127.0.0.1:$port","localhost:$port")) || !(isempty(origin) || origin == "http://$host")
        return HTTP.Response(403)
    end
    path = request.target
    try
        if request.method == "GET" && haskey(ASSETS,path)
            file = ASSETS[path]
            mime = Dict(".html"=>"text/html", ".css"=>"text/css", ".js"=>"text/javascript", ".svg"=>"image/svg+xml")
            return respond(200,read(joinpath(WEB,file)),mime[splitext(file)[2]]*"; charset=utf-8")
        elseif request.method == "GET" && startswith(path,"/download/")
            parts = split(path,'/')
            length(parts)==5 || return HTTP.Response(404)
            _,_,id,kind,file = parts
            dir = snapshot(id)
            if kind == "result" && file in OUTPUTS
                dir = joinpath(dir,"result")
            elseif kind != "input" || !(file in INPUTS)
                return HTTP.Response(404)
            end
            isfile(joinpath(dir,file)) || return HTTP.Response(404)
            return respond(200,read(joinpath(dir,file)),"application/octet-stream";
                           headers=["Content-Disposition"=>"attachment; filename=\"$file\""])
        elseif request.method == "POST" && startswith(path,"/api/")
            HTTP.header(request,"Content-Type") == "application/json" || return HTTP.Response(415)
            length(request.body) <= 32*1024^2 || return json_response((; error="入力は合計 32 MiB までです"),413)
            req = JSON.parse(String(request.body);dicttype=Dict{String,Any})
            return json_response(api(path,req))
        end
        return HTTP.Response(404)
    catch err
        err isa InterruptException && rethrow()
        return json_response((; error=first(sprint(showerror,err),500)),400)
    end
end

function listen_studio(port)
    mkpath(WORK)
    HTTP.serve!(r -> handle(r,port), "127.0.0.1", port; verbose=false)
end
