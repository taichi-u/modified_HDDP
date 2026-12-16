using Test, HTTP, JSON, LinearAlgebra, TOML
pushfirst!(LOAD_PATH,dirname(@__DIR__))
using HybridDifferentialDynamicProgramming
BLAS.set_num_threads(1)
ENV["HDDP_STUDIO_WORK"] = mktempdir()
include("server.jl")

function call_api(route, data=Dict(); code=200)
    request = HTTP.Request("POST","/api/"*route,
        ["Content-Type"=>"application/json","Host"=>"127.0.0.1:8771"], JSON.json(data))
    response = handle(request,8771)
    response.status == code || @error "unexpected response" route String(copy(response.body))
    @test response.status == code
    JSON.parse(String(response.body);dicttype=Dict{String,Any})
end

@testset "HDDP Studio" begin
    @test handle(HTTP.Request("GET","/",["Host"=>"remote.example"]),8771).status == 403
    @test handle(HTTP.Request("GET","/",["Host"=>"127.0.0.1:8771","Origin"=>"https://remote.example"]),8771).status == 403
    @test handle(HTTP.Request("GET","/download/../input/config.toml",["Host"=>"localhost:8771"]),8771).status == 400
    @test isempty(call_api("index"))
    mktempdir(WORK) do folder
        info = Dict("id"=>basename(folder), "state"=>"running", "created"=>string(now()))
        save_info(folder,info)
        @test only(call_api("index"))["state"] == "interrupted"
        try
            current[] = Dict{String,Any}("info"=>info)
            @test only(call_api("index"))["state"] == "running"
        finally
            current[] = nothing
        end
    end
    for id in ("solar","cartesian","native")
        request=Dict{String,Any}("name"=>"初期推定", "source"=>Dict("id"=>id))
        d=call_api("preview",request)
        @test d["controls"] == (id=="native" ? 4 : 3)
        @test length(d["states"]) == d["nodes"] == length(d["thrust"])+1
        @test length.(d["states"]) == fill(7,d["nodes"])
        @test d["states"][1] ≈ d["fields"]["state_node"]
        @test d["states"][end][7] < d["states"][1][7]
        c=load_msjl_case(PRESETS[id]...)
        rows=NamedTuple[]
        st,tr,z=solve(c.problem;c.options...,on_iteration=r->push!(rows,r))
        @test z.method == :recursive_hddp
        @test !isempty(rows)
        @test last(rows).residual_inf <= d["fields"]["tol_feasible"]
        @test [r.cost for r in rows] == values(tr,:cost)
        @test [r.accepted for r in rows] == values(tr,:update)
        @test [r.residual_inf for r in rows] == values(tr,:phase_constraint)
        @test [r.iteration for r in rows] == collect(1:length(rows))
        @test is_converged(st)
        if id=="solar"
            out=joinpath(ENV["HDDP_STUDIO_WORK"],"solar-test")
            save_msjl_result(c,st,tr,z,out)
            csv=readlines(joinpath(out,"convergence.csv"))[2:end]
            @test length(csv)==length(rows)
            expected=Dict(zip(get(tr,:kkt_residual)...))
            @test all(isequal(parse(Float64,split(line,',')[5]),get(expected,i,NaN)) for (i,line) in enumerate(csv))
            continue
        end
        request["edits"]=Dict("tol_feasible"=>1e-8, "max_minor_iter"=>1,"record_policy"=>false,
                              "Isp"=>2020., "acceptance_rule"=>"one_sided", "Δ_ini"=>0.15)
        saved=call_api("save",request)
        saved_src=Dict("source"=>Dict("id"=>saved["id"]))
        f=call_api("preview",saved_src)["fields"]
        @test f["Isp"] ≈ 2020
        @test f["acceptance_rule"]=="one_sided"
        @test f["Δ_ini"]==.15
        run=call_api("run",merge(saved_src,Dict("name"=>"1 回")))
        @test timedwait(()->isnothing(progress()),120;pollint=.1)==:ok
        r=call_api("result",Dict("id"=>run["id"]))
        @test r["diagnostics"]["status"]=="max_iterations"
        @test length(r["history"]["cost"]["value"])==1
        @test "thrust.csv" in r["files"]
        @test !("hddp-policy.toml" in r["files"])
        restart=call_api("preview",Dict("source"=>Dict("id"=>run["id"],"restart"=>true)))
        @test restart["states"][end] ≈ r["states"][end]
        @test call_api("preview",Dict("source"=>Dict("files"=>collect(inputs(request["source"])))))["fields"]==d["fields"]
    end
    @testset "Fixed-angle coast examples with MSJL restart" begin
        for id in ("circular_orbit_coast_4", "inclined_ellipse_coast_4")
            req = Dict("name"=>id, "source"=>Dict("id"=>id))
            p = call_api("preview",req)
            @test p["fixed_angle"]["step_rad"] == .1
            @test isempty(p["fields"]["target_rv"]) && p["fields"]["propagation"] == "sundman"
            @test p["fields"]["tof_fwd"] == last(p["elapsed_s"])
            call_api("preview", merge(req,Dict("edits"=>Dict("tof_fwd"=>3600.)));code=400)
            job = call_api("run",req)
            @test timedwait(()->isnothing(progress()),120;pollint=.1)==:ok
            r = call_api("result",Dict("id"=>job["id"]))
            @test r["diagnostics"]["status"] == "first_order_converged"
            @test r["diagnostics"]["duration_s"] == last(r["elapsed_s"])
            @test length(r["diagnostics"]["residual_scaled"]) == (startswith(id,"circular") ? 5 : 1)
            again = call_api("preview",Dict("source"=>Dict("id"=>job["id"],"restart"=>true)))
            @test again["elapsed_s"] ≈ r["elapsed_s"]
            @test again["states"][end] ≈ r["states"][end]
        end
    end
    for mode in ("sundman","impulse_kepler")
        d=call_api("preview",Dict("source"=>Dict("id"=>"native"),"edits"=>Dict("propagation"=>mode)))
        @test d["fields"]["propagation"]==mode
    end
    call_api("preview",Dict("source"=>Dict("id"=>"solar"),"edits"=>Dict("Tmax"=>0.01));code=400)
    files = collect(inputs(Dict("id"=>"cartesian")))
    files[3] = """
        center_id = 10
        gm_km3_s2 = 1.327124400419393e11
        target_frame = "ECLIPJ2000"
        [solver]
        algorithm = "recursive_hddp"
        [[phase]]
        direction = "forward"
        """
    for edits in (Dict(), Dict("Isp"=>2020.))
        msg = call_api("preview", Dict("source"=>Dict("files"=>files), "edits"=>edits);code=400)
        @test occursin("phase_index",msg["error"])
    end
    call_api("preview",Dict("source"=>Dict("files"=>["","[","[solver]"]));code=400)
    call_api("preview",Dict("source"=>Dict("id"=>"../foo"));code=400)
    @test length(call_api("index"))==6
end
