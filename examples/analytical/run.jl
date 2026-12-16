# julia --project=. examples/analytical/run.jl --example lqr NEW_DIRECTORY
using HybridDifferentialDynamicProgramming, TOML
isdefined(@__MODULE__, :AnalyticalExamples) || include("cases.jl")
using .AnalyticalExamples

# Save x at N+1 nodes and u at N stages in model units. Keep a separate restart.
# 状態は N+1 節点、入力は N 区間。モデル単位で保存し、再開用の初期推定を分ける。
function run_analytical(paths, directory)
    ispath(directory) && throw(ArgumentError("output already exists: $directory"))
    c = read_analytical_case(paths...)
    mkdir(directory)
    status, trace, z = solve(c.problem; c.options..., is_silent = true)
    d = Dict{String, Any}("title" => c.title, "method" => string(z.method),
        "status" => string(status), "quality" => string(z.quality),
        "termination_reason" => string(z.termination_reason), "failure_reason" => string(z.failure_reason),
        "checks" => haskey(trace, :update) ? length(trace[:update]) : 0)
    if !isempty(z.x_all)
        d["states"] = collect.(eachcol(z.x_all))
        d["controls"] = collect.(eachcol(z.u_all))
        d["lagrange_multiplier"] = z.λ
        model = c.problem.model
        xf = z.x_all[:, end]
        d["objective"] = sum(stage_cost_func(model, z.x_all, z.u_all, NaN, z.p)) +
                         phase_cost_func(model, xf, z.p)
        d["terminal_residual"] = phase_constraint_func(model, xf, z.p)
        save_trjdata_to_toml(z, joinpath(directory, "iniguess001.toml");
                             title = c.title, include_policy = false)
    end
    if !isnothing(z.optimality)
        d["primal_feasibility"] = z.optimality.primal_feasibility
        d["kkt_residual"] = z.optimality.kkt_residual
    end
    if !isnothing(z.policy)
        d["policy_file"] = "hddp-policy.toml"
        save_policy_to_toml(z, joinpath(directory, d["policy_file"]))
    end
    file = joinpath(directory, "hddp-result.toml")
    open(io -> TOML.print(io, d; sorted = true), file, "w")
    println(c.title, "   ", status, "   ", file)
    return status, trace, z
end

function analytical_main(args)
    if args == ["--list"]
        for id in analytical_ids
            println(rpad(id, 22), load_analytical_case(id).title)
        end
        return :listed
    elseif length(args) == 3 && first(args) == "--example"
        _, id, directory = args
        paths = analytical_paths(id)
        ispath(directory) && throw(ArgumentError("directory already exists: $directory"))
        mkdir(directory)
        copies = joinpath.(directory, basename.(paths))
        cp.(paths, copies)
        return run_analytical(copies, joinpath(directory, "result"))
    elseif length(args) == 4
        return run_analytical(args[1:3], args[4])
    end
    throw(ArgumentError("expected --list, --example ID NEW_DIRECTORY or CONFIG GUESS HDDP NEW_DIRECTORY"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = analytical_main(ARGS)
    result === :listed || is_converged(first(result)) || exit(2)
end
