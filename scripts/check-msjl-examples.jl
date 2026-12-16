# julia --project=. scripts/check-msjl-examples.jl NEW_DIRECTORY
# All runs retain the three inputs, solution, restart files and CSVs.
# 全例で入力3ファイルと、解・再開用ファイル・CSVを保管する。
module CheckMSJLExamples
using LinearAlgebra, Test
include("run-msjl.jl")
BLAS.set_num_threads(1)

function verify(e, root)
    dir = joinpath(root, e.id)
    status = main(["--example", e.id, dir])
    folder = joinpath(dir, "result")
    cfg, ini, sup = joinpath.(dir, ("config001.toml", "iniguess001.toml", "hddp001.toml"))
    @test read.((cfg, ini, sup)) == read.(e.paths)
    output = joinpath(folder, "hddp-result.toml")
    doc = TOML.parsefile(output)
    d = doc["diagnostics"]
    @test d["method"] == "recursive_hddp" && d["status"] == string(status)
    @test all(f -> isfile(joinpath(folder, f)),
        ("states.csv", "thrust.csv", "convergence.csv", "hddp-policy.toml"))
    c = load_msjl_case(cfg, joinpath(folder, "iniguess001.toml"), output)
    _, _, z = solve(c.problem; c.options..., max_minor_iter = 0)
    # Replay the returned point without taking another optimization step.
    # 再開直後の最適化更新を行わず、保存された全節点をモデル単位で再伝播する。
    dx = if c.problem isa RecursiveHDDP
        @test length(z.phases) == length(doc["trajectory"])
        maximum(maximum(abs, a.x .- hcat(b["state_by_node"]...) ./ b["model_units"])
                for (a, b) in zip(z.phases, doc["trajectory"]))
    else
        maximum(abs, z.x_all .- hcat(doc["trajectory"]["state_by_node"]...) ./ c.scale)
    end
    @test dx < 1e-9
    @test abs(d["mass_balance_error_kg"]) < 1e-7
    if occursin("_step_", e.id)
        @test status == :max_iterations
    elseif e.id == "signed_fuel"
        # Report current nonconvergence and allow a future improvement. / 計算失敗を反復上限と混同しない。
        @test status == :max_iterations || is_converged(status)
    else
        @test is_converged(status)
    end
    checks = length(readlines(joinpath(folder, "convergence.csv"))) - 1
    return (; example = e.id, name = e.title, status, checks, residual = d["residual_inf_scaled"],
            mass_balance_kg = d["mass_balance_error_kg"], replay_inf = dx)
end

function run_all(root)
    mkdir(root)
    open(joinpath(root, "examples.csv"), "w") do io
        for (i, e) in enumerate(example_catalog)
            @testset "$(e.title)" begin
                row = verify(e, root)
                i == 1 && println(io, join(keys(row), ','))
                println(io, join(values(row), ','))
                flush(io)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "MSJL examples and restart" begin
        run_all(only(ARGS))
    end
end
end
