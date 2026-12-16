# Export physical forces from the saved nominal controls without another solve.
# 保存した基準制御から実推力を復元。単位は時間が秒、推力が N、質量が kg。
using LinearAlgebra, TOML, Test

function export_forces(dir, tag, n, seconds, scale, nominal_mass)
    doc = TOML.parsefile(joinpath(dir, "$tag-policy.toml"))
    p = haskey(doc, "phase") ? only(doc["phase"]) : doc
    @test doc["outcome"] == "converged"
    @test p["intervals"] == n
    u = reshape(p["control_reference"], p["nu"], n)
    x = reshape(p["state_reference"], 7, n + 1)
    @test 1000 * x[7, end] ≈ nominal_mass atol = 1e-8
    file = joinpath(dir, "$tag-thrust.csv")
    ispath(file) && error("existing file: $file")
    open(file, "w") do io
        println(io, "k,start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,model_mass_end_kg")
        for k in 1:n
            # Either scaled Cartesian forces or (τ, d) / 直交3成分、または推力率と方向。
            F = size(u, 1) == 3 ? scale * u[:, k] : scale * u[1, k] * u[2:4, k]
            @test norm(F) <= (n == 40 ? .2 : .5) + 1e-12
            @test 0 < x[7, k + 1] <= x[7, k]
            println(io, join((k, seconds * (k - 1) / n, seconds * k / n,
                              F..., norm(F), 1000 * x[7, k + 1]), ','))
        end
    end
end

function result_mass(dir, file, stage, inputs = nothing)
    header, rows... = split.(readlines(joinpath(dir, file)), ',')
    records = [Dict(zip(header, row)) for row in rows]
    data = only(filter(records) do r
        isnothing(inputs) ? r["label"] == stage :
            r["stage"] == stage && r["inputs"] == string(inputs)
    end)
    return parse(Float64, data[isnothing(inputs) ? "mass_kg" : "model_kg"])
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir = only(ARGS)
    @testset "Nominal thrust history" begin
        export_forces(dir, "rev1-recheck", 40, 1165.65 * 86400, .2,
                      result_mass(dir, "multirev.csv", "recheck"))
        export_forces(dir, "msjl3-original", 2, 3600., 100.,
                      result_mass(dir, "msjl-recheck.csv", "original", 3))
        export_forces(dir, "msjl4-baseline", 2, 3600., .5,
                      result_mass(dir, "msjl-recheck.csv", "baseline", 4))
    end
end
