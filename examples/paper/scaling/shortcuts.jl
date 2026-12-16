# Controls for the smoothing schedule. Same seed, terminal rows, weights and final tests.
# 平滑化継続の対照試験。初期値、終端条件、重み、仕上げの判定は本試験と共通。
include(joinpath(@__DIR__, "solve.jl"))

function shortcuts(dir)
    files = [joinpath(dir, "$label.csv") for label in ("direct", "jump")]
    any(ispath, files) && error("refusing to overwrite control trials")
    mkpath(dir)
    @testset "Zero smoothing from the start or after one stage" begin
        for (file, levels) in zip(files, (-1, 0))
            open(file, "w") do io
                for i in 1:4
                    _, z = run_path(io, i; levels)
                    arc = only(z.phases)
                    da, e² = circular(local_state(arc.x[:, end]))
                    @test hypot(da / R_TARGET, sqrt(e²)) ≈ z.f atol = 1e-12
                    @test z.criteria == TIGHT
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    shortcuts(only(ARGS))
end
