# Run from the repository root with a fresh output directory.
# 終了理由・返却点の品質と、判定直前の反復履歴を別々に検算する。
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test
include("../linear_quadratic.jl")
include("../cycle.jl")

const data = joinpath(@__DIR__, "..", "..", "..", "data")

function record(io, name, result, expected)
    st, t, z = result
    recursive = t isa AbstractVector
    checks = recursive ? length(t) : length(values(t, :cost))
    cost = recursive ? z.cost : last(t, :cost)[2]
    m = z.optimality
    @test st == z.status == expected
    @test m.primal_feasibility == max(m.equality_feasibility, m.inequality_feasibility)
    @test m.kkt_residual == max(m.primal_feasibility, m.dual_feasibility,
                                m.stationarity, m.complementarity)
    row = (; name, status = st, z.termination_reason, z.quality, z.second_order,
           checks, cost, m..., (Symbol("tol_", k) => v for (k,v) in pairs(z.quality_tolerances))...)
    position(io) == 0 && println(io, join(keys(row), ','))
    println(io, join(values(row), ','))
    return z
end

function checks(out)
    mkpath(out)
    open(joinpath(out, "status.csv"), "w") do io
        p = paper_lq()
        loose = solve(p; optimality = (; dual_feasibility = 0.))
        z = record(io, "dual_only", loose, :criteria_met)
        @test z.quality == :infeasible && z.optimality.equality_feasibility == 6.
        cfg = (; Δ_ini = 1e4, σ = .001)
        lq = record(io, "paper_lq", solve(p; cfg...), :optimal)
        capped = record(io, "paper_cap", solve(p; cfg..., max_minor_iter = 1), :max_iterations)
        @test capped.quality == :optimal && capped.cost == lq.cost
        @test lq.cost ≈ exact_lq().cost atol = 1e-11

        opt = (; kkt_residual = 1e-8, minimum_reduced_eigenvalue = 0.)
        for (name, limits, expected) in (("cycle_loose", opt, :criteria_met),
                ("cycle_eq", (; opt..., equality_feasibility = 1e-9), :first_order_converged))
            result = solve(cycle_case(); cyclic_boundary = :paper, Δ_ini = 100., optimality = limits)
            record(io, name, result, expected)
        end

        for (name, model, file, expected) in (
                ("lqr", LQR(), "lqr", :optimal),
                ("bounded", LQR(cxf = [.1,.1], max_thrust = .8), "lqr", :optimal),
                ("integrator", DoubleIntegrator(), "doubleinteg", :optimal))
            model_data = load_trjdata_from_toml(joinpath(data, "$(file)_traj_iniguess001.toml"))
            options = name == "bounded" ? (; max_minor_iter = 1000, trust_region = (; Δ_ini = 1e5),
                forward = (; is_saturated = false)) : load_config_from_toml(joinpath(data, "$(file)_config001.toml"))
            result = solve(HDDP(model, model_data); options..., is_silent = true)
            z = record(io, name, result, expected)
            name == "integrator" || continue
            _, t, _ = result
            # Use actual check indices. Failed sweeps can leave gaps.
            # 後退計算失敗で欠番になり得るため、各検査の実際の番号を使う。
            indices, stationarity = get(t, :stationarity)
            er_indices, er = get(t, :expected_reduction)
            keys = (:equality_feasibility, :inequality_feasibility, :dual_feasibility, :complementarity)
            @test indices == er_indices && all(k -> get(t, k)[1] == indices, keys)
            @test stationarity[only(findall(==(196), indices))] > z.quality_tolerances.stationarity
            @test last(stationarity) <= z.quality_tolerances.stationarity
            open(joinpath(out, "integrator.csv"), "w") do history
                println(history, join((:check, :stationarity, :expected_reduction, keys...,
                                       :tol_stationarity, :tol_feasibility), ','))
                for row in zip(indices, stationarity, er, (values(t, k) for k in keys)...)
                    println(history, join((row..., z.quality_tolerances.stationarity,
                                           z.quality_tolerances.equality_feasibility), ','))
                end
            end
        end
        dir = joinpath(data, "msjl")
        for suffix in ("", "-native")
            c = load_msjl_case(joinpath(dir, "config$(suffix)001.toml"), joinpath(dir, "iniguess001.toml"),
                               joinpath(dir, "hddp$(suffix)001.toml"))
            record(io, "msjl" * suffix, solve(c.problem; c.options...), :first_order_converged)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    @testset "Termination and returned-point metrics" begin
        checks(only(ARGS))
    end
end
