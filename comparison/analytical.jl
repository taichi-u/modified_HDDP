# Explicitly opt in to comparisons / 比較するときだけ旧解法と多点射撃法を読み込む。
using HybridDifferentialDynamicProgramming, LinearAlgebra
isdefined(@__MODULE__, :AnalyticalExamples) || include("../examples/analytical/cases.jl")
isdefined(@__MODULE__, :Comparison) || include("Comparison.jl")
using .AnalyticalExamples, .Comparison

function compare_analytical(c)
    # All methods use the same model, controls and endpoints. Shooting fixes both nodes.
    # 同じモデル・初期制御・境界値を使用。多点射撃法は両端の状態を固定する。
    p, options = c.problem, c.options
    limit = get(options, :max_minor_iter, 1000)
    tol = get(options, :tol_feasible, 1e-10)
    trust = merge((; Δ_max = 1e6, Δ_min = 1e-12, scaling_for_λ = 1., ϵ_svd = 1e-13,
                     κ_easy = 1e-10, max_iter = 150), get(options, :trust_region, (;)))
    st, _, z = solve(p; options..., is_silent = true)
    old_st, _, old = solve_legacy(p; options..., trust_region = trust, is_silent = true)
    problem = MultiPhaseProblem([ShootingPhase(p)], [p.x0, p.model.params.xf_target])
    ms_st, _, ms = solve_shooting(problem; max_minor_iter = limit, tol_feasible = tol, is_silent = true)

    # Evaluate J, terminal error and control violation on the same physical trajectory convention.
    # 共通の状態・制御の並びで目的関数 J、終端誤差と入力上限違反を再計算する。
    function evaluate(method, status, traj)
        x, u = traj.x_all, traj.u_all
        xf = x[:, end]
        J = sum(stage_cost_func(p.model, x, u, NaN, p.p)) + phase_cost_func(p.model, xf, p.p)
        return (; method, status, objective = J, terminal_inf = norm(xf - p.model.params.xf_target, Inf),
            bound_violation = max(0., maximum(abs, u) - p.model.params.max_thrust),
            control_delta_inf = maximum(abs, u - z.u_all), state_delta_inf = maximum(abs, x - z.x_all))
    end
    return (evaluate(z.method, st, z), evaluate(old.method, old_st, old),
            evaluate(:multiple_shooting, ms_st, only(ms.phases)))
end

function analytical_comparison(args, io = stdout)
    length(args) == 1 || throw(ArgumentError("expected an analytical example ID or --all"))
    ids = only(args) == "--all" ? analytical_ids : (only(args),)
    for (i, id) in enumerate(ids)
        rows = compare_analytical(load_analytical_case(id))
        i == 1 && println(io, "example,", join(keys(first(rows)), ','))
        for row in rows
            println(io, id, ',', join(values(row), ','))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    analytical_comparison(ARGS)
end
