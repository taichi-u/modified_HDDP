# julia --project=. comparison/legacy_hddp/verify.jl <new-output-directory>
# 同じ初期状態・制御・終端条件で比較。実行時間はコンパイルと入出力を除く。
using HybridDifferentialDynamicProgramming, LinearAlgebra, Statistics, Test
isdefined(@__MODULE__, :Comparison) || include(joinpath(@__DIR__, "..", "Comparison.jl"))
using .Comparison
const H = HybridDifferentialDynamicProgramming
isdefined(@__MODULE__, :AnalyticalExamples) || include(joinpath(@__DIR__, "../../examples/analytical/cases.jl"))
using .AnalyticalExamples
const analytical_keys = ("lqr" => "lqr", "bounded" => "bounded_lqr", "integrator" => "double_integrator")
comparison_id(name) = get(Dict(analytical_keys), name, example_id(name))

isdefined(@__MODULE__, :MSJLExamples) || include(joinpath(@__DIR__, "../../scripts/msjl-examples.jl"))
using .MSJLExamples

# Preserve the CSV keys for old analyses. Every orbit starts with the same
# three files as the CLI, with numerical settings overridden for comparison.
# 既存CSVの識別子は維持。軌道の入力はCLIと共通で、比較用の数値設定だけ上書き。
function cases()
    linear = map(analytical_keys) do (name, id)
        c = load_analytical_case(id)
        radius = get(get(c.options, :trust_region, (;)), :Δ_ini, .1)
        (name, c.problem, radius, c.options.max_minor_iter, get(c.options, :tol_feasible, 1e-10))
    end
    orbits = map(filter(e -> !isnothing(e.legacy), example_catalog)) do e
        c = load_msjl_case(e.paths...)
        radius = get(get(c.options, :trust_region, (;)), :Δ_ini, .1)
        (e.legacy, c.problem, radius, c.options.max_minor_iter, c.options.tol_feasible)
    end
    return [linear..., orbits...]
end

function measure(run)
    run()  # compile before timing / コンパイルを除外
    samples = map(1:3) do _
        GC.gc()
        @timed run()
    end
    st, _, z = first(samples).value
    # A failed factorization may stop at different iterates. Keep every attempt.
    # 分解失敗時は停止点が異なり得るため各試行を保存。収束解の再現性は別途検査。
    if is_converged(st)
        @test all(s -> s.value[1] == st && s.value[3].x_all ≈ z.x_all &&
                      s.value[3].u_all ≈ z.u_all && s.value[3].λ ≈ z.λ, samples)
    end
    return map(samples) do sample
        status, history, point = sample.value
        (; st = status, t = history, z = point, ms = 1000sample.time, allocated = sample.bytes,
           retained = Base.summarysize((history, point)))
    end
end

# Recompute the cost, constraints and all N+1 states from the returned controls.
# 返却制御から全節点を再伝播。J は終端乗数・拡大項を含まない。
function metrics(p, run)
    z, t = run.z, run.t
    x = copy(p.x0)
    defect = 0.
    for k in axes(z.u_all, 2)
        x = dynamics_func(p.model, x, z.u_all[:, k], k, p.p)
        defect = max(defect, norm(x - z.x_all[:, k+1], Inf))
    end
    @test defect < 1e-9
    J = sum(stage_cost_func(p.model, z.x_all, z.u_all, NaN, p.p)) +
        phase_cost_func(p.model, z.x_all[:, end], p.p)
    ψ = norm(phase_constraint_func(p.model, z.x_all[:, end], p.p), Inf)
    g = max(0., maximum(stage_constraint_func(p.model, z.x_all, z.u_all, NaN, p.p)))
    @test g < 1e-10
    n = haskey(t, :update) ? length(t[:update]) : 0
    if n > 0
        @test last(t, :cost)[2] ≈ J atol = 1e-10
        @test last(t, :phase_constraint)[2] ≈ ψ atol = 1e-12
    end
    kkt = isnothing(z.optimality) ? NaN : z.optimality.kkt_residual
    policy = isnothing(z.policy) ? :none : z.policy.outcome
    return (; method = z.method, status = run.st, quality = z.quality, second_order = z.second_order,
        failure = z.failure_reason, iterations = n,
        accepted = n == 0 ? 0 : count(values(t, :update)), objective = J, equality_inf = ψ,
        inequality_max = g, kkt, replay_inf = defect, policy, time_ms = run.ms,
        allocated_bytes = run.allocated, history_solution_bytes = run.retained)
end

function difference(old, new)
    δ(x, y) = maximum(abs, x - y; init = 0.)
    gain(k) = isnothing(old.policy) || isnothing(new.policy) ? NaN :
        δ(getproperty(old.policy, k), getproperty(new.policy, k))
    return (; xf_inf = δ(old.x_all[:, end], new.x_all[:, end]), u_inf = δ(old.u_all, new.u_all),
        lambda_inf = δ(old.λ, new.λ), alpha_inf = gain(:α_all), beta_inf = gain(:β_all),
        gamma_inf = gain(:γ_all))
end

function save_csv(directory, file, rows)
    open(joinpath(directory, file), "w") do io
        println(io, join(keys(first(rows)), ','))
        for row in rows
            println(io, join(values(row), ','))
        end
    end
end

# Change only the old feedback limiter and the recursive penalty, one at a time.
# 旧ゲイン制限と再帰版の罰則を個別に変え、同じ終端解で感度差を分解する。
function gain_check(directory, p, options)
    rows = NamedTuple[]
    for cap in (1e3, 1e30), σ in (1., 1e-10)
        st, _, a = solve_legacy(p; options..., backward = (; safe_guard_param = cap))
        st2, _, b = solve(p; options..., σ)
        @test st == st2 == :optimal
        δ = difference(a, b)
        @test δ.u_inf < 1e-9 && δ.xf_inf < 1e-10
        if cap == 1e30 && σ == 1e-10
            @test δ.beta_inf < 1e-9 && δ.gamma_inf < 1e-12
        end
        push!(rows, (; legacy_feedback_cap = cap, recursive_sigma = σ, δ...))
    end
    save_csv(directory, "lqr-gains.csv", rows)
end

function verify(directory)
    ispath(directory) && error("choose a new output directory")
    mkpath(directory)
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, " · ", Sys.CPU_NAME, " · BLAS ", BLAS.get_num_threads())
    rows, deltas, endpoints, attempts = NamedTuple[], NamedTuple[], NamedTuple[], NamedTuple[]
    for (name, p, Δ_ini, max_minor_iter, tol_feasible) in cases()
        initial = deepcopy((p.x0, p.u_all_guess, p.λ))
        options = (; is_silent = true, max_minor_iter, tol_feasible,
            trust_region = (; Δ_ini, Δ_min = 1e-12, Δ_max = 1e6, ϵ1 = .01,
                ϵ2 = name == "msjl4" ? .5 : .1, κ = .25, ϵ_svd = 1e-13, κ_easy = 1e-10,
                λ_max = 1e25, max_iter = 150, scaling_for_λ = 1., acceptance_rule = :symmetric))
        legacy = measure(() -> solve_legacy(p; options...))
        unit = (; u_scale = ones(p.nᵤ), sigma = 1., tol_stationarity = 1e-5)
        common = measure(() -> solve(p; options..., recursive = unit))
        function record(label, runs)
            measured = map(enumerate(runs)) do (i, run)
                m = metrics(p, run)
                push!(attempts, (; case = name, example = comparison_id(name), settings = label, sample = i, m...))
                m
            end
            # Point and gains from sample 1, resource measurements as medians.
            # 数値は試行1、時間とメモリは全3回の中央値。
            m = merge(first(measured), (; (k => median(getproperty(r, k) for r in measured)
                for k in (:time_ms, :allocated_bytes, :history_solution_bytes))...))
            run = first(runs)
            push!(rows, (; case = name, example = comparison_id(name), settings = label, Δ_ini, max_minor_iter, tol_feasible, m...))
            x = run.z.x_all[:, end]
            push!(endpoints, (; case = name, settings = label, m.method,
                (Symbol("x", i) => (i <= length(x) ? x[i] : NaN) for i in 1:7)...))
            println(comparison_id(name), " ", label, " ", m.method, " ", m.status, " ", m.iterations,
                    " J=", m.objective, " eq=", m.equality_inf, " KKT=", m.kkt)
            flush(stdout)
            return m
        end
        a, b = record(:matched, legacy), record(:matched, common)
        δ = difference(first(legacy).z, first(common).z)
        push!(deltas, (; case = name, objective_abs = abs(a.objective - b.objective),
            equality_abs = abs(a.equality_inf - b.equality_inf), δ...))
        name == "lqr" && gain_check(directory, p, options)
        if name in ("lqr", "bounded", "integrator", "msjl3")
            @test is_converged(a.status) && is_converged(b.status)
            @test a.objective ≈ b.objective atol = 1e-10
            @test max(a.equality_inf, b.equality_inf) <= tol_feasible
        elseif name == "msjl4"
            preset = measure(() -> solve(p; is_silent = true, tol_feasible, max_minor_iter))
            m = record(:preset, preset)
            @test is_converged(m.status) && m.equality_inf <= tol_feasible
        elseif startswith(name, "coast_")
            # Also report the default, even when zero-thrust curvature blocks termination.
            # ゼロ推力で曲率条件が成立しない場合も、既定設定を先に記録する。
            criteria = (; kkt_residual = 1e-7, primal_feasibility = 1e-10)
            record(:kkt, measure(() -> solve_legacy(p; options..., optimality = criteria)))
            audit = measure(() -> solve(p; options..., recursive = unit, optimality = criteria))
            m = record(:kkt, audit)
            @test is_converged(m.status) && m.kkt <= criteria.kkt_residual
            @test m.equality_inf <= criteria.primal_feasibility
            @test all(r -> is_converged(r.st), audit)
        else
            @test b.iterations == 1 && b.status == :max_iterations
        end
        @test (p.x0, p.u_all_guess, p.λ) == initial
    end
    save_csv(directory, "runs.csv", rows)
    save_csv(directory, "attempts.csv", attempts)
    save_csv(directory, "differences.csv", deltas)
    save_csv(directory, "endpoints.csv", endpoints)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "Matched HDDP model runs" begin
        verify(only(ARGS))
    end
end
