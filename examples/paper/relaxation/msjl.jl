# One-hour MSJL benchmark. Change a temporary copy of auxdata only.
# 1時間のMSJL例。元の設定と初期推定は変更しない。
using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Test

function msjl_inputs(dm_eps, native)
    dir = normpath(joinpath(@__DIR__, "..", "..", "..", "examples", "missions", "two_arc_rendezvous"))
    tag = native ? "-native" : ""
    config = TOML.parsefile(joinpath(dir, "config$(tag)001.toml"))
    config["auxdata"]["dm_eps"] = dm_eps
    return mktempdir() do tmp
        file = joinpath(tmp, "config.toml")
        open(io -> TOML.print(io, config), file, "w")
        load_msjl_case(file, joinpath(dir, "iniguess001.toml"), joinpath(dir, "hddp$(tag)001.toml"))
    end
end

function replay_msjl(c, F)
    # F [N], replay the delivered Cartesian forces with zero leakage and no STM.
    # 実推力3成分をマスリークなしで再伝播する。制御は再最適化しない。
    D = HybridDifferentialDynamicProgramming.Dynamics
    p = c.problem.model.params
    x = copy(c.problem.x0)
    for force in eachcol(F)
        tb = D.TwoBodyPropagator([x; force / c.force], (0., p.Δt); μ = p.μ,
            g0 = p.g0 / (p.lsf / p.tsf^2), isp = p.isp, eps_mass_leak = 0., need_stm = false)
        x = D.propagate(tb; save_everystep = false, save_start = false)[2][1:7, end]
    end
    return x
end

function msjl_trial(dm_eps, native, relaxed; radius = nothing, band = .5, seed = nothing)
    c = msjl_inputs(dm_eps, native)
    if !isnothing(seed)
        # Copy into fresh inputs only / 新たに読み込んだ問題にのみ制御と乗数を引き継ぐ。
        c.problem.u_all_guess .= seed.u_all
        c.problem.λ .= seed.λ
    end
    p = c.problem.model.params
    changes = if relaxed && native
        (; tol_optimal = 1e-8, tol_feasible = 1e-9)
    elseif relaxed
        (; tol_optimal = 1e-8, tol_feasible = 1e-6, trust_region = (; Δ_ini = .3, ϵ2 = .5))
    else
        (;)
    end
    opts = merge(c.options, changes)
    if native && !isnothing(radius)
        trust_region = merge(opts.trust_region, (; Δ_ini = radius, ϵ2 = band))
        opts = merge(opts, (; trust_region))
    end
    st, t, z = solve(c.problem; opts...)
    h = thrust_history(c.problem.model, z)
    x = replay_msjl(c, h.components_N)
    mf = z.x_all[7, end] * p.msf
    r = z.x_all[1:6, end] - p.xf_target
    r0 = x[1:6] - p.xf_target
    physical_use = dot(diff(h.elapsed_s), h.magnitude_N) / (1000 * p.g0 * p.isp * p.tsf)
    @test maximum(h.magnitude_N) <= c.tmax + 1e-10
    @test abs(sum(h.mass_used_kg) - sum(h.predicted_mass_used_kg)) < 1e-9
    @test abs(x[7] * p.msf + physical_use - c.problem.x0[7] * p.msf) < 1e-9
    @test x[7] * p.msf >= mf - 1e-9
    @test p.dm_eps == (native ? 0. : dm_eps)
    @test norm(r, Inf) ≈ last(t, :phase_constraint)[2] atol = 1e-14
    if is_converged(st)
        @test norm(r, Inf) < opts.tol_feasible
        @test abs(last(t, :dj_exp)[2]) < get(opts, :tol_optimal, 1e-10)
    end
    return z, (; inputs = native ? 4 : 3, relaxed, dm_eps = p.dm_eps,
            radius = get(get(opts, :trust_region, (;)), :Δ_ini, .1),
            band = get(get(opts, :trust_region, (;)), :ϵ2, .1),
            tol_optimal = get(opts, :tol_optimal, 1e-10), tol_feasible = opts.tol_feasible,
            status = st, z.termination_reason, z.failure_reason, z.quality, z.second_order,
            checks = length(values(t, :update)), accepted = count(values(t, :update)),
            model_inf = norm(r, Inf), replay_inf = norm(r0, Inf), model_kg = mf,
            replay_kg = x[7] * p.msf, excess_g = (x[7] * p.msf - mf) * 1000,
            replay_position_m = 1000 * norm(r0[1:3]) * p.lsf,
            replay_speed_m_s = 1000 * norm(r0[4:6]) * p.lsf / p.tsf)
end

function save_msjl_trial(dir, tag, z)
    path = joinpath(dir, "$tag-policy.toml")
    save_policy_to_toml(z, path)
    saved = load_policy_from_toml(path)
    @test saved.method == :hddp
    @test saved.u_ref == z.u_all
    @test saved.α_all == z.policy.α_all
    @test saved.β_all == z.policy.β_all
    @test saved.γ_all == z.policy.γ_all
end

function recheck_msjl(dir)
    file = joinpath(dir, "msjl-recheck.csv")
    ispath(file) && error("existing file: $file")
    open(file, "w") do io
        for (tag, ε, native) in (("msjl3", 1e-6, false), ("msjl4", 0., true))
            start, row = msjl_trial(ε, native, true; radius = .4, band = .5)
            @test is_converged(row.status)
            save_msjl_trial(dir, tag * "-relaxed", start)
            # Compare warm and cold starts at identical final tolerances.
            # 仕上げ時の許容値を揃え、緩和解と元の初期推定からの計算を比べる。
            stages = native ? (:relaxed, :original, :baseline, :wide_restart, :wide_cold) :
                              (:relaxed, :original, :baseline)
            for stage in stages
                if stage == :relaxed
                    result, current = start, row
                else
                    seed = stage in (:original, :wide_restart) ? start : nothing
                    radius = stage in (:wide_restart, :wide_cold) ? .4 : nothing
                    result, current = msjl_trial(native ? 0. : 1e-7, native, false; seed, radius)
                    if is_converged(current.status)
                        save_msjl_trial(dir, "$tag-$stage", result)
                    end
                end
                record = (; stage, current...)
                position(io) == 0 && println(io, join(keys(record), ','))
                println(io, join(values(record), ','))
                println(record)
            end
        end
    end
end

function run_msjl(dir)
    file = joinpath(dir, "msjl.csv")
    ispath(file) && error("existing file: $file")
    mkpath(dir)
    @testset "MSJL, mass smoothing and physical replay" begin
        open(file, "w") do io
            settings = [(ε, relaxed, relaxed ? .5 : nothing, .7) for ε in (1e-7, 1e-6, 1e-5, 1e-8, 0.) for relaxed in (false, true)]
            append!(settings, [(0., true, Δ, b) for (Δ, b) in ((.2, .5), (.25, .5), (.3, .5), (.4, .5), (.5, .5), (.3, .7))])
            for (dm_eps, relaxed, radius, band) in settings
                _, row = msjl_trial(dm_eps, iszero(dm_eps), relaxed; radius, band)
                position(io) == 0 && println(io, join(keys(row), ','))
                println(io, join(values(row), ','))
                flush(io)
                println(row)
                flush(stdout)
            end
        end
        recheck_msjl(dir)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    run_msjl(only(ARGS))
end
