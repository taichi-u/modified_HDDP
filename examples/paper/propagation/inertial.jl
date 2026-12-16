# julia --project=. examples/paper/propagation/inertial.jl NEW_DIRECTORY
# Case 1 via the native seven-state map. Keep inertial commands constant between nodes.
# 例1は本体の7状態でも再最適化。局所基底を離散解の節点で固定し、区間内では回転させない。
include(joinpath(@__DIR__, "run.jl"))

function inertial_case()
    days, N, Tmax, _ = REV_CASES[1]
    dt = days * DAY * V / (L * N)
    seed = only(load_policy_from_toml(joinpath(DISCRETE_RUN, "case1-policy.toml")).phases).ref
    frames = Matrix{Float64}[]
    x = copy(EARTH)
    original = readlines(joinpath(DISCRETE_RUN, "case1.csv"))[2:end]
    for (k, q) in enumerate(eachcol(seed.u))
        push!(frames, rtn_frame(x))
        d = frames[k] * (q[4] * heading(q))
        @test Tmax * q[1] * d ≈ parse.(Float64, split(original[k], ',')[4:6]) atol = 1e-12
        x = equivalent_impulse(x, d, q[1], Tmax, dt; amplitude = q[1])
    end
    @test elements(x) ≈ seed.x[:, end] atol = 1e-12
    model = TwoBodyProblem(; lsf = L, tsf = L/V, msf = M, μ = MU, Δt = dt,
        max_thrust = Tmax*L/(1000*M*V^2), isp = 2000*V/L, g0 = G0, dm_eps = 0.,
        control_formulation = "magnitude_relaxed_direction", propagation = :continuous_thrust)
    command(q, k) = [q[1]; frames[k] * (q[4] * heading(q))]
    dynamics = TwoBodyMap(model, N; duration_s = days * DAY, command)
    phase = HDDPPhase(seed.u; initial = w -> EARTH, dynamics, seed.λ,
        phase_cost = (x, w, xn, wn) -> 1 - x[7],
        equalities = (x, w, xn, wn) -> elements(x)[1:3] - [1., 0., 0.],
        u_lower = [0., -Inf, -Inf, 0.], u_upper = [1., Inf, Inf, 1.], u_scale = [1., 1., 1., .01])
    return RecursiveHDDP(phase), command, frames
end

function inertial_switching(arc, model, command)
    # Collapse τ and d into vector thrust and flow for a coast-direction test.
    # 惰行時は混合微分から推力勾配を復元し、全方向の切替条件を調べる。
    days, N, _, _ = REV_CASES[1]
    F = TwoBodyMap(model, N; duration_s = days*DAY)
    terminal(x) = 1 - x[7] + dot(arc.λ, elements(x)[1:3] - [1., 0., 0.])
    p = ForwardDiff.gradient(terminal, arc.x[:, end])
    rows = NamedTuple[]
    for k in N:-1:1
        u = command(arc.u[:, k], k)
        τ, d = u[1], u[2:4]
        jet = HybridDifferentialDynamicProgramming.stage_transition(
            F, [arc.x[:, k]; u], 1:7, 8:7, k)
        grad = jet.D' * p
        g = iszero(τ) ? jet.D2[:, 8, 9:11]' * p : grad[9:11] / τ
        b = grad[8] - dot(g, d)
        p = grad[1:7]
        kind = iszero(τ) ? :coast : τ == 1 ? :full : :interior
        push!(rows, (; k, kind, direction = iszero(norm(g)) ? d : -normalize(g),
            switching = b - norm(g), alignment = iszero(τ) ? NaN : norm(g + norm(g)*d)))
    end
    return reverse(rows)
end

function restart_coasts(arc, problem, frames, audit)
    p = only(problem.phases)
    u = copy(arc.u)
    for r in audit
        if r.kind == :coast && r.switching < -TIGHT.kkt_residual
            n = frames[r.k]' * r.direction
            u[:, r.k] = [0., atan(n[1], n[2]), asin(clamp(n[3], -1., 1.)), 1.]
        end
    end
    return RecursiveHDDP(HDDPPhase(u; p.initial, arc.λ, p.dynamics, p.phase_cost,
        p.equalities, p.u_lower, p.u_upper, p.u_scale))
end

function save_inertial(out, z, command, frames)
    days, N, Tmax, _ = REV_CASES[1]
    arc = only(z.phases)
    data = HybridDifferentialDynamicProgramming.recursive_policy_data(z.policy)
    data["dynamics"] = Dict("propagation" => "continuous_thrust")
    data["control_frame"] = "frozen_discrete_rtn"
    data["basis_by_interval"] = vec.(frames)
    file = joinpath(out, "inertial1-policy.toml")
    open(f -> TOML.print(f, data; sorted = true), file, "w")
    @test only(load_policy_from_toml(file).phases).ref.u == arc.u
    open(joinpath(out, "inertial1.csv"), "w") do history
        for (k, q) in enumerate(eachcol(arc.u))
            τ, d = q[1], command(q, k)[2:4]
            F = Tmax * τ * d
            @test iszero(τ) || norm(d) ≈ 1.
            write_row(history, (; k, start_day = (k-1)*days/N, end_day = k*days/N,
                Fx_N = F[1], Fy_N = F[2], Fz_N = F[3], magnitude_N = norm(F),
                flow_equivalent_N = Tmax*τ, mass_out_kg = M*arc.x[7, k+1]))
        end
    end
end

function inertial_run(out)
    ispath(out) && error("choose a new output directory")
    mkpath(out)
    prob, command, frames = inertial_case()
    initial = elements(propagate_seed(prob))
    initial_da_km = (initial[1] - 1) * R_TARGET * L
    @test initial_da_km ≈ -4040375.591 atol = .05
    open(joinpath(out, "inertial.csv"), "w") do io
        # The fifth run limits radius growth. Repeat from the same paper controls.
        # 5回目は初回から拡大上限だけを変更。最初の4試行の停止点は使わない。
        for (radius, cap) in ((.01, .1), (.03, .1), (.003, .1), (.1, .1), (.01, .01))
            trial = prob
            for stage in 0:8
                st, t, z = solve(trial; σ = 1., Δ_ini = radius, Δ_max = cap, ϵ2 = .5, cutoff = 1e-12,
                    safeguards = true, max_minor_iter = stage == 0 ? 240 : 320,
                    optimality = TIGHT, record_policy = true)
                arc = only(z.phases)
                s = elements(arc.x[:, end])
                audit = inertial_switching(arc, only(trial.phases).dynamics.model, command)
                min_coast = minimum((r.switching for r in audit if r.kind == :coast); init = Inf)
                max_full = maximum((r.switching for r in audit if r.kind == :full); init = -Inf)
                interior = maximum((abs(r.switching) for r in audit if r.kind == :interior); init = 0.)
                alignment = maximum((r.alignment for r in audit if r.kind != :coast); init = 0.)
                verified = is_converged(st) && max(-min_coast, max_full, interior, alignment) <= TIGHT.kkt_residual
                row = (; case_id = 1, propagation = :continuous_thrust, frame = :inertial, radius, cap, stage,
                    initial_da_km, initial_kg = M * initial[4], mass_kg = M * s[4],
                    da_km = (s[1] - 1)*R_TARGET*L, eccentricity = norm(s[2:3]),
                    min_coast, max_full, interior, alignment, verified, summary_row(st,t,z)...)
                write_row(io, row)
                println((; radius, cap, stage, st, min_coast, verified, row.mass_kg, row.da_km))
                flush(stdout)
                verified && return save_inertial(out, z, command, frames)
                # A failed direct run changes the radius. Restarts keep finite controls and multipliers.
                # 極座標で一次収束しても全方向を確認。惰行中は推力ゼロのまま方向だけを再設定。
                stage == 0 && !is_converged(st) && break
                all(isfinite, arc.u) && all(isfinite, arc.λ) || error("invalid restart")
                trial = restart_coasts(arc, trial, frames, audit)
            end
        end
        error("no verified inertial solution")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    inertial_run(only(ARGS))
end
