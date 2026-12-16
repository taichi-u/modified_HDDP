# Local two-phase continuation of the stored MSJL transfer. Run from the repo root.
# 保存済みの MSJL 解を摂動し、二相 HDDP で再収束させる局所比較。
module TheoryTransfer
using HybridDifferentialDynamicProgramming, LinearAlgebra, TOML, Test

const H = HybridDifferentialDynamicProgramming
const reference = normpath(joinpath(@__DIR__, "..", "2026-12-12-phases", "results", "transfer"))
const config = normpath(joinpath(@__DIR__, "..", "..", "..", "examples", "missions", "phases", "config.toml"))

# This reader is specific to the two stored MSJL arcs. Only data crosses over.
# 保存済みの二弧の入力から境界と指令を取り出す。参照ソルバーの読み込みは不要。
function read_reference(stored)
    cfg = TOML.parsefile(config)
    phases = TOML.parsefile(joinpath(reference, "iniguess.toml"))["phase"]
    durations_s = stored["diagnostics"]["durations_s"]
    epoch_s = stored["diagnostics"]["epochs_s"]
    states = hcat(phases[1]["state_node"], stored["node"][2]["state"], phases[2]["state_node"])
    arcs = map(1:2) do i
        key = i == 1 ? "fwd" : "back"
        ph = phases[i]
        n = H.msjl_grid(ph, "tau_" * key)
        @test n == 20 && abs(ph["tof_" * key]) ≈ durations_s[i]
        info = H.msjl_model(cfg, cfg["phase"][i], stored, durations_s[i], n, zeros(6))
        u, _ = H.msjl_thrust(ph, n, info.tmax; native = true, key = "control_" * key)
        controls = i == 1 ? u : reverse(u; dims = 2)
        (; info.model, info.scale, controls)
    end
    @test arcs[1].scale == arcs[2].scale == [fill(1e8, 3); fill(100., 3); 1.]
    return (; arcs, states, durations_s, epoch_s)
end

function transfer_problem(b, λms; offset = 5e-4)
    a1, a2 = b.arcs
    x0, xm, xf = eachcol(b.states ./ a1.scale)
    mass_scale = [ones(6); 1000.]
    # Recover terminal multipliers for chronological propagation.
    # 後半を順伝播に統一し、接続点の乗数を到着点に移す。質量は自由終端。
    # λ₁ is scaled by the residual units / 接続残差の質量成分を 1000 kg で規格化。
    J = Matrix{Float64}(I, 7, 7)
    x = copy(xm)
    for k in 1:20
        dt = b.durations_s[2] / (20 * a2.model.params.tsf)
        u = a2.controls[:, k]
        prop = H.make_propagator(a2.model, [x; u], true, dt)
        _, _, Φ, _ = H.Dynamics.propagate(prop; save_everystep = false, save_start = false)
        J = Φ[1:7, 1:7, end] * J
        x = H.low_thrust_step(a2.model, x, u, dt)
    end
    λ1 = λms[1:7] .* mass_scale
    λ2 = J[1:6, 1:6]' \ λms[1:6]
    function make(i, a)
        m = a.model
        N = size(a.controls, 2)
        τ = a.controls[1, :]
        u = zeros(3, N)
        lo, hi = fill(-Inf, 3, N), fill(Inf, 3, N)
        lo[1, :] .= 0.
        hi[1, :] .= 1.
        # Two tangent coordinates per unit direction, fixed coasts / 単位方向の局所座標と固定惰行
        frame = Matrix{Float64}[]
        for k in eachindex(τ)
            if iszero(τ[k])
                lo[:, k] .= hi[:, k] .= 0.
                push!(frame, Matrix{Float64}(I, 3, 3))
            else
                d = normalize(a.controls[2:4, k])
                push!(frame, [d nullspace(d')])
                u[:, k] = [τ[k] == 1 ? 1. : τ[k] + offset, offset, -offset]
            end
        end
        command(v, k) = [v[1]; normalize(frame[k] * [one(v[1]); v[2:3]])]
        F = TwoBodyMap(m, N; duration_s = b.durations_s[i], command)
        w = i == 1 ? Float64[] : xm + offset .* [1., -1., .1, .1, -.1, .01, 100.]
        λ = i == 1 ? λ1 : λ2
        return HDDPPhase(u; w, λ, initial = w -> i == 1 ? x0 : w, dynamics = F,
            phase_cost = (x, w, xn, wn) -> m.params.cmf * ((i == 1 ? x0[7] : w[7]) - x[7]),
            equalities = (x, w, xn, wn) -> i == 1 ? (x - xn) ./ mass_scale : x[1:6] - xf[1:6],
            w_lower = i == 1 ? Float64[] : [fill(-Inf, 6); 100.],
            w_upper = i == 1 ? Float64[] : [fill(Inf, 6); 1100.],
            u_lower = lo, u_upper = hi, w_scale = i == 1 ? Float64[] : mass_scale,
            λ_scale = fill(100., length(λ)))
    end
    return RecursiveHDDP(make(1, a1), make(2, a2))
end

function histories(out, prob, sol, b)
    # t [s] from launch, F [N], nodal states [km, km/s, kg].
    # 打ち上げからの経過秒、推力、物理単位の節点状態。接続点は前相出口を CSV に残す。
    commands = [reduce(hcat, [a.dynamics.command(z.u[:, k], k) for k in axes(z.u, 2)])
                for (a, z) in zip(prob.phases, sol.phases)]
    state = [a.scale .* z.x for (a, z) in zip(b.arcs, sol.phases)]
    x = [state[1] state[2][:, 2:end]]
    times = [0.; cumsum(repeat(b.durations_s ./ 20; inner = 20))]
    open(joinpath(out, "states.csv"), "w") do io
        println(io, "elapsed_s,x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s,mass_kg")
        for k in axes(x, 2)
            println(io, join([times[k]; x[:, k]], ','))
        end
    end
    u = hcat(commands...)
    force = .5 .* u[1:1, :] .* u[2:4, :]
    open(joinpath(out, "thrust.csv"), "w") do io
        println(io, "start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,flow_equivalent_N,mass_used_kg,predicted_mass_used_kg")
        for k in axes(u, 2)
            i, j = fldmod1(k, 20)
            used = state[i][7, j] - state[i][7, j + 1]
            predicted = .5 * u[1, k] * (times[k + 1] - times[k]) / (9.8 * 2000)
            @test abs(used - predicted) < 1e-9
            @test norm(force[:, k]) ≈ .5u[1, k] atol = 1e-13
            println(io, join([times[k]; times[k + 1]; force[:, k]; norm(force[:, k]);
                              .5u[1, k]; used; predicted], ','))
        end
    end
    @test count(iszero, u[1, :]) == 17
    @test maximum(u[1, :]) <= 1.
    return state, commands
end

function run(out)
    ispath(out) && error("choose a new directory")
    mkpath(out)
    file = joinpath(reference, "hddp-result.toml")
    stored = TOML.parsefile(file)
    b = read_reference(stored)
    prob = transfer_problem(b, stored["lagrange_multiplier"])
    policy_file = joinpath(out, "hddp-policy.toml")
    st, trace, z = solve(prob; σ = 1000., Δ_ini = 10., ϵ2 = .5, tol_feasible = 1e-10, policy_file)
    @show st length(trace) z.cost z.f
    @test is_converged(st)
    @test z.method == :recursive_hddp
    @test first(trace).f > 1e-3
    @test z.f < 1e-10
    @test norm((z.phases[1].x[1:3, end] - z.phases[2].x[1:3, 1]) * 1e8) < .002
    @test norm(z.phases[2].x[1:3, end] * 1e8 - b.states[1:3, end]) < .002
    @test last(trace).curvature > 0
    @test count(row -> row.accepted, trace) >= 2
    @test z.cost ≈ stored["diagnostics"]["objective"] atol = 1e-6
    @test last(z.phases).x[7, end] ≈ b.states[7, end] atol = 1e-5
    state, commands = histories(out, prob, z, b)
    policy = load_policy_from_toml(policy_file)
    replay = replay_policy(prob, policy)
    @test replay.f < 1e-9
    @test replay.cost ≈ z.cost atol = 1e-6
    # Independent replay with the ordinary physical-time propagator, including reverse time.
    # 標準の状態伝播で再検算。第 2 相は出力された到着状態から逆時間で戻す。
    errors = Float64[]
    for (i, a) in enumerate(b.arcs)
        sign = i == 1 ? 1 : -1
        N = size(commands[i], 2)
        dt = sign * b.durations_s[i] / (N * a.model.params.tsf)
        x = state[i][:, i == 1 ? 1 : N + 1] ./ a.scale
        for k in (i == 1 ? (1:N) : (N:-1:1))
            x = H.low_thrust_step(a.model, x, commands[i][:, k], dt)
            push!(errors, norm(x - state[i][:, i == 1 ? k + 1 : k] ./ a.scale, Inf))
        end
    end
    @test maximum(errors) < 1e-8
    summary = Dict("format" => "hddp-recursive-result-v1", "method" => string(z.method),
        "status" => string(st), "initialization" => "perturbed_shooting_solution",
        "fixed_coasts" => 17, "offset" => .0005, "epoch_s" => b.epoch_s, "duration_s" => b.durations_s,
        "objective" => z.cost, "reference_cost" => stored["diagnostics"]["objective"],
        "mass_final_kg" => state[2][7, end], "reference_mass_kg" => b.states[7, end],
        "f" => z.f, "residual" => z.residual, "max_replay_error_model_units" => maximum(errors),
        "match_physical" => state[1][:, end] - state[2][:, 1],
        "arrival_physical" => state[2][1:6, end] - b.states[1:6, end],
        "history" => [Dict(string(k) => (v isa Symbol ? string(v) : v)
                           for (k, v) in pairs(row)) for row in trace],
        "phase" => [Dict("states_physical" => vec(state[i]), "native_control" => vec(commands[i]),
            "local_control" => vec(p.u), "w" => p.w, "lambda" => p.λ,
            "direction" => "forward", "intervals" => 20) for (i, p) in enumerate(z.phases)])
    open(io -> TOML.print(io, summary; sorted = true), joinpath(out, "hddp-result.toml"), "w")
    return summary
end
end

using Test
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("pass one new output directory")
    TheoryTransfer.BLAS.set_num_threads(1)
    @testset "Perturbed MSJL transfer" begin
        TheoryTransfer.run(only(ARGS))
    end
end
