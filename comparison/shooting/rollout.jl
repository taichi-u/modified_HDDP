using ForwardDiff

# Use signed independent steps only during propagation. Output columns and
# signed controls keep their ordinary chronological order in both directions.
propagation_sign(a) = a.direction == :forward ? 1 : -1
intervals(a) = axes(a.controls, 2)
march(a) = a.direction == :forward ? intervals(a) : reverse(intervals(a))
entrance(a, i) = a.direction == :forward ? i : i + 1
exit_node(a, i) = a.direction == :forward ? i + 1 : i
final_node(a) = a.direction == :forward ? size(a.controls, 2) + 1 : 1

function phase_controls(a, y, scale)
    isempty(y) && return copy(a.controls)
    uses_throttle(a.model) && return native_step!(similar(a.controls), y, a.controls)
    return reshape(scale .* y, size(a.controls))
end

function transition(a::ShootingPhase{<:LinearModel}, x, u, duration)
    p = a.model.params
    offset = vec(p.b_mat) * u[1]
    return a.direction == :forward ? p.a_mat * x + offset : p.a_mat \ (x - offset)
end

function phase_step(a, duration_s)
    return propagation_sign(a) * duration_s / (a.model.params.tsf * size(a.controls, 2))
end

function transition(a::ShootingPhase{<:TwoBodyProblem}, x, u, duration)
    return low_thrust_step(a.model, x, u, phase_step(a, duration))
end

function stage_total(a::ShootingPhase{<:LinearModel}, x, u)
    return sum(stage_cost_func(a.model, x, u, NaN, Float64[]))
end
function stage_total(a::ShootingPhase{<:TwoBodyProblem}, x, u)
    # Physical fuel is always initial minus final mass, even when integrating
    # from the right endpoint. It does not reward creating a heavier anchor.
    p = a.model.params
    return p.cmf * p.msf * (x[7, 1] - x[7, end])
end

function shooting_rollout(prob, layout, y)
    # y (ny) — scaled parameters and controls / スケール済みパラメータと制御
    # x (nx × (N + 1)), u (nu × N) — model units, chronological / モデル単位、物理時刻順
    # b.states — physical two-body nodes [km, km/s, kg] / 二体問題の物理節点。時刻は秒。
    # r — propagated minus target, then extra equalities / 伝播値 − 目標値、続いて追加等式
    b = boundaries(prob, y)
    terms = boundary_terms(prob, b)
    m = length(prob.phases)
    nx = size(prob.nodes, 1)
    r = Vector{Float64}(undef, nx * m + length(terms) - 1)
    r[nx * m + 1:end] .= terms[2:end]
    cost = Float64(terms[1])
    phases = Trajectory[]
    p = Float64[values(b.p)...]
    for (i, a) in enumerate(prob.phases)
        scale = state_units(a.model)
        x = Matrix{Float64}(undef, nx, size(a.controls, 2) + 1)
        u = phase_controls(a, view(y, layout.controls[i]), layout.scales[i])
        x[:, entrance(a, first(march(a)))] .= b.states[:, entrance(a, i)] ./ scale
        if a.model isa TwoBodyProblem && iszero(norm(b.states[1:3, entrance(a, i)]))
            throw(DomainError(i, "cannot propagate from the gravity center"))
        end
        for k in march(a)
            x[:, exit_node(a, k)] .= transition(a, view(x, :, entrance(a, k)), view(u, :, k), b.durations_s[i])
        end
        r[(i - 1) * nx + 1:i * nx] .= x[:, final_node(a)] .- b.states[:, exit_node(a, i)] ./ scale
        cost += stage_total(a, x, u)
        push!(phases, Trajectory(x, u, zeros(length(r)), copy(p)))
    end
    return MultiPhaseTrajectory(phases, p, b.p, b.states, b.epoch_s, b.durations_s,
                                zeros(length(r)), r, cost)
end

function linearize!(J, a::ShootingPhase{<:LinearModel}, traj, duration)
    p = a.model.params
    A = a.direction == :forward ? p.a_mat : inv(float.(p.a_mat))
    B = a.direction == :forward ? vec(p.b_mat) : -A * vec(p.b_mat)
    J[:, 1:2, :] .= A
    J[:, 3, :] .= B
    return J
end

function linearize!(J, a::ShootingPhase{<:TwoBodyProblem}, traj, duration)
    step = phase_step(a, duration)
    Threads.@threads for k in intervals(a)
        J[:, :, k] = thrust_jacobian(a.model, traj.x_all[:, entrance(a, k)], traj.u_all[:, k], step)
    end
    return J
end

# Autonomous endpoint sensitivity: ∂ϕ(±T/N,x,u)/∂T = ±f(x_end,u)/N.
function time_sensitivity(a, traj, k)
    # ∂x_exit/∂T (7) — model state per second of arc duration / 弧の飛行時間 1 秒あたりのモデル状態変化
    p = a.model.params
    augmented_state = [view(traj.x_all, :, exit_node(a, k)); view(traj.u_all, :, k)]
    state_rate = similar(augmented_state)
    args = (; p.μ, p.max_thrust, p.isp, p.control_formulation, eps_mass_leak = p.dm_eps,
            g0 = p.g0 / (p.lsf / p.tsf^2))
    Dynamics.eom_tbp!(state_rate, augmented_state, args, 0.)
    return state_rate[1:7] .* phase_step(a, 1.)
end

function linear_cost_terms(m::LinearModel, u)
    p = m.params
    m isa LQR && return 2p.cu * u, 2p.cu
    h = sqrt(u^2 + p.eps)
    return p.cu * u / h, p.cu * p.eps / h^3
end

# Scatter only the local rows into the global Jacobian. Each arc has one
# input state and one target. The shared parameter index couples both arcs.
function add_node!(B, prob, i, D)
    for j in axes(prob.nodes, 1)
        slot = prob.nodes[j, i]
        slot isa StaticParameter || continue
        @views B[:, prob.index[slot.name]] .+= slot.scale .* D[:, j]
    end
end

function shooting_derivatives(prob, layout, y, traj)
    # G = ∂r/∂y (nc × ny), g = ∇cost (ny) — derivatives in scaled coordinates / 最適化座標での微分
    # Jₖ = [fx fu] (nx × (nx + nu)) — one-step Jacobian / 1区間の遷移微分
    # R (nx × nx) — remaining transition to the propagated endpoint / 伝播終点までの遷移行列
    # S — physical to model units / 物理量からモデル単位への変換
    nx, m = size(prob.nodes, 1), length(prob.phases)
    np = length(prob.parameters)
    G = zeros(length(traj.residual), length(y))
    g = zeros(length(y))
    if np > 0
        C = ForwardDiff.jacobian(d -> boundary_terms(prob, boundaries(prob, d)), y[1:np])
        g[1:np] .= C[1, :]
        G[nx * m + 1:end, 1:np] .= C[2:end, :]
    end
    for (i, a) in enumerate(prob.phases)
        rows = (i - 1) * nx + 1:i * nx
        X = view(G, rows, 1:np)
        uidx = layout.controls[i]
        phase_traj = traj.phases[i]
        nu, n = size(phase_traj.u_all)
        J = linearize!(Array{Float64}(undef, nx, nx + nu, n), a, phase_traj, traj.durations_s[i])
        units = state_units(a.model)
        S = Diagonal(1 ./ units)
        add_node!(X, prob, exit_node(a, i), -S)
        R = Matrix{Float64}(I, nx, nx)
        workspace = similar(R)
        duration_s = a.duration_s
        for k in reverse(march(a))
            if !isempty(uidx)
                j = first(uidx) + (k - 1) * nu
                U = view(G, rows, j:j + nu - 1)
                mul!(U, R, view(J, :, nx + 1:nx + nu, k))
                U .*= layout.scales[i]
                if a.model isa LinearModel
                    g[j] = first(linear_cost_terms(a.model, phase_traj.u_all[1, k])) * layout.scales[i]
                end
            end
            if duration_s isa StaticParameter
                @views X[:, prob.index[duration_s.name]] .+= (R * time_sensitivity(a, phase_traj, k)) .* duration_s.scale
            end
            mul!(workspace, R, view(J, :, 1:nx, k))
            R, workspace = workspace, R
        end
        add_node!(X, prob, entrance(a, i), R * S)
        if a.model isa TwoBodyProblem
            # Add the fuel gradient from the final propagated mass. The
            # equality row also subtracts a target. Undo that term and add
            # the anchor derivative so free boundary masses have correct signs.
            w = propagation_sign(a) * a.model.params.cmf
            @views g .-= (w * units[7]) .* G[last(rows), :]
            for (node, sign) in ((entrance(a, i), 1.), (exit_node(a, i), -1.))
                slot = prob.nodes[7, node]
                slot isa StaticParameter && (g[prob.index[slot.name]] += sign * w * slot.scale)
            end
        end
    end
    return G, g
end
