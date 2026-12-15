# In native coordinates dF/dd vanishes at zero throttle. Use the equivalent
# convex set C = {(τ,w) : ‖w‖ ≤ τ ≤ 1}, w = τd, *only* for the search step.
# Propagation, results and MSJL restarts retain [τ,d]. Each projection also
# returns a member of the generalized Jacobian for the multiplier iteration.
function project_thrust_cone!(w, D, s)
    # s, w (4) — input and projection in (τ, τd) / 無次元の射影前後の指令
    # D (4 × 4) — generalized projection Jacobian / 射影の一般化ヤコビ行列
    t, v = s[1], view(s, 2:4)
    r = norm(v)
    fill!(D, 0.)
    if r <= min(t, 1)
        w[1] = min(1, t)
        D[1, 1] = t <= 1
        for i in 2:4
            w[i] = s[i]
            D[i, i] = 1
        end
    else
        a = clamp((r + t) / 2, 0, 1)
        if iszero(a)
            fill!(w, 0.)
            return w, D
        end
        w[1] = a
        D[1, 1] = a < 1 ? .5 : 0.
        for i in 2:4
            d = s[i] / r
            w[i] = a * d
            D[i, 1] = D[1, i] = D[1, 1] * d
            for j in 2:4
                product = d * (s[j] / r)
                D[i, j] = D[1, 1] * product + (a / r) * ((i == j) - product)
            end
        end
    end
    return w, D
end

project_thrust_cone(s) = project_thrust_cone!(zeros(4), zeros(4, 4), s)

# Minimize ½‖z-v‖² over C at each stage subject to Kz=b (linearized terminal
# equalities). The negative dual has gradient b-Kz and Hessian K DΠ_C K'.
# Reuse the local derivative and products instead of allocating per stage.
function thrust_dual(y, v, K, b)
    s = v - K' * y
    z = similar(s)
    M = zeros(length(y), length(y))
    D = zeros(4, 4)
    work = Matrix{Float64}(undef, length(y), 4)
    block = similar(M)
    for k in 1:4:length(s)
        j = k:k + 3
        project_thrust_cone!(view(z, j), D, view(s, j))
        B = view(K, :, j)
        mul!(work, B, D)
        mul!(block, work, B')
        M .+= block
    end
    return dot(s, z) - dot(z, z) / 2 + dot(b, y), z, K * z - b, M
end

function project_terminal(v, G, z0, r, λ0, dual = thrust_dual; extended = false,
                          scale = 1 ./ max.(eps(), norm.(eachrow(G))))
    # G (m × n), r (m) — linearized equalities / 線形化制約 G(z − z0) + r = 0
    # scale (m) — inverse row scales / 制約行ごとの重み。戻り値の乗数は元の尺度。
    K = scale .* G
    b = K * z0 - scale .* r
    y = λ0 ./ scale
    obj, z, e, M = dual(y, v, K, b)
    # Far from the target the tangent constraints may be infeasible. Keep
    # the best scaled residual and bound the work on this local model.
    best = (error = norm(e), z = z, y = y, iter = 0)
    limit = max(extended ? 1e5 : 100, 4 * norm(y) + 2 * norm(v))
    for i in 1:(extended ? 130 : 80)
        norm(e, Inf) < 1e-13 && break
        damping = clamp(0.001 * norm(e), 1e-11, 0.02)
        step = (Symmetric(M) + damping * I) \ e
        step ./= max(1, norm(step) / max(extended ? 1000. : 50., 2 * norm(v)))
        a = 1.0
        while a > 1e-12
            h, zn, en, N = dual(y + a * step, v, K, b)
            if h <= obj - 0.01a * dot(step, e) + max(1e-14, 1e-13 * abs(obj))
                obj, z, e, M = h, zn, en, N
                y += a * step
                norm(e) < best.error && (best = (error = norm(e), z = z, y = y, iter = i))
                break
            end
            a /= 2
        end
        (a <= 1e-12 || i > best.iter + (extended ? 30 : 12) || norm(y) > limit) && break
    end
    return best.z, best.y .* scale, best.error
end

# A projected sweep needs only ∂x_next/∂(x,τ,w). Integrate these first
# variations directly. Differentiating w = τd and dividing by τ would be
# undefined at a coast. The full native Hessian stays available to HDDP.
function thrust_tangent!(dy, y, p, t)
    r, v, m = view(y, 1:3), view(y, 4:6), y[7]
    R = norm(r)
    gravity = -p.μ / R^3
    T = p.max_thrust
    u = p.command
    a = T / m
    dm = -T / (p.g0 * p.isp)
    time_scale = 1.0
    if p.sundman
        h = cross(r, v)
        H = norm(h)
        time_scale = R^2 / H
        dr = 2r / H - (time_scale / H^2) * cross(v, h)
        dv = -(time_scale / H^2) * cross(h, r)
    end
    @inbounds for i in 1:3
        dy[i] = time_scale * v[i]
        dy[3 + i] = time_scale * (gravity * r[i] + a * u[1] * u[1 + i])
    end
    dy[7] = time_scale * dm * u[1]
    @inbounds for j in 1:11
        k = 7j
        # δr, δv and δm form one column of the STM/command sensitivity.
        rd = 0.0
        ηd = 0.0
        for i in 1:3
            rd += r[i] * y[k + i]
            if p.sundman
                ηd += dr[i] * y[k + i] + dv[i] * y[k + 3 + i]
            end
        end
        ηd /= time_scale
        c = -3gravity * rd / R^2
        for i in 1:3
            dy[k + i] = time_scale * y[k + 3 + i] + ηd * dy[i]
            δa = gravity * y[k + i] + c * r[i] - a * u[1] * u[1 + i] * y[k + 7] / m
            dy[k + 3 + i] = time_scale * (δa + (j == i + 8 ? a : 0.0)) + ηd * dy[3 + i]
        end
        dy[k + 7] = (j == 8 ? time_scale * dm : 0.0) + ηd * dy[7]
    end
    return nothing
end

function thrust_jacobian(model, x, q, step = independent_step(model))
    # x (7) — scaled position, velocity and mass / 無次元の位置・速度・質量
    # J (7 × 11) — derivative in (x, τ, τd) / 探索座標の微分。直交座標では 7 × 10 に変換。
    # step — signed model time or angle [rad] / 符号付きの無次元時間または角度 [rad]
    p = model.params
    sundman = !(model isa TwoBodyProblem)
    # Cartesian dynamics embed in (τ,w) with unit thrust, τ=√(u'u+ε)
    # and w=u. The chain rule below includes the derivative of mass loss.
    native = uses_throttle(model)
    h = native ? q[1] : sqrt(dot(q, q) + p.dm_eps)
    command = native ? q : [h; q ./ h]
    params = (; p.μ, p.isp, max_thrust = native ? p.max_thrust : 1.0,
               g0 = p.g0 / (p.lsf / p.tsf^2), sundman, command)
    span = (0.0, step)
    y = [x; vec(Matrix{Float64}(I, 7, 11))]
    problem = Dynamics.ODEProblem(thrust_tangent!, y, span, params)
    sol = Dynamics.solve_to_endpoint(problem; reltol = 1e-11, abstol = 1e-12,
                                     save_everystep = false, save_start = false)
    J = reshape(sol.u[end][8:end], 7, 11)
    native && return J
    return hcat(J[:, 1:7], J[:, 9:11] + J[:, 8] * (q / h)')
end

# Back-propagate all terminal rows and the objective in one sweep. For the
# three low-thrust models the running cost depends only on the state.
function thrust_linearization!(model, traj, diffs)
    x, q, p = traj.x_all, traj.u_all, traj.p
    J = diffs.J
    Threads.@threads for k in axes(q, 2)
        J[:, :, k] = thrust_jacobian(model, x[:, k], q[:, k])
    end
    xf = x[:, end]
    phase_constraint_func_diff(model, xf, p, diffs.dψ)
    terminal_cost_diff(model, xf, p, diffs.dϕ, diffs.dψ)
    return J
end

function thrust_adjoint(model, traj, diffs)
    x, q = traj.x_all, traj.u_all
    J = thrust_linearization!(model, traj, diffs)
    R = vcat(diffs.dψ.dx, diffs.dϕ.dx')
    G = Matrix{Float64}(undef, size(R, 1), length(q))
    temp = similar(R)
    for k in reverse(axes(q, 2))
        mul!(view(G, :, 4k - 3:4k), R, view(J, :, 8:11, k))
        mul!(temp, R, view(J, :, 1:7, k))
        R, temp = temp, R
        if model isa DestinySpiral
            add_barrier_gradient!(view(R, size(R, 1), 1:3), model.params, view(x, :, k))
        end
    end
    return G[1:end - 1, :], G[end, :]
end

function native_step!(u, z, previous)
    m = reshape(z, 4, :)
    for k in axes(m, 2)
        t = clamp(m[1, k], 0, 1)
        u[1, k] = t
        w = view(m, 2:4, k)
        # Retain the direction at a coast for an exact native restart.
        if iszero(t)
            @views u[2:4, k] .= previous[2:4, k]
        else
            @views u[2:4, k] .= w ./ max(t, norm(w))
        end
    end
    return u
end

# First-order stationarity, independent of the step size. This is
# max_{s in C} ∇L⋅(z-s), since min_C (aτ+b'w) = min(0, a-‖b‖).
function thrust_gap(z, gradient)
    return sum(enumerate(eachcol(reshape(gradient, 4, :)))) do (k, g)
        max(0.0, dot(g, view(z, 4k - 3:4k)) + max(0, norm(view(g, 2:4)) - g[1]))
    end
end

# A projected, first-order alternative to the local quadratic backward pass.
# Warm start the small dual (one unknown per terminal equality), then check
# the actual nonlinear rollout with an L1 merit function and backtracking.
function solve_throttle(prob, traj, traj_new, costs, next_costs, trace, options, record_policy = true)
    # q (4 × N) — native [τ, d] / 伝播・保存用の無次元スロットルと方向
    # z0, δz (4N) — stacked [τ, τd] and step / 探索座標での基準値と増分（無次元）
    # G (nc × 4N), g (4N) — terminal Jacobian and cost gradient / 終端制約ヤコビ行列と目的関数勾配
    # λ (nc) — terminal multipliers / 終端乗数（目的関数の単位 / 残差の単位）
    # step_fraction, penalty — step fraction and L1 weight / ステップの適用率と残差の重み
    diffs = (; J = Array{Float64}(undef, 7, 11, prob.n_stage),
             dϕ = Diffϕx(7), dψ = Diffψx(prob.n_λ, 7))
    trust = options.trust_region
    radius = trust.Δ_ini
    0 < trust.Δ_min <= radius <= trust.Δ_max < Inf ||
        throw(ArgumentError("invalid trust region bounds for projected thrust"))
    # The normalized per-stage fuel gradient decreases with grid length.
    # Allow a proportionally larger inverse proximal penalty on long arcs.
    max_weight = max(200, prob.n_stage)
    weight = 1.0
    total(c) = sum(c.l_cost_all) + c.ϕ_cost
    # Near the radius limit a growing multiplier can mask an unbounded
    # radial penalty. With nonnegative weights and nonincreasing mass,
    # J ≥ Σℓ - cmf*m0. Reject a runaway barrier when even its lower bound
    # exceeds the initial cost. Only DestinySpiral has this running cost.
    weights = prob.model.params
    barrier_limit = if prob.model isa DestinySpiral && weights.cmf >= 0 && all(>=(0), weights.cxf)
        max(sum(costs.l_cost_all), total(costs) + weights.cmf * prob.x0[7])
    else
        Inf
    end
    for iter in 1:options.max_minor_iter
        q = traj.u_all
        z0 = vec(vcat(q[1:1, :], q[2:4, :] .* q[1:1, :]))
        r = costs.ψ_constr
        finite = all(isfinite, r) && isfinite(total(costs))
        if finite
            G, g = thrust_adjoint(prob.model, traj, diffs)
            finite = all(isfinite, G) && all(isfinite, g)
        end
        if !finite
            push!(trace, :update, iter, false)
            push!(trace, :cost, iter, total(costs))
            push!(trace, :phase_constraint, iter, norm(r, Inf))
            return :nonfinite_model, trace, traj
        end
        # Normalize the proximal term so changing force units does not
        # determine the first throttle step. Drop a failed dual warm start.
        scale = max(eps(), norm(g, Inf)) / weight
        z, y, err = project_terminal(z0 - g / scale, G, z0, r, traj.λ / scale)
        if err > 1e-6 && (weight > 1 || !iszero(traj.λ))
            weight = 1.0
            scale = max(eps(), norm(g, Inf))
            z, y, err = project_terminal(z0 - g / scale, G, z0, r, zeros(length(r)))
        end
        λ = scale * y
        gap = thrust_gap(z0, g + G' * λ)
        δz = z - z0
        pred = dot(δz, g)
        is_converged = norm(r, Inf) < options.tol_feasible && gap < options.tol_optimal &&
            err < 1e-8 && controls_feasible(prob.model, q, options.tol_feasible)
        actual = NaN
        accepted_fraction = 0.0
        updated = false
        if is_converged
            traj.λ .= λ
        else
            penalty = max(eps(), 1.2 * norm(λ, Inf))
            largest = maximum(norm, eachcol(reshape(δz, 4, :)))
            step_fraction = min(1.0, radius / max(eps(), largest))
            while step_fraction >= min(1.0, trust.Δ_min)
                native_step!(traj_new.u_all, z0 + step_fraction * δz, q)
                try
                    forward_sweep_propagate(prob, traj, nothing, radius, traj_new, next_costs, options)
                catch ex
                    ex isa Dynamics.PropagationError || rethrow()
                    step_fraction /= 2
                    continue
                end
                actual = total(next_costs) - total(costs)
                rn = next_costs.ψ_constr
                merit = actual + penalty * (norm(rn, 1) - norm(r, 1))
                # Permit numerical noise in the merit only near feasibility.
                small = max(norm(r, Inf), norm(rn, Inf)) < options.tol_feasible
                barrier_ok = isinf(barrier_limit) || sum(next_costs.l_cost_all) <= barrier_limit + options.tol_optimal
                if barrier_ok && isfinite(merit) && (merit <= (0.01 * step_fraction) * (pred - penalty * norm(r, 1)) + 1e-14 ||
                    (small && actual <= (2 * penalty) * options.tol_feasible) || norm(rn) < 0.5 * norm(r))
                    push!(trace, :state_step, iter, norm(traj_new.x_all - traj.x_all))
                    traj_new.λ .= err > 1e-6 ? 0.0 : λ
                    traj, traj_new = traj_new, traj
                    costs, next_costs = next_costs, costs
                    updated = true
                    accepted_fraction = step_fraction
                    # Reduce proximal regularization after a full step.
                    weight = err > 1e-6 ? 1.0 : clamp(weight * (step_fraction == 1 ? 2.0 : 0.75), 1, max_weight)
                    break
                end
                step_fraction /= 2
            end
        end
        residual = norm(costs.ψ_constr, Inf)
        push!(trace, :update, iter, updated)
        push!(trace, :cost, iter, total(costs))
        push!(trace, :phase_constraint, iter, residual)
        push!(trace, :dj_exp, iter, updated ? accepted_fraction * pred : pred)
        push!(trace, :step_fraction, iter, accepted_fraction)
        push!(trace, :dj_act, iter, actual)
        push!(trace, :trust_region_Δ, iter, radius)
        push!(trace, :stationarity_gap, iter, gap)
        if !options.is_silent
            @printf("Projected step %4d    J=%+.9e    |ψ|∞=%.3e    gap=%.3e\n",
                    iter, total(costs), residual, gap)
        end
        if record_policy && (is_converged || !updated || iter == options.max_minor_iter)
            # J belongs to the previous reference when the last trial was accepted.
            updated && thrust_linearization!(prob.model, traj, diffs)
            E = diffs.dψ.dx
            g = diffs.dϕ.dx + E' * traj.λ
            H = 2 * E' * Diagonal(prob.model.params.cxf) * E
            if all(isfinite, g) && all(isfinite, H) && all(isfinite, diffs.J) && all(>=(0), prob.model.params.cxf)
                traj.policy = linearized_policy(traj, diffs.J, g, H, E', iter, :forward, true) do Qx, Qu, Qxx, Quu, k
                    if prob.model isa DestinySpiral
                        add_barrier_gradient!(view(Qx, 1:3), prob.model.params, view(traj.x_all, :, k))
                    end
                end
            end
        end
        is_converged && return :solved, trace, traj
        updated || return :trust_region_failed, trace, traj
        radius = min(trust.Δ_max, 2 * radius)
    end
    return :max_minor_iter, trace, traj
end
