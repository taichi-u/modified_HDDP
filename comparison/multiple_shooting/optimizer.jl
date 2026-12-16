# The local subproblem uses a scalar proximal term on scaled parameters
# and controls. Eliminate all control columns by projection, then solve a
# dual system whose dimension is the number of matching equations.
function ball_project!(z, D, s, radius)
    r = norm(s)
    z .= s
    if r <= radius
        for i in axes(D, 1)
            D[i, i] = 1.
        end
    else
        z .*= radius / r
        for j in axes(D, 2), i in axes(D, 1)
            D[i, j] = radius / r * ((i == j) - (s[i] / r) * (s[j] / r))
        end
    end
end

function control_blocks!(x, D, a, s)
    if a.model isa LinearModel
        # The scalar clamp is exact even when radius/r would round upward.
        lim = a.model.params.max_thrust
        x[1] = clamp(s[1], -lim, lim)
        D[1, 1] = abs(s[1]) <= lim
    elseif uses_throttle(a.model)
        project_thrust_cone!(x, D, s)
    else
        fill!(D, 0.)
        ball_project!(x, D, s, 1.)
    end
end

# Proximal subproblem for the smooth absolute-value stage cost. The exact
# curvature ranges from cu/sqrt(eps) to almost zero. A single gradient
# step size can then stall even after the boundary conditions are met.
function smooth_control(s, p, scale)
    r = abs(s)
    m = p.max_thrust
    a = p.cu * scale
    if r >= m + a * m / sqrt(m * m + p.eps)
        return copysign(m, s), 0.
    end
    lo, hi = 0., min(m, r)
    x = clamp(r - a, lo, hi)
    # The scalar first-order condition is strictly increasing. Keep a
    # bracket so a near-saturated iterate never leaves the control ball.
    for _ in 1:60
        h = sqrt(x * x + p.eps)
        d = 1 / (1 + a * p.eps / h^3)
        f = x + a * x / h - r
        step = f * d
        abs(step) <= (4 * eps()) * max(1., x) && return copysign(x, s), d
        if f > 0
            hi = x
        else
            lo = x
        end
        trial = x - step
        x = lo < trial < hi ? trial : (lo + hi) / 2
    end
    return copysign(x, s), 1 / (1 + a * p.eps / (x * x + p.eps)^1.5)
end

function shoot_project!(x, prob, layout, s, K = nothing, M = nothing, prox = nothing)
    # s, x (ny) — trial and projected decisions / 射影前後の決定変数（最適化座標）
    # D (nu × nu) — local projection derivative / 各区間の射影微分
    # The extra arguments request the small Schur matrix K DΠ K'.
    for j in eachindex(layout.lower)
        lo, hi = layout.lower[j], layout.upper[j]
        x[j] = clamp(s[j], lo, hi)
        if !isnothing(K) && lo <= s[j] <= hi
            row = view(K, :, j)
            BLAS.ger!(1., row, row, M)
        end
    end
    for (i, a) in enumerate(prob.phases)
        idx = layout.controls[i]
        isempty(idx) && continue
        nu = size(a.controls, 1)
        D = zeros(nu, nu)
        W = isnothing(K) ? nothing : Matrix{Float64}(undef, size(K, 1), nu)
        for j in first(idx):nu:last(idx)
            u = j:j + nu - 1
            if !isnothing(prox) && a.model isa DoubleIntegrator
                p = a.model.params
                x[j], D[1, 1] = smooth_control(s[j], p, prox.scale)
                prox.cost[] += p.cu * sqrt(x[j]^2 + p.eps)
            else
                control_blocks!(view(x, u), D, a, view(s, u))
            end
            if !isnothing(K)
                block = view(K, :, u)
                mul!(W, block, D)
                mul!(M, W, block', 1., 1.)
            end
        end
    end
    return x
end

function shooting_dual(prob, layout, dual_vars, v, K, b, scale = nothing)
    # K (m × ny), b (m) — scaled linear equalities / スケール済み線形等式 Kz = b
    # dual_vars (m) — multipliers for these rows / この m 行に対する双対変数
    s = v - K' * dual_vars
    M = zeros(length(dual_vars), length(dual_vars))
    prox = isnothing(scale) ? nothing : (; scale, cost = Ref(0.))
    z = shoot_project!(similar(s), prob, layout, s, K, M, prox)
    penalty = isnothing(prox) ? 0. : scale * prox.cost[]
    return dot(s, z) - dot(z, z) / 2 + dot(b, dual_vars) - penalty, z, K * z - b, M
end

function shoot_step(prob, layout, y, r, G, g, λ, weight, constraint_weights, active_rows)
    # y, δy (ny) — scaled decisions and step / スケール済みの決定変数と増分
    # r (nc), G = ∂r/∂y (nc × ny) — equality residuals and Jacobian / 等式残差とヤコビ行列
    # g (ny) — objective gradient in y / y に関する目的関数の勾配
    # λ, μ (nc) — current and trial multipliers / 現在と試行点の乗数（目的関数の単位 / 各残差の単位）
    # weight — proximal curvature / 近接項の曲率
    # constraint_weights (nc) — inverse row scales / 各等式のスケーリング係数
    # active_rows — rows with nonzero sensitivity / 感度がゼロでない等式の行番号
    v = y - g / weight
    # Treat the nonlinear control cost exactly inside the dual. Remove
    # only those gradient entries already accounted for by that cost.
    prox_scale = nothing
    for (i, a) in enumerate(prob.phases)
        a.model isa DoubleIntegrator && !isempty(layout.controls[i]) || continue
        prox_scale = inv(weight)
        idx = layout.controls[i]
        @views v[idx] .= y[idx]
    end
    μ = zeros(length(r))
    if isempty(active_rows)
        prox = isnothing(prox_scale) ? nothing : (; scale = prox_scale, cost = Ref(0.))
        trial = shoot_project!(similar(v), prob, layout, v, nothing, nothing, prox)
    else
        dual = let scale = prox_scale
            (u, d, K, b) -> shooting_dual(prob, layout, u, d, K, b, scale)
        end
        A, e, scale = G[active_rows, :], r[active_rows], constraint_weights[active_rows]
        trial, w, err = project_terminal(v, A, y, e, λ[active_rows] ./ weight, dual; extended = true, scale)
        μ[active_rows] .= weight .* w
        # When a full correction is incompatible with the control bounds,
        # seek a partial feasibility step without the objective gradient.
        if err > 1e-7
            best = norm((e + A * (trial - y)) .* scale)
            feasible_dual = (u, d, K, b) -> shooting_dual(prob, layout, u, d, K, b)
            for ratio in (1., .5, .25, .125, .0625)
                d, w, err = project_terminal(y, A, y, ratio * e, zeros(length(active_rows)),
                                            feasible_dual; extended = true, scale)
                loss = norm((e + A * (d - y)) .* scale)
                if loss < best
                    best, trial = loss, d
                    μ[active_rows] .= weight .* w
                end
                err < 1e-7 && break
            end
        end
    end
    return trial - y, μ
end

function stationarity(prob, layout, y, G, g, λ)
    # g + G′λ (ny) — Lagrangian gradient in y / 決定変数に関するラグランジアンの勾配
    # A projected KKT residual independent of the current trial step length.
    s = y - (g + G' * λ)
    return norm(y - shoot_project!(similar(s), prob, layout, s), Inf)
end

function local_feedback!(prob, layout, traj, iter)
    # J (nx × (nx + nu) × N) — transition Jacobians in model units / モデル単位の遷移微分
    # W (nx × nc) — sensitivity of the terminal gradient to λ / 終端勾配の乗数感度
    nx = size(traj.nodes, 1)
    for (i, a) in enumerate(prob.phases)
        phase_traj = traj.phases[i]
        nu, n = size(phase_traj.u_all)
        fixed = isempty(layout.controls[i])
        J = Array{Float64}(undef, nx, nx + nu, fixed ? 0 : n)
        !fixed && linearize!(J, a, phase_traj, traj.durations_s[i])
        W = zeros(nx, length(traj.λ))
        for j in 1:nx
            W[j, (i - 1) * nx + j] = 1.
        end
        g = W * traj.λ
        if a.model isa TwoBodyProblem
            g[7] -= propagation_sign(a) * a.model.params.cmf * a.model.params.msf
        end
        phase_traj.policy = linearized_policy(phase_traj, J, g, Matrix{Float64}(I, nx, nx), W, iter,
                a.direction, uses_throttle(a.model); fixed) do Qx, Qu, Qxx, Quu, k
            if a.model isa LinearModel
                d, h = linear_cost_terms(a.model, phase_traj.u_all[1, k])
                Qu[1] += d
                Quu[1, 1] += h
            end
        end
    end
end

function shoot_trial(prob, layout, y)
    try
        traj = shooting_rollout(prob, layout, y)
        isfinite(traj.cost) && all(isfinite, traj.residual) && return traj
    catch e
        e isa Dynamics.PropagationError || e isa DomainError || rethrow()
    end
    return nothing
end

"""
    solve_shooting(prob::MultiPhaseProblem; max_minor_iter=200, tol_feasible=1e-9,
          tol_optimal=1e-8, record_policy=true, is_silent=false,
          initial_multipliers=nothing, initial_weight=1.0)

Joint multiple shooting with a projected, regularized equality step, an L1
merit test and backtracking. Residuals are in each phase's model units and
the units of user equalities. Stationarity uses a projected gradient in
the scaled decision variables. The objective and residual are evaluated
on the returned trajectories, including on failure. An optional multiplier
vector follows the order of the matching residuals, then the callback rows.
"""
function solve_shooting(prob::MultiPhaseProblem; max_minor_iter::Integer = 200, tol_feasible = 1e-9,
               tol_optimal = 1e-8, record_policy::Bool = true, is_silent = false,
               initial_weight = 1.0, initial_multipliers = nothing)
    # y (ny) — scaled parameters followed by free controls / スケール済み静的変数、続いて自由な制御
    # traj.residual (nc) — matching rows in model units, then user equalities in callback units
    # 接続残差はモデル単位、追加等式はコールバックの単位。両者を合わせて nc 行。
    # G (nc × ny), g (ny) — constraint Jacobian and objective gradient / 制約ヤコビ行列と目的関数勾配
    # λ, μ (nc) — current and trial equality multipliers / 現在と試行点の等式乗数
    # δy (ny) — full step in y units / 決定変数と同じ単位の全増分
    # step_fraction ∈ [0, 1] — applied fraction / 適用率（無次元）
    !(max_minor_iter isa Bool) && max_minor_iter >= 0 &&
        all(x -> x isa Real && !(x isa Bool) && 0 < Float64(x) < Inf,
            (initial_weight, tol_feasible, tol_optimal)) || throw(ArgumentError("invalid solver settings"))
    layout = ShootingLayout(prob)
    y = copy(layout.y0)
    trace = MVHistory()
    traj = shooting_rollout(prob, layout, y)
    λ = traj.λ
    if !isnothing(initial_multipliers)
        initial_multipliers isa AbstractVector && length(initial_multipliers) == length(λ) &&
            all(v -> v isa Real && !(v isa Bool) && isfinite(Float64(v)), initial_multipliers) ||
            throw(ArgumentError("expected one finite multiplier per equality"))
        λ .= initial_multipliers
        for phase_traj in traj.phases
            phase_traj.λ .= λ
        end
    end
    status = :max_minor_iter
    weight = Float64(initial_weight)
    iter = 0
    linear = first(prob.phases).model isa LinearModel
    smooth = any(a -> a.model isa DoubleIntegrator && a.optimize_controls, prob.phases)
    decrease = smooth ? .25 : .75
    use_secant = (linear && !smooth) || all(isempty, layout.controls)
    old_y = old_g = nothing
    if !isfinite(traj.cost) || !all(isfinite, traj.residual)
        return :nonfinite_model, trace, traj
    end
    while iter < max_minor_iter
        iter += 1
        G, g = shooting_derivatives(prob, layout, y, traj)
        if !all(isfinite, G) || !all(isfinite, g)
            status = :nonfinite_model
            break
        end
        if use_secant && !isnothing(old_y)
            # Secant curvature of the reduced objective, exact for an isotropic
            # quadratic. Avoid increasing the step indefinitely near a minimum.
            step = y - old_y
            curvature = dot(g - old_g, step) / max(eps()^2, dot(step, step))
            if isfinite(curvature) && curvature > 0
                weight = clamp(curvature, 0.2 * weight, 5 * weight)
            end
        end
        use_secant && ((old_y, old_g) = (y, g))
        # A matching row can be stationary at an apsis. Dividing its ODE
        # roundoff by a vanishing derivative swamps the other equations.
        # Use the same weights for the projection, restoration and merit.
        # The floor limits amplified roundoff to O(eps()^(2/3)). Only
        # rows with zero sensitivity are omitted from the local step.
        # 感度ゼロの行も収束判定には残す。微小な感度による積分誤差の増幅を抑える。
        row_norm = norm.(eachrow(G))
        active_rows = findall(!iszero, row_norm)
        constraint_weights = 1 ./ max.(cbrt(eps()), row_norm)
        accepted = false
        gap = Inf
        step_fraction = 0.
        # Increase the proximal weight if the tangent subproblem or the
        # nonlinear merit test rejects the first proposed step.
        for retry in 0:5
            δy, μ = shoot_step(
                prob, layout, y, traj.residual,
                G, g, λ, weight, constraint_weights, active_rows
            )
            gap = stationarity(prob, layout, y, G, g, μ)
            residual_norm = norm(traj.residual, Inf)
            is_converged = residual_norm <= tol_feasible && gap <= tol_optimal
            if is_converged
                status = :solved
                λ = μ
                break
            end
            norm(δy, Inf) <= (16 * eps()) * max(1., norm(y, Inf)) && break
            penalty = max(1., 1.25 * norm(μ ./ constraint_weights, Inf))
            weighted_violation = norm(constraint_weights .* traj.residual, 1)
            linear_violation = norm(constraint_weights .* (traj.residual + G * δy), 1)
            slope = dot(g, δy) + penalty * (linear_violation - weighted_violation)
            step_fraction = 1.
            for backtrack in 0:28
                trial_y = y + step_fraction * δy
                # Guard the last ulp in y + step_fraction * δy at a bound.
                trial_y = shoot_project!(similar(trial_y), prob, layout, trial_y)
                traj_new = shoot_trial(prob, layout, trial_y)
                if !isnothing(traj_new)
                    trial_violation = norm(constraint_weights .* traj_new.residual, 1)
                    change = traj_new.cost - traj.cost + penalty * (trial_violation - weighted_violation)
                    noise = linear ? (2 * eps()) * max(1., abs(traj.cost)) :
                        (128 * eps()) * max(1., abs(traj.cost), penalty * max(1., weighted_violation))
                    # Once both points are feasible, compare Lagrangians
                    # to keep ODE roundoff out of the L1 merit test.
                    feasible = max(residual_norm, norm(traj_new.residual, Inf)) <= tol_feasible
                    lagrange = traj_new.cost - traj.cost + dot(μ, traj_new.residual - traj.residual)
                    if (feasible && lagrange <= noise) || change <= min(0., (0.01 * step_fraction) * slope) + noise ||
                       (residual_norm > tol_feasible && trial_violation <= 0.25 * weighted_violation)
                        y, traj, λ = trial_y, traj_new, μ
                        accepted = true
                        weight = clamp(weight * (step_fraction == 1 ? decrease : min(4., .8 / step_fraction)), 1e-7, 1e12)
                        break
                    end
                end
                step_fraction /= 2
            end
            accepted && break
            weight = min(10 * weight, 1e12)
        end
        push!(trace, :update, iter, accepted)
        push!(trace, :cost, iter, traj.cost)
        push!(trace, :phase_constraint, iter, norm(traj.residual, Inf))
        push!(trace, :stationarity_gap, iter, gap)
        push!(trace, :step_fraction, iter, accepted ? step_fraction : 0.)
        if !is_silent
            @printf("Shooting %4d  J=%+.10e  |r|∞=%.3e  gap(before)=%.3e  step=%.3e\n",
                    iter, traj.cost, norm(traj.residual, Inf), gap, accepted ? step_fraction : 0.)
        end
        status == :solved && break
        if !accepted
            status = :no_progress
            break
        end
    end
    traj.λ .= λ
    for phase_traj in traj.phases
        phase_traj.λ .= λ
    end
    if iter > 0 && record_policy && status != :nonfinite_model
        local_feedback!(prob, layout, traj, iter)
    end
    return status, trace, traj
end

# Physical outputs use the optimized durations, not the nominal model Δt.
function thrust_history(a::ShootingPhase{<:TwoBodyProblem}, traj::MultiPhaseTrajectory, i::Integer)
    p = a.model.params
    phase_traj = traj.phases[i]
    m = TwoBodyProblem(; p..., Δt = traj.durations_s[i] / (size(phase_traj.u_all, 2) * p.tsf))
    return thrust_history(m, phase_traj)
end
