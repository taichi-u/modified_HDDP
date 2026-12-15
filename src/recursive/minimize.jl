# Eqs. (30)–(46). Work in scaled step coordinates t = Dδu, S = inv(D).
# t は無次元の増分。S の対角成分はモデル単位で与える。
struct SweepFailure <: Exception
    reason::Symbol
end

function box_rows(z, lower, upper, n, g, G)
    # h + Rδy + Bδu ≤ 0, last block is the decision / 末尾が最適化変数
    m = length(z)
    bounds = [lower - z; z - upper]
    finite = findall(isfinite, bounds)
    E = Matrix{Float64}(I, m, m)
    return [g; bounds[finite]], [G[:, 1:n]; zeros(length(finite), n)],
           [G[:, n + 1:end]; [-E; E][finite, :]]
end

function solve_active(H, cross, gradient, B, R, h, Δ, cutoff)
    # Solve Eq. (42) for the intercept and all feedback columns together.
    # 式 (42) の定数項・全感度列を同時に解く。Z は有効制約の零空間。
    Z = isempty(B) ? Matrix{Float64}(I, size(H)...) : nullspace(B)
    size(Z, 2) == size(H, 1) - size(B, 1) || throw(SweepFailure(:dependent_constraints))
    inverse = pinv(B)
    # Eq. (39) on the tangent plane / 接平面での打ち切り逆行列
    K = reduced_inverse(H, Z, cutoff)
    normal_map = inverse - K * H * inverse
    normal = -normal_map * h
    normal .*= Δ / max(Δ, norm(normal))  # Eq. (46)
    A = -K * gradient + normal
    feedback = -K * cross - normal_map * R
    ν = -inverse' * ([gradient cross] + H * [A feedback])
    return A, feedback, ν, Z
end

function reduced_inverse(H, Z, cutoff)
    isempty(Z) && return zeros(size(H))
    d, U = eigen(Symmetric(Z' * H * Z))
    T = Z * U
    return T * Diagonal(map(v -> v > cutoff ? inv(v) : 0., d)) * T'
end

function eliminate(Q, z, scale, Δ, options; maximize = false, lower = fill(-Inf, length(z)),
                   upper = fill(Inf, length(z)), g = Float64[], G = zeros(0, length(Q.g)))
    # δz = A + Kδy, Q in [y; z]. For λ reverse the sign before TRQP.
    # δz は消去する変数の増分。乗数 λ は符号反転で最大化する。
    m = length(z)
    n = length(Q.g) - m
    m == 0 && return (; V = Q, A = Float64[], K = zeros(0, n), curvature = Inf, stationarity = 0.)
    # Coincident bounds are fixed coordinates. Eliminate them before the QP.
    # 上下限が一致する成分を除き、固定した方向のゼロ曲率を判定から外す。
    free = findall(lower .< upper)
    if length(free) < m
        keep = [1:n; n .+ free]
        reduced = Expansion(Q.c, Q.g[keep], Q.H[keep, keep])
        step = eliminate(reduced, z[free], scale[free], Δ, options; maximize,
                         lower = lower[free], upper = upper[free], g, G = G[:, keep])
        A, K = zeros(m), zeros(m, n)
        A[free], K[free, :] = step.A, step.K
        return merge(step, (; A, K))
    end
    S = Diagonal(scale)
    sign = maximize ? -1. : 1.
    iz = n + 1:n + m
    H = sign * S * Q.H[iz, iz] * S
    gradient = sign * S * Q.g[iz]
    cross = sign * S * Q.H[iz, 1:n]
    shifted, status, A = trustregion_quadprog(H, gradient, Δ, options)
    status == :optimal || throw(SweepFailure(status))
    h, R, B = box_rows(z, lower, upper, n, g, G)
    B = B * S
    Z = Matrix{Float64}(I, m, m)
    K = -reduced_inverse(shifted, Z, options.cutoff) * cross
    active = Int[]
    ν = zeros(0, n + 1)
    # Add the worst violated row, then drop any row with a negative dual.
    # 最大違反行を加え、符号条件を満たさない不等式を有効集合から外す。
    for pass in 1:4 * (length(h) + 1)
        violation = h + B * A
        violation[active] .= -Inf
        if maximum(violation; init = -Inf) > options.active_tol
            push!(active, argmax(violation))
        elseif minimum(view(ν, :, 1); init = Inf) < -options.active_tol
            deleteat!(active, argmin(view(ν, :, 1)))
        else
            # Test the ORIGINAL reduced Hessian, not the trust-region shift.
            # 正則化前の縮約曲率と基準点の停留性・相補性を調べる。
            curvature = isempty(Z) ? Inf : eigmin(Symmetric(Z' * H * Z))
            dual = ν[:, 1]
            stationarity = max(norm(gradient + B[active, :]' * dual, Inf),
                               norm(h[active] .* dual, Inf))
            A, K = S * A, S * K
            return (; V = substitute(Q, A, K), A, K, curvature, stationarity)
        end
        A, K, ν, Z = solve_active(shifted, cross, gradient, B[active, :], R[active, :],
                                  h[active], Δ, options.cutoff)
    end
    throw(SweepFailure(:active_set_failed))
end

function recursive_sweep(phases, points, jets, Δ, options)
    # V(x,w,λ) at the current exit / 現在の出口における価値関数の二次近似
    V = jets.terminal
    laws = Vector{PhaseLaw}(undef, length(phases))
    curvature, stationarity = Inf, 0.
    for i in reverse(eachindex(phases))
        p, z = phases[i], points[i]
        nx, nw, nl = nxwl(z, carried(points, i))
        nu, N = size(z.u)
        α, β = zeros(nu, N), zeros(nu, nx, N)
        C, γ = zeros(nu, nw, N), zeros(nu, nl, N)
        for k in reverse(phase_order(p))
            stage = jets.stages[i][k]
            Q = compose(stage.cost, stage.transition, V)
            control = eliminate(Q, z.u[:, k], p.u_scale, Δ, options;
                                lower = p.u_lower[:, k], upper = p.u_upper[:, k], stage.g, stage.G)
            α[:, k] = control.A
            β[:, :, k] = control.K[:, 1:nx]
            C[:, :, k] = control.K[:, nx + 1:nx + nw]
            γ[:, :, k] = control.K[:, nx + nw + 1:end]
            V = control.V
            curvature = min(curvature, control.curvature)
            stationarity = max(stationarity, control.stationarity)
        end

        # Boundary saddle point: maximize λ₊, then minimize w₊, then pass V to i−1.
        # 境界の鞍点。λ₊ を最大化し、次に w₊ を最小化して前相へ伝播する。
        boundary = jets.boundaries[i]
        Q = compose(boundary.L, boundary.F, V)
        dual = eliminate(Q, z.λ, p.λ_scale, Δ, options; maximize = true)
        static = eliminate(dual.V, z.w, p.w_scale, Δ, options; lower = p.w_lower, upper = p.w_upper)
        V = static.V
        curvature = min(curvature, dual.curvature, static.curvature)
        stationarity = max(stationarity, dual.stationarity, static.stationarity)

        nxp, nwp, nlp = i == 1 ? (0, 0, 0) : nxwl(points[i - 1], carried(points, i - 1))
        Cλ = dual.K[:, end - length(z.w) + 1:end]
        if i > 1
            # Extract only w₁ from previous variables. For i=2 it is w₋ itself.
            # 前相変数から初相の静的変数だけを取り出す。
            last_w = nxp + nwp
            Cλ = [Cλ dual.K[:, last_w - length(points[1].w) + 1:last_w]]
        end
        laws[i] = PhaseLaw(α, β, C, γ, dual.A, Cλ, static.A,
                           static.K[:, 1:nxp], static.K[:, nxp + 1:nxp + nwp],
                           static.K[:, end - nlp + 1:end], z, p.direction)
    end
    return (; laws, ER = V.c, curvature, stationarity)
end
