# A scalar increment c + g'δz + δz'Hδz/2. c is ER, never the nominal cost.
# スカラー増分の二次近似。定数項 c は基準費用を含まない予測変化量。
struct Expansion
    c::Float64
    g::Vector{Float64}
    H::Matrix{Float64}
end

# D (m × n), D2 (r × n × n) — store only the first r nonlinear output Hessians.
# 離散写像の二次微分は先頭 r 出力だけ保存する。後続の恒等写像は曲率ゼロ。
struct TransitionJet
    D::Matrix{Float64}
    D2::Array{Float64, 3}
end

function scalar_jet(f, z)
    return Expansion(0., ForwardDiff.gradient(f, z), ForwardDiff.hessian(f, z))
end

function transition_jet(f, z)
    D = ForwardDiff.jacobian(f, z)
    D2 = ForwardDiff.jacobian(y -> ForwardDiff.jacobian(f, y), z)
    return TransitionJet(D, reshape(D2, size(D)..., length(z)))
end

function compose(L, F, V)
    # Eqs. (22)–(24), (29). Include the curvature of F or Γ weighted by Vx.
    # 遷移 F または初期写像 Γ の二次微分と価値勾配の縮約を含める。
    D = F.D
    H = L.H + D' * V.H * D
    for j in axes(F.D2, 1)
        @views H .+= V.g[j] .* F.D2[j, :, :]
    end
    return Expansion(L.c + V.c, L.g + D' * V.g, Matrix(Symmetric(H)))
end

function substitute(Q, A, K)
    # Eqs. (47), (51), (54). δz = [δy; A + Kδy]. Use the unshifted Q.
    # 元の二次形式にアフィン則を代入する。信頼領域用のシフトは含めない。
    n = size(K, 2)
    a = [zeros(n); A]
    T = [Matrix{Float64}(I, n, n); K]
    Ha = Q.H * a
    return Expansion(Q.c + dot(a, Q.g + Ha / 2), T' * (Q.g + Ha), Matrix(Symmetric(T' * Q.H * T)))
end

struct StageJet
    cost::Expansion
    transition::TransitionJet
    g::Vector{Float64}
    G::Matrix{Float64}
end

function stage_transition(dynamics, q, ix, iw, k)
    local_map(y) = dynamics(y[ix], y[length(ix) + length(iw) + 1:end], y[iw], k)
    return transition_jet(local_map, q)
end

function stage_jet(p, z, r, k)
    # q = [x; w; w₁ (if carried); λ; u] in model units / モデル単位の局所変数
    x, u = z.x[:, inlet(p, k)], z.u[:, k]
    q = [x; z.w; r; z.λ; u]
    ix = 1:length(x)
    iw = length(x) .+ (1:length(z.w))
    iu = length(q) - length(u) + 1:length(q)
    args(y) = (y[ix], y[iu], y[iw], k)
    passthrough = length(x) + 1:length(q) - length(u)
    # Only differentiate the nonlinear rows in [F; w; w₁; λ].
    # 恒等写像の行は解析的に補い、F の入力から不要な乗数と初相変数を除く。
    inputs = [ix; iw; iu]
    jet = stage_transition(p.dynamics, q[inputs], ix, iw, k)
    D = zeros(length(q) - length(u), length(q))
    D2 = zeros(length(x), length(q), length(q))
    D[ix, inputs] = jet.D
    D[passthrough, passthrough] = I(length(passthrough))
    D2[ix, inputs, inputs] = jet.D2
    constraints(y) = p.inequalities(args(y)...)
    g = constraints(q)
    G = isempty(g) ? zeros(0, length(q)) : ForwardDiff.jacobian(constraints, q)
    return StageJet(scalar_jet(y -> p.stage_cost(args(y)...), q), TransitionJet(D, D2), g, G)
end

function expand_trajectory(phases, points, σ, cyclic_boundary = :coupled)
    # Cache local derivatives on rejection (Step 5 → 2) / 棄却時は局所微分を再利用
    carry = cyclic_boundary == :coupled
    stages = [[stage_jet(p, points[i], carry ? carried(points, i) : Float64[], k) for k in axes(p.u, 2)]
              for (i, p) in enumerate(phases)]
    boundaries = [boundary_jet(phases, points, i, σ, carry) for i in eachindex(phases)]
    terminal = terminal_jet(phases, points, σ)
    if !carry && length(points) > 1 && !isempty(points[1].w)
        terminal, edge = split_cycle(terminal, points)
        return (; stages, boundaries, terminal, edge, carry)
    end
    return (; stages, boundaries, terminal, edge = nothing, carry)
end
