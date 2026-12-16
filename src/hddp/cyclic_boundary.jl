# Part 1, p. 33, footnote f. Only the closing link uses lagged data.
# y = [x_M,end; w_M; λ_M], a = w₁. Closing cost derivatives in model units.
# 前回の採択点で得た初相の偏微分と境界則を最終相だけで使う。
struct ClosingEdge
    ga::Vector{Float64}
    Haa::Matrix{Float64}
    Hay::Matrix{Float64}
end

function split_cycle(full, points)
    z = last(points)
    n = size(z.x, 1) + length(z.w)
    a = n .+ (1:length(points[1].w))
    y = [1:n; last(a) + 1:length(full.g)]
    terminal = Expansion(0., full.g[y], full.H[y, y])
    edge = ClosingEdge(full.g[a], full.H[a, a], full.H[a, y])
    return terminal, edge
end

# The direct derivatives w.r.t. a belong at the first entrance, exactly once.
# 終端費用の a に関する直接項を初相入口に一度だけ加える。
function add_closing_terms!(Q, edge)
    isnothing(edge) && return Q
    a = 1:length(edge.ga)
    Q.g[a] .+= edge.ga
    Q.H[a, a] .+= edge.Haa
    return Q
end

function cycle_feedback(edge, first_value, p, z, Δ, options)
    isnothing(edge) && return nothing
    iszero(edge.Hay) && return nothing
    # Append the independent last exit as the preceding boundary in Eq. (53).
    # 式 (53) の直前境界に最終相出口を置き、初相の上下限も反映する。
    n = size(edge.Hay, 2)
    Q = Expansion(0., [zeros(n); first_value.g],
                  [zeros(n, n) edge.Hay'; edge.Hay first_value.H])
    step = eliminate(Q, z.w, p.w_scale, Δ, options; lower = p.w_lower, upper = p.w_upper)
    # Eq. (54). Keep only the contribution to the next terminal derivatives.
    # 式 (54) のうち次回の終端に必要な項のみ保持する。ER は毎回ゼロから開始。
    return (; Hay = edge.Hay, Haa = first_value.H, K = step.K)
end

function cycle_curvature(previous)
    # Recenter the previous affine response at the accepted nominal. The previous
    # intercept has already been applied. Use the present nominal first derivative.
    # 採択済みの定数項を再度加算しない。新しい基準点で前回の応答行列を用いる。
    K, Hay = previous.K, previous.Hay
    return K' * previous.Haa * K + Hay' * K + K' * Hay
end

function close_cycle(terminal, previous)
    isnothing(previous) && return terminal
    return Expansion(0., terminal.g, Matrix(Symmetric(terminal.H + cycle_curvature(previous))))
end

# Eq. (55) requires the change of the actual quadratic model, without any
# lagged closure terms. Run the affine policy on the linearized trajectory.
# 循環の予測変化には初相と末相の交差項を一度だけ含める。
function cycle_prediction(phases, laws, jets, previous, ER)
    δprev = Float64[]
    δy = Float64[]
    for (i, p) in enumerate(phases)
        law = laws[i]
        d = i == 1 ? law.Aw : law.Aw + [law.Bw law.Cw law.Dw] * δprev
        δλ = law.Aλ + law.Cλ * d
        b = jets.boundaries[i]
        q = [δprev; d; δλ]
        δy = b.F.D * q
        for k in phase_order(p)
            stage = jets.stages[i][k]
            δu = law.α[:, k] + [law.β[:, :, k] law.C[:, :, k] law.γ[:, :, k]] * δy
            q = [δy; δu]
            δy = stage.transition.D * q
        end
        δprev = δy
    end
    # Preserve the nonlinear curvature already summed in (47),(51),(54).
    # 伝播の二次微分は後退計算で加算済み。境界の混合項だけを差し替える。
    if !isnothing(previous)
        ER -= dot(δy, cycle_curvature(previous) * δy) / 2
    end
    return ER + dot(first(laws).Aw, jets.edge.Hay * δy)
end
