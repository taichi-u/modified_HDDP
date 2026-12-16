function augmented(p, x, w, λ, xn, wn, σ)
    # Eqs. (13)–(14). σ multiplies the squared norm without a factor of 1/2.
    # 境界の拡張ラグランジアン。ペナルティ係数は σ そのもの。
    ψ = p.equalities(x, w, xn, wn)
    return p.phase_cost(x, w, xn, wn) + dot(λ, ψ) + σ * sum(abs2, ψ)
end

function terminal_jet(phases, points, σ)
    # The last boundary may depend on Γ₁(w₁), including when M = 1.
    # 最終相から初相への依存を同一反復で微分する。単相では w₁ を重複させない。
    p, z = last(phases), last(points)
    M = length(points)
    x = phase_end(p, z)
    q = [x; phase_variables(points, M); z.λ]
    nx, nw = length(x), length(z.w)
    function terminal(y)
        w = y[nx + 1:nx + nw]
        w1 = M == 1 ? w : y[nx + nw + 1:end - length(z.λ)]
        return augmented(p, y[1:nx], w, y[end - length(z.λ) + 1:end], phases[1].initial(w1), w1, σ)
    end
    return scalar_jet(terminal, q)
end

function boundary_jet(phases, points, i, σ, carry = true)
    # Eqs. (25)–(29). q = [x₋; w₋; carried w₁; λ₋; w₊; λ₊].
    # 接続の交差微分は境界費用に、次相の入口感度は Γ の写像に含める。
    p, z = phases[i], points[i]
    prev = i == 1 ? Float64[] : [phase_end(phases[i - 1], points[i - 1]);
                                  (carry ? phase_variables(points, i - 1) : points[i - 1].w); points[i - 1].λ]
    q = [prev; z.w; z.λ]
    iw = length(prev) .+ (1:length(z.w))
    function entrance_map(y)
        w = y[iw]
        r = if i == 1 || !carry
            eltype(y)[]
        else
            start = size(points[i - 1].x, 1) + (i == 2 ? 0 : length(points[i - 1].w))
            y[start + 1:start + length(points[1].w)]
        end
        return [p.initial(w); w; r; y[end - length(z.λ) + 1:end]]
    end
    function boundary(y)
        prior = points[i - 1]
        nx = size(prior.x, 1)
        w = y[iw]
        return augmented(phases[i - 1], y[1:nx], y[nx + 1:nx + length(prior.w)],
                         y[length(prev) - length(prior.λ) + 1:length(prev)], p.initial(w), w, σ)
    end
    n = length(q)
    L = i == 1 ? Expansion(0., zeros(n), zeros(n, n)) : scalar_jet(boundary, q)
    # ForwardDiff needs a nonzero chunk size, even for a constant entrance.
    # 静的変数と乗数のない初相では写像の入力次元がゼロ。
    F = n == 0 ? TransitionJet(zeros(size(z.x, 1), 0), zeros(size(z.x, 1), 0, 0)) :
        transition_jet(entrance_map, q)
    return (; L, F)
end
