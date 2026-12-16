function recursive_sweep(phases, points, jets, Δ, options, previous = nothing, changes = nothing)
    # V(x,w,λ) at the current exit / 現在の出口における価値関数の二次近似
    V = close_cycle(jets.terminal, previous)
    closing = nothing
    duals = Vector{StageDuals}(undef, length(phases))
    layout(i) = nxwl(points[i], jets.carry ? carried(points, i) : Float64[])
    laws = Vector{PhaseLaw}(undef, length(phases))
    curvature, stationarity = Inf, 0.
    for i in reverse(eachindex(phases))
        p, z = phases[i], points[i]
        nx, nw, nl = layout(i)
        nu, N = size(z.u)
        ν, box = Vector{Vector{Float64}}(undef, N), zeros(2nu, N)
        α, β = zeros(nu, N), zeros(nu, nx, N)
        C, γ = zeros(nu, nw, N), zeros(nu, nl, N)
        for k in reverse(phase_order(p))
            stage = jets.stages[i][k]
            Q = compose(stage.cost, stage.transition, V, jets.workspace)
            control = eliminate(Q, view(z.u, :, k), p.u_scale, Δ, options;
                                lower = view(p.u_lower, :, k), upper = view(p.u_upper, :, k),
                                stage.g, stage.G)
            ν[k], box[:, k] = control.ν, control.box
            α[:, k] = control.A
            β[:, :, k] = control.K[:, 1:nx]
            C[:, :, k] = control.K[:, nx + 1:nx + nw]
            γ[:, :, k] = control.K[:, nx + nw + 1:end]
            if !isnothing(changes)
                guard_feedback!(view(β, :, :, k), control.A, changes[i][:, inlet(p, k)], options.η1)
                control.K[:, 1:nx] = β[:, :, k]
                V = substitute(Q, control.A, control.K)
            else
                V = control.V
            end
            curvature = min(curvature, control.curvature)
            stationarity = max(stationarity, control.stationarity)
        end

        # Boundary saddle point: maximize λ₊, then minimize w₊, then pass V to i−1.
        # 境界の鞍点。λ₊ を最大化し、次に w₊ を最小化して前相へ伝播する。
        boundary = jets.boundaries[i]
        Q = compose(boundary.L, boundary.F, V, jets.workspace)
        dual = eliminate(Q, z.λ, p.λ_scale, Δ, options; maximize = true)
        if i == 1
            add_closing_terms!(dual.V, jets.edge)
            closing = cycle_feedback(jets.edge, dual.V, p, z, Δ, options)
        end
        static = eliminate(dual.V, z.w, p.w_scale, Δ, options; lower = p.w_lower, upper = p.w_upper)
        duals[i] = StageDuals(ν, box, static.box)
        V = static.V
        curvature = min(curvature, dual.curvature, static.curvature)
        stationarity = max(stationarity, dual.stationarity, static.stationarity)

        nxp, nwp, nlp = i == 1 ? (0, 0, 0) : layout(i - 1)
        Cλ = dual.K[:, end - length(z.w) + 1:end]
        if i > 1 && jets.carry
            # Extract only w₁ from previous variables. For i=2 it is w₋ itself.
            # 前相変数から初相の静的変数だけを取り出す。
            last_w = nxp + nwp
            Cλ = [Cλ dual.K[:, last_w - length(points[1].w) + 1:last_w]]
        end
        K = static.K
        if i == 1 && !isnothing(closing)
            # Retain the closing B,C,D as well. The next first trial has zero predecessor.
            # 次回に渡す初相の循環ゲインも保存。初相前進時の直前増分はゼロ。
            K = closing.K
            nxp, nwp, nlp = layout(length(points))
        end
        cap = options.safeguards ? options.η2 * Δ : Inf
        laws[i] = PhaseLaw(α, β, C, γ, dual.A, Cλ, static.A,
                           K[:, 1:nxp], K[:, nxp + 1:nxp + nwp],
                           K[:, end - nlp + 1:end], z, p.direction, cap)
    end
    ER = isnothing(closing) && isnothing(previous) ? V.c :
        cycle_prediction(phases, laws, jets, previous, V.c)
    return (; laws, ER, curvature, stationarity, duals, closing)
end
