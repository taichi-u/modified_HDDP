export TwoBodySundmanPropagator

"""
    TwoBodySundmanPropagator(x0, νspan; control_formulation="cartesian", ...)

Use the same control coordinates as TwoBodyPropagator with dt/dν = r² / |r × v|.
"""
struct TwoBodySundmanPropagator{K}
    x0
    νspan
    kwargs::K

    function TwoBodySundmanPropagator(x0, νspan; kwargs...)
        defaults = (; μ = 398600.4354360959, g0 = 9.8e-3, isp = 3000.0, need_stm = true,
            control_formulation = CARTESIAN, max_thrust = nothing, eps_mass_leak = 1e-6)
        p = propagation_parameters(x0, defaults, kwargs)
        if p.need_stm
            n = length(x0)
            levi = zeros(3, 3, 3)
            levi[1, 2, 3] = levi[2, 3, 1] = levi[3, 1, 2] = 1.0
            levi[1, 3, 2] = levi[3, 2, 1] = levi[2, 1, 3] = -1.0
            p = merge(p, (; dη_dy = zeros(n), d2η_dy2 = zeros(n, n), ϵ = levi))
        end
        iszero(norm(cross(x0[1:3], x0[4:6]))) &&
            throw(ArgumentError("Sundman transformation requires nonzero angular momentum"))
        new{typeof(p)}(x0, νspan, p)
    end
end

function eom_tbp_sundman!(dy, y, p, ν)
    # ν [rad], dy = dy/dν — derivative per radian / 角度 1 rad あたりの変化率
    eom_tbp!(dy, y, p, ν)
    r, v = view(y, 1:3), view(y, 4:6)
    dy .*= norm(r)^2 / norm(cross(r, v))
    return nothing
end

function eom_tbp_with_stm_sundman!(dy, y, params, ν)
    # η = dt/dν [T/rad] — model time per radian / 角度あたりのモデル時間
    # C (n × n), D (n × n × n) — derivatives of ηf / 変換後の右辺 ηf の一次・二次微分
    n = size(params.df_dy, 1)
    dydt = view(dy, 1:n)
    A, B = time_partials!(dydt, y, params)
    r, v = view(y, 1:3), view(y, 4:6)
    η = norm(r)^2 / norm(cross(r, v))
    dη, d2η = η_diffs!(r, v, params.δ, params.ϵ, params.dη_dy, params.d2η_dy2)
    # Product rule for the Sundman-transformed RHS η(y) f(y).
    @tensor C[p, i] := dη[i] * dydt[p] + η * A[p, i]
    @tensor D[p, i, j] := d2η[i, j] * dydt[p] + dη[i] * A[p, j] + dη[j] * A[p, i] + η * B[p, i, j]
    dydt .*= η
    return variations!(dy, y, C, D)
end

function η_diffs!(r, v, δ, ϵ, dη_dy, d2η_dy2)
    # r, v (3) — position and velocity in model units / モデル単位の位置と速度
    # δ (3 × 3), ϵ (3 × 3 × 3) — identity and Levi-Civita tensor / 単位行列と交代記号
    # Precalculation
    dη_dy .= 0.0
    d2η_dy2 .= 0.0
    r_norm = norm(r)
    h = cross(r, v)
    h_norm = norm(h)

    # Compute 1st Order Derivatives
    dη_dy[1:3] = 2.0 * r / h_norm - r_norm^2 / h_norm^3 * cross(v, h)
    dη_dy[4:6] = -r_norm^2 / h_norm^3 * cross(h, r)

    # Compute 2nd Order Derivatives
    @tensor d2η_dv2[i, j] := 3.0 * r_norm^2 / h_norm^5 * ϵ[i, p, a] * h[p] * r[a] * ϵ[j, q, c] * h[q] * r[c] -
        r_norm^2 / h_norm^3 * ϵ[i, p, a] * r[a] * ϵ[j, p, c] * r[c]
    @tensor d2η_dvdr[i, j] := -2.0 / h_norm^3 * ϵ[i, p, a] * h[p] * r[a] * r[j] +
        3.0 * r_norm^2 / h_norm^5 * ϵ[i, p, a] * h[p] * r[a] * ϵ[j, d, q] * v[d] * h[q] -
        r_norm^2 / h_norm^3 * ϵ[i, p, a] * r[a] * ϵ[j, d, p] * v[d] -
        r_norm^2 / h_norm^3 * ϵ[i, p, j] * h[p]
    @tensor d2η_dr2[i, j] := 2.0 / h_norm * δ[i, j] -
        2.0 / h_norm^3 * ϵ[j, d, q] * v[d] * h[q] * r[i] -
        2.0 / h_norm^3 * ϵ[i, b, p] * v[b] * h[p] * r[j] +
        3.0 * r_norm^2 / h_norm^5 * ϵ[i, b, p] * v[b] * h[p] * ϵ[j, d, q] * v[d] * h[q] -
        r_norm^2 / h_norm^3 * ϵ[i, b, p] * v[b] * ϵ[j, d, p] * v[d]

    d2η_dy2[1:3, 1:3] = d2η_dr2
    d2η_dy2[1:3, 4:6] = d2η_dvdr'
    d2η_dy2[4:6, 1:3] = d2η_dvdr
    d2η_dy2[4:6, 4:6] = d2η_dv2

    # Return
    return dη_dy, d2η_dy2
end

function propagate(tbp::TwoBodySundmanPropagator; kwargs...)
    n = length(tbp.x0)
    stm0 = tbp.kwargs.need_stm ? [vec(Matrix{Float64}(I, n, n)); zeros(n^3)] : Float64[]
    return propagate_arc(eom_tbp_sundman!, eom_tbp_with_stm_sundman!, tbp.x0, tbp.νspan,
                         tbp.kwargs, stm0; kwargs...)
end
