# Part 2, §§5–7. Scaled states [r/L, v/V, m/M]. Model time L/V.
# 位置・速度・質量を無次元化する。時刻入力は日、推力は N。
using HybridDifferentialDynamicProgramming, LinearAlgebra
const L = 1e8
const V = 100.
const M = 1000.
const DAY = 86400.
const AU = 149597870.7 / L
const MU = 132712440041.9393 / (L * V^2)
const G0 = 0.00980665  # km/s², conventional standard gravity
const EARTH = [-140699693., -51614428., 980., 9.774596, -28.07828, 4.337725e-4, 1000.] ./
              [L, L, L, V, V, V, M]
const MARS = [-172682023., 176959469., 7948912., -16.427384, -14.860506, .0921486] ./
             [L, L, L, V, V, V]
const REV_CASES = ((1165.65, 40, .2, 655.65), (2325.30, 80, .14, 655.65),
                   (4650.60, 160, .05, 654.75), (8719.88, 300, .015, 651.70))

# Elliptic f and g via the eccentric anomaly increment E, Eq. (20).
# 楕円軌道の離心近点角の増分。反復回数を固定し、円軌道でも二階微分を残す。
function kepler(r, v, dt)
    R = norm(r)
    a = inv(2 / R - dot(v, v) / MU)
    a > 0 && R > 0 || throw(DomainError(a, "elliptic arc required"))
    n = sqrt(MU / a^3)
    s = dot(r, v) / sqrt(MU * a)
    c = 1 - R / a
    E = n * dt
    for _ in 1:12
        sn, cs = sincos(E)
        E -= (E - c * sn + s * (1 - cs) - n * dt) / (1 - c * cs + s * sn)
    end
    abs(E - c * sin(E) + s * (1 - cos(E)) - n * dt) < 2e-12 ||
        (E = bracketed_anomaly(n * dt, c, s))
    sn, cs = sincos(E)
    f, g = 1 - a * (1 - cs) / R, dt + (sn - E) / n
    rf = f * r + g * v
    Rf = norm(rf)
    fdot, gdot = -sqrt(MU * a) * sn / (R * Rf), 1 - a * (1 - cs) / Rf
    return [rf; fdot * r + gdot * v]
end

function impulse(x, direction, speed, dt; isp = 2000., at_end = false)
    # speed ≥ 0 on feasible arcs. Signed extension avoids a norm cusp at zero.
    # 実行可能な速度増分は非負。ゼロ近傍の微分には符号付きの滑らかな延長を使う。
    x[7] > 0 || throw(DomainError(x[7], "positive mass required"))
    r, v = x[1:3], x[4:6]
    rv = at_end ? kepler(r, v, dt) + [zeros(3); speed * direction] :
                  kepler(r, v + speed * direction, dt)
    return [rv; x[7] * exp(-V * speed / (G0 * isp))]
end

# Eqs. (21),(22). e is the eccentricity vector / e は離心率ベクトル。
function circular(x)
    r, v = x[1:3], x[4:6]
    a = inv(2 / norm(r) - dot(v, v) / MU)
    e = ((dot(v, v) - MU / norm(r)) * r - dot(r, v) * v) / MU
    return [a - 1.95AU, dot(e, e)]
end

# Eqs. (23),(24). body(t) supplies r,v in model units at MJD t.
# w = [V∞/V (3), m₀/M, t₀, tf]. 天体暦はコールバックで指定する。
function departure(body, w)
    rv = body(w[5])
    return [rv[1:3]; rv[4:6] + w[1:3]; w[4]]
end

function encounter(body, x, w, wn; final = false)
    rv = body(w[6])
    return final ? x[1:6] - rv : [x[1:3] - rv[1:3]; w[6] - wn[5]; x[7] - wn[4]]
end

# Model-unit speed change from equivalent thrust times interval / 区間力積からの速度増分
delta_v(x, thrust, dt) = thrust * (dt * L / V) / (1000 * M * x[7] * V)

function reference_commands()
    file = joinpath(@__DIR__, "..", "..", "docs", "review", "2026-12-15-theory",
                    "results", "thrust.csv")
    return reduce(hcat, (parse.(Float64, split(s, ',')[3:5]) for s in readlines(file)[2:end]))
end

function mars_case(; seed = :warm, threshold = 0., cost_scale = 1., λ = zeros(6),
                   λ_scale = fill(10., 6), u_scale = ones(3))
    # The paper gives no magnitude-to-impulse conversion. Use F Δt / m at entry.
    # 初期解を流用する試験は論文のゼロ初期値試験から分ける。
    N, Tmax = 40, .5
    dt = 348.79 * DAY * V / (L * N)
    seed in (:warm, :zero, :small) || throw(ArgumentError("unknown initialization"))
    F = seed == :warm ? reference_commands() : zeros(3, N)
    u = zeros(3, N)
    lo, hi = fill(-Inf, 3, N), fill(Inf, 3, N)
    frames = Matrix{Float64}[]
    x = copy(EARTH)
    for k in 1:N
        amp = norm(F[:, k]) / Tmax
        if seed == :warm && amp <= threshold
            lo[:, k] .= hi[:, k] .= 0.
        else
            lo[1, k], hi[1, k] = 0., 1.
            u[1, k] = seed == :small ? 1e-5 : min(1., amp)
        end
        n = seed == :warm && amp > 0 ? normalize(F[:, k]) : normalize(x[4:6])
        push!(frames, [n nullspace(n')])
        x = impulse(x, n, delta_v(x, u[1, k] * Tmax, dt), dt)
    end
    direction(u, k) = normalize(frames[k] * [one(u[1]); u[2:3]])
    dynamics(x, u, w, k) = impulse(x, direction(u, k), delta_v(x, u[1] * Tmax, dt), dt)
    phase = HDDPPhase(u; initial = w -> EARTH, dynamics, λ,
        phase_cost = (x,w,xn,wn) -> cost_scale * (1 - x[7]),
        equalities = (x,w,xn,wn) -> x[1:6] - MARS,
        u_lower = lo, u_upper = hi, u_scale, λ_scale)
    return RecursiveHDDP(phase), direction
end

# Part 2, Table 4. The small positive throttle is the explicit assumption
# for p.20 footnote d. No stage is fixed on this run.
# 脚注 d に従い、微小推力は正規化して 10⁻⁵ と仮定。惰行区間を指定しない。
function multirev_case(case; seed = 1e-5)
    days, N, Tmax, _ = case
    dt = days * DAY * V / (L * N)
    function dynamics(x, u, w, k)
        α, β = u[2:3]
        d = [cos(α)*cos(β), sin(α)*cos(β), sin(β)]
        return impulse(x, d, delta_v(x, u[1] * Tmax, dt), dt)
    end
    u = zeros(3, N)
    u[1, :] .= seed
    for k in 1:N
        v = kepler(EARTH[1:3], EARTH[4:6], (k - 1) * dt)[4:6]
        u[2, k] = atan(v[2], v[1])
    end
    p = HDDPPhase(u; initial = w -> EARTH, dynamics, λ = zeros(2),
        phase_cost = (x, w, xn, wn) -> 1 - x[7],
        equalities = (x, w, xn, wn) -> circular(x),
        u_lower = [0., -Inf, -Inf], u_upper = [1., Inf, Inf])
    return RecursiveHDDP(p)
end

# For eccentric coast arcs the first Newton guess may leave the root's basin.
# e < 1 では残差は単調。解を M−s±e に挟み、最後に Newton 法で導関数を回復。
function bracketed_anomaly(mean, c, s)
    e = hypot(c, s)
    e < 1 || throw(DomainError(e, "elliptic arc required"))
    lo, hi = mean - s - e, mean - s + e
    residual(E) = E - c * sin(E) + s * (1 - cos(E)) - mean
    for _ in 1:50
        mid = (lo + hi) / 2
        if residual(mid) > 0
            hi = mid
        else
            lo = mid
        end
    end
    E = (lo + hi) / 2
    for _ in 1:3
        E -= residual(E) / (1 - c * cos(E) + s * sin(E))
    end
    abs(residual(E)) < 2e-12 || throw(DomainError(E, "Kepler iteration did not converge"))
    return E
end
