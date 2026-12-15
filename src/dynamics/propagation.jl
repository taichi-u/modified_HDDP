export dynamics_settings

# Fixed-time rendezvous and Part 2 arcs / 時間節点を指定する会合問題と論文の多周回例
const PROPAGATIONS = (:impulse_kepler, :continuous_thrust, :sundman)

function propagation_name(value)
    value isa Union{Symbol, AbstractString} || throw(ArgumentError("expected a propagation name"))
    for mode in PROPAGATIONS
        (value === mode || value == string(mode)) && return mode
    end
    throw(ArgumentError("propagation must be impulse_kepler, continuous_thrust or sundman"))
end

"""
    dynamics_settings(path_or_table)

Read the HDDP [dynamics] table. All choices keep the same physical time grid.
A Sundman step determines the angle span from the prescribed elapsed time.
"""
function dynamics_settings(source)
    if source isa AbstractString
        source = get(TOML.parsefile(source), "dynamics", nothing)
    end
    source isa Union{NamedTuple, AbstractDict} && length(source) == 1 ||
        throw(ArgumentError("expected [dynamics] with a single propagation key"))
    key, value = only(pairs(source))
    key in (:propagation, "propagation") || throw(ArgumentError("missing dynamics.propagation"))
    return (; propagation = propagation_name(value))
end

# Elliptic f and g via the eccentric anomaly increment E, Eq. (20).
# 楕円軌道の離心近点角の増分。反復回数を固定し、円軌道でも二階微分を残す。
function kepler_coast(r, v, dt, μ)
    R = norm(r)
    a = inv(2 / R - dot(v, v) / μ)
    a > 0 && R > 0 || throw(DomainError(a, "elliptic arc required"))
    n = sqrt(μ / a^3)
    s = dot(r, v) / sqrt(μ * a)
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
    fdot, gdot = -sqrt(μ * a) * sn / (R * Rf), 1 - a * (1 - cs) / Rf
    return [rf; fdot * r + gdot * v]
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

# Inverse of m_out = m_in exp(-A/m_in), A ≥ 0. Solve z exp(z) = A/m_out.
# 逆時間では終端質量から入口質量を復元してから、区間先頭の速度増分を引く。
function impulse_entry_mass(m, A)
    ratio = A / m
    z = log1p(ratio)
    for _ in 1:12
        z -= (z - ratio * exp(-z)) / (1 + z)
    end
    return m * exp(z)
end

function impulse_step(x, F, h, dt, μ, ve)
    # F (3), h, ve in model units / 実推力、流量相当推力、排気速度（モデル単位）
    μ > 0 && x[7] > 0 || throw(DomainError(x, "impulsive motion requires positive GM and mass"))
    if dt < 0
        rv = kepler_coast(x[1:3], x[4:6], dt, μ)
        m = impulse_entry_mass(x[7], -dt * h / ve)
        return [rv[1:3]; rv[4:6] + (dt/m) * F; m]
    end
    rv = kepler_coast(x[1:3], x[4:6] + (dt/x[7]) * F, dt, μ)
    return [rv; x[7] * exp(-h * dt / (x[7] * ve))]
end

# η = dt/dν, ν the swept angle in radians / 軌道角に対する時間の変化率
function sundman_rate(y)
    r, v = view(y, 1:3), view(y, 4:6)
    h = norm(cross(r, v))
    h > 0 || throw(DomainError(h, "undefined Sundman angle"))
    return dot(r, r) / h
end

function angular_clock!(dy, y, args, s)
    # s = ν / Δν, y = [r; v; m; command; t] / 正規化角度、状態・一定指令・モデル時刻
    p, Δν = args
    indices = 1:(length(y) - 1)
    Dynamics.eom_tbp!(view(dy, indices), view(y, indices), p, s)
    dy[end] = 1
    dy .*= Δν * sundman_rate(y)
    return nothing
end

function clock_endpoint(rhs!, rate, y, dt, p)
    # Shooting on the clock only. Two extra Newton steps recover both AD orders.
    # 時刻の一変数方程式を解く。収束後も二回補正し、二階感度まで含める。
    Δν = dt / rate(y)
    converged = 0
    for _ in 1:14
        prob = Dynamics.ODEProblem(rhs!, y, (0., 1.), (p, Δν))
        sol = Dynamics.solve_to_endpoint(prob; reltol = 2e-13, abstol = 2e-14,
                                          save_everystep = false, save_start = false)
        yf = last(sol.u)
        residual = yf[end] - dt
        if abs(residual) <= 1e-12 * max(1., abs(dt))
            converged += 1
            converged >= 3 && return yf
        else
            converged = 0
        end
        Δν -= residual / rate(yf)
    end
    throw(DomainError(dt, "Sundman clock failed to reach the time node"))
end

function alternative_step(model, x, command, dt)
    # The smooth extension to signed throttle is only used for derivatives at zero.
    # 惰行時の推力率の微分を保つ。実際の制御範囲は前進計算で検査する。
    p = model.params
    ve = p.g0 / (p.lsf / p.tsf^2) * p.isp
    force, h = Dynamics.thrust_and_flow(command, merge(p, (; eps_mass_leak = p.dm_eps)))
    if p.propagation == :impulse_kepler
        return impulse_step(x, force, h, dt, p.μ, ve)
    end
    x[7] > max(0., dt*h/ve) || throw(DomainError(x, "insufficient mass"))
    args = (; p.μ, p.isp, p.control_formulation, p.max_thrust,
             eps_mass_leak = p.dm_eps, g0 = p.g0 / (p.lsf / p.tsf^2))
    y = [x; command; zero(dt + x[1] + command[1])]
    return clock_endpoint(angular_clock!, sundman_rate, y, dt, args)[1:7]
end
