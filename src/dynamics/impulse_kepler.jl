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
