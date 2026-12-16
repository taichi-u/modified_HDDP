# Part 2 §6 only. Rotations are free at arrival. Do not use this reduction for rendezvous.
# 到着経度と軌道面が自由な多周回例専用。位置・速度指定の会合問題には使わない。
include(joinpath(@__DIR__, "..", "relaxation", "orbits.jl"))
using ForwardDiff

const R_TARGET = 1.95AU
const V_TARGET = sqrt(MU / R_TARGET)

# s = [a/a*, e cos ν, e sin ν, m/M]. The signs stay well defined at e=0.
# 真近点角 ν 自体を計算せず、円軌道でも滑らかな符号付きの2成分を使う。
function elements(x)
    r, v = x[1:3], x[4:6]
    R = norm(r)
    vr, h = dot(r, v) / R, norm(cross(r, v))
    vt = h / R
    a = inv(2 / R - dot(v, v) / MU)
    return [a / R_TARGET, h * vt / MU - 1, h * vr / MU, x[7]]
end

# Representative in the local radial, transverse, normal (RTN) frame.
# 局所座標での代表状態。h > 0 の楕円軌道を仮定し、面外推力も許す。
function local_state(s)
    a, c, b, m = s
    h² = MU * R_TARGET * a * (1 - c * c - b * b)
    h² > 0 && c > -1 && a > 0 && m > 0 || throw(DomainError(s, "invalid elliptic state"))
    h = sqrt(h²)
    R = h^2 / (MU * (1 + c))
    return [R, zero(R), zero(R), b * MU / h, h / R, zero(R), m]
end

function rtn_frame(x)
    r, v = x[1:3], x[4:6]
    radial = normalize(r)
    normal = normalize(cross(r, v))
    return [radial cross(normal, radial) normal]
end

# τ is a seed estimate from a slow circular spiral. It uses no reference solution.
# 円軌道間の速度差で必要力積を概算。表4の解を参照せず、初期推定だけに使う。
function spiral_seed(i)
    days, _, Tmax, _ = REV_CASES[i]
    ve = G0 * 2000  # km/s
    Δv = V * (sqrt(MU / AU) - V_TARGET)
    return 1000 * G0 * 2000 * M * (1 - exp(-Δv / ve)) / (Tmax * days * DAY)
end

# amplitude * q = F/Tmax. The mass exponent uses a separate scalar for differentiation.
# 無次元推力と質量則のスカラーを個別に指定し、惰行時の片側微分にも使う。
function equivalent_impulse(x, q, throttle, Tmax, dt; amplitude = 1.)
    dv = delta_v(x, Tmax, dt)
    rv = kepler(x[1:3], x[4:6] + (amplitude * dv) * q, dt)
    return [rv; x[7] * exp(-V * dv * throttle / (G0 * 2000))]
end

function heading(u)
    θ, ϕ = u[2], u[3]
    return [sin(θ) * cos(ϕ), cos(θ) * cos(ϕ), sin(ϕ)]
end

include(joinpath(@__DIR__, "..", "propagation", "rtn.jl"))

function reduced_case(i, ε; seed = spiral_seed(i), u = nothing, λ = zeros(3),
                      propagation = :impulse_kepler,
                      weights = ones(3), cost_weight = 1., u_scale = ones(3), λ_scale = ones(3))
    # u = (τ,θ,ϕ) [1, rad, rad]. λ multiplies weighted terminal rows.
    # 制御は推力率と二角。乗数は重みを掛けた終端条件に対応する。
    mode = HybridDifferentialDynamicProgramming.propagation_name(propagation)
    days, N, Tmax, _ = REV_CASES[i]
    dt = days * DAY * V / (L * N)
    isfinite(ε) && ε >= 0 || throw(ArgumentError("invalid smoothing"))
    length(weights) == 3 || throw(DimensionMismatch("expected three weights"))
    all(w -> isfinite(w) && w > 0, [weights; cost_weight]) || throw(ArgumentError("invalid weights"))
    if isnothing(u)
        u = zeros(3, N)
        u[1, :] .= seed
    end
    size(u) == (3, N) || throw(DimensionMismatch("expected 3 × $N controls"))
    function dynamics(s, u, w, k)
        x = local_state(s)
        τ = iszero(ε) ? u[1] : sqrt(u[1]^2 + ε)
        mode == :impulse_kepler || return continuous_rtn(x, heading(u), τ, Tmax, dt, mode; amplitude = u[1])
        return elements(equivalent_impulse(x, heading(u), τ, Tmax, dt; amplitude = u[1]))
    end
    phase = HDDPPhase(u; initial = w -> elements(EARTH), dynamics, λ, u_scale, λ_scale,
        phase_cost = (s, w, xn, wn) -> cost_weight * (1 - s[4]),
        equalities = (s, w, xn, wn) -> weights .* (s[1:3] - [1., 0., 0.]),
        u_lower = [0., -Inf, -Inf], u_upper = [1., Inf, Inf])
    return RecursiveHDDP(phase)
end
