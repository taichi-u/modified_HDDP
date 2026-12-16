using LinearAlgebra
using TensorOperations
using DifferentialEquations

export TwoBodyPropagator, propagate

const CARTESIAN = "cartesian"
const RELAXED = "magnitude_relaxed_direction"

function control_formulation(value)
    value in (CARTESIAN, :cartesian) && return CARTESIAN
    value in (RELAXED, :magnitude_relaxed_direction) && return RELAXED
    throw(ArgumentError("control_formulation must be cartesian or magnitude_relaxed_direction"))
end

function thrust_parameters(formulation, max_thrust, dm_eps, g0, isp; allow_zero = false)
    form = control_formulation(formulation)
    for (key, value) in (("g0", g0), ("isp", isp))
        value isa Real && !(value isa Bool) && isfinite(value) && value > 0 ||
            throw(ArgumentError("$key must be finite and positive"))
    end
    dm_eps isa Real && !(dm_eps isa Bool) && isfinite(dm_eps) && dm_eps >= 0 ||
        throw(ArgumentError("dm_eps must be finite and nonnegative"))
    if form == RELAXED
        max_thrust isa Real && !(max_thrust isa Bool) && isfinite(max_thrust) && max_thrust > 0 ||
            throw(ArgumentError("magnitude_relaxed_direction requires positive max_thrust"))
    else
        (allow_zero || dm_eps > 0) || throw(ArgumentError("use magnitude_relaxed_direction for smooth coast derivatives without mass leak"))
    end
    return form, form == RELAXED ? 0.0 : dm_eps
end

# Low-level Cartesian propagation can use a true norm away from its cusp.
# At the origin this is safe only without Cartesian variational equations.
function propagation_parameters(x0, defaults, kwargs)
    p = merge(defaults, kwargs)
    p.μ isa Real && !(p.μ isa Bool) && isfinite(p.μ) && p.μ >= 0 ||
        throw(ArgumentError("μ must be finite and nonnegative"))
    allow_zero = !p.need_stm || (length(x0) == 10 && !iszero(norm(x0[8:10])))
    form, leak = thrust_parameters(p.control_formulation, p.max_thrust, p.eps_mass_leak,
                                   p.g0, p.isp; allow_zero)
    n = form == RELAXED ? 11 : 10
    length(x0) == n || throw(DimensionMismatch("expected 7 states and $(n - 7) controls for $form"))
    all(isfinite, x0) && x0[7] > 0 && norm(x0[1:3]) > 0 ||
        throw(ArgumentError("expected finite initial values, positive mass and nonzero position"))
    if form == RELAXED && !(0 <= x0[8] <= 1 && norm(x0[9:11]) <= 1 + 8 * eps())
        throw(ArgumentError("throttle must be in [0,1] and direction inside the unit ball"))
    end
    buffers = p.need_stm ? (; df_dy = zeros(n, n), d2f_dy2 = zeros(n, n, n),
                             δ = Matrix{Float64}(I, 3, 3)) : (;)
    return merge(buffers, p, (; control_formulation = form, eps_mass_leak = leak))
end

"""
    TwoBodyPropagator(x0, tspan; control_formulation="cartesian", ...)

Append the constant controls to the seven state components. Cartesian controls
are three force components. With `"magnitude_relaxed_direction"`, specify
`max_thrust` in the same force units and append [throttle, dx, dy, dz].
The augmented first and second variations have dimension 10 or 11.
"""
struct TwoBodyPropagator{K}
    x0
    tspan
    stm0::Vector{Float64}
    kwargs::K

    function TwoBodyPropagator(x0, tspan; kwargs...)
        defaults = (; μ = 132712440041.9393, g0 = 9.8e-3, isp = 3000.0,
            control_formulation = CARTESIAN, max_thrust = nothing,
            eps_mass_leak = 1.0e-6, need_stm = true)
        p = propagation_parameters(x0, defaults, kwargs)
        n = length(x0)
        stm0 = p.need_stm ? [vec(Matrix{Float64}(I, n, n)); zeros(n^3)] : Float64[]
        new{typeof(p)}(x0, tspan, stm0, p)
    end
end

# Force for the acceleration and force-equivalent propellant flow. A slack
# direction reduces acceleration but does not reduce the commanded throttle.
flow_force(u, p) = p.control_formulation == RELAXED ? p.max_thrust * u[1] :
    sqrt(dot(u, u) + p.eps_mass_leak)

function thrust_and_flow(u, p)
    h = flow_force(u, p)
    return p.control_formulation == RELAXED ? h .* u[2:4] : u, h
end

function eom_tbp!(dy, y, p, t)
    # y = [r; v; m; u] (7 + nu) — position, velocity, mass, constant control / 位置・速度・質量・一定指令
    # dy = dy/dt — model units per model time / モデル時間に対する変化率
    # μ — gravitational parameter [L³/T²] / 中心天体の重力パラメータ。h は質量流量に対応する力 [ML/T²]。
    dy .= 0
    r = view(y, 1:3)
    R = norm(r)
    native = p.control_formulation == RELAXED
    h = flow_force(view(y, 8:length(y)), p)
    for i in 1:3
        dy[i] = y[i + 3]
        force = native ? h * y[8 + i] : y[7 + i]
        dy[i + 3] = -p.μ * r[i] / R^3 + force / y[7]
    end
    dy[7] = -h / (p.g0 * p.isp)
    return nothing
end

# Shared by physical time and Sundman's independent variable. Only the
# Cartesian flow has a norm derivative. In particular, no division by the
# throttle or by the direction norm occurs in the four-control equations.
function time_partials!(dy, y, p)
    # n = 7 + nu, A = ∂f/∂y (n × n), B = ∂²f/∂y² (n × n × n)
    # Time-domain derivatives in model units / 時間領域での運動方程式の微分（モデル単位）
    # F (3), h — delivered and flow-equivalent forces / 実推力と流量換算推力 [ML/T²]
    A, B = p.df_dy, p.d2f_dy2
    A .= 0
    B .= 0
    n = size(A, 1)
    r, m, u = y[1:3], y[7], y[8:n]
    F, h = thrust_and_flow(u, p)
    w = p.g0 * p.isp
    R = norm(r)
    dy .= 0
    dy[1:3] = y[4:6]
    dy[4:6] = -p.μ .* r ./ R^3 .+ F ./ m
    dy[7] = -h / w

    a = -p.μ / R^3
    b = 3.0p.μ / R^5
    c = 15.0p.μ / R^7
    A[1:3, 4:6] = p.δ
    for i in 1:3, j in 1:3
        A[i + 3, j] = a * p.δ[i, j] + b * r[i] * r[j]
        for k in 1:3
            B[i + 3, j, k] = b * (p.δ[i, j] * r[k] + p.δ[i, k] * r[j] + p.δ[j, k] * r[i]) -
                         c * r[j] * r[k] * r[i]
        end
    end
    A[4:6, 7] = -F ./ m^2
    B[4:6, 7, 7] = 2.0F ./ m^3
    if p.control_formulation == RELAXED
        T = p.max_thrust
        # dF/dτ = T d, dF/dd = T τ I, d²F/dτdd = T I
        D = T .* hcat(u[2:4], u[1] .* p.δ)
        A[7, 8] = -T / w
        B[4:6, 8, 9:11] = (T / m) .* p.δ
        B[4:6, 9:11, 8] = (T / m) .* p.δ
    else
        D = p.δ
        A[7, 8:n] = -u ./ (w * h)
        B[7, 8:n, 8:n] = -p.δ ./ (h * w) + (u * u') ./ (h^3 * w)
    end
    A[4:6, 8:n] = D ./ m
    B[4:6, 7, 8:n] = -D ./ m^2
    B[4:6, 8:n, 7] = -D ./ m^2
    return A, B
end

function variations!(dy, y, A, B)
    # Φ = ∂y/∂y₀ (n × n), Ψ = ∂²y/∂y₀² (n × n × n)
    # First and second variations follow the state block / 状態の後ろに一次・二次感度を列優先で格納
    n = size(A, 1)
    split = n + n^2
    Φ = reshape(view(y, n + 1:split), n, n)
    Ψ = reshape(view(y, split + 1:length(y)), n, n, n)
    dΦ = A * Φ
    @tensor dΨ[p, q, r] := Φ[j, r] * B[p, i, j] * Φ[i, q] + A[p, i] * Ψ[i, q, r]
    dy[n + 1:split] .= vec(dΦ)
    dy[split + 1:end] .= vec(dΨ)
    return nothing
end

function eom_tbp_with_stm!(dy, y, p, t)
    A, B = time_partials!(view(dy, 1:size(p.df_dy, 1)), y, p)
    return variations!(dy, y, A, B)
end

function propagate_arc(rhs!, rhs_stm!, x0, span, p, stm0; kwargs...)
    n = length(x0)
    y = p.need_stm ? [vec(x0); stm0] : vec(x0)
    problem = ODEProblem(p.need_stm ? rhs_stm! : rhs!, y, span, p)
    opts = merge((; reltol = 1e-10, abstol = 1e-10), kwargs)
    sol = solve_to_endpoint(problem; opts...)
    state = sol[1:n, :]
    state[7, end] > 0 || throw(PropagationError(:nonpositive_mass, last(sol.t), last(span)))
    if p.need_stm
        split = n + n^2
        Φ = reshape(sol[n + 1:split, :], n, n, :)
        Ψ = reshape(sol[split + 1:n + n^2 + n^3, :], n, n, n, :)
        return sol.t, state, Φ, Ψ
    end
    return sol.t, state
end

"""Propagate the arc and optionally return both variational tensors."""
function propagate(tbp::TwoBodyPropagator; kwargs...)
    # In physical time the commanded mass rate is constant. Reject
    # depletion before the integrator reaches its 1/m singularity.
    p = tbp.kwargs
    t0, tf = tbp.tspan
    flow = flow_force(view(tbp.x0, 8:length(tbp.x0)), p)
    if tbp.x0[7] <= (tf - t0) * flow / (p.g0 * p.isp)
        throw(PropagationError(:nonpositive_mass, t0, tf))
    end
    return propagate_arc(eom_tbp!, eom_tbp_with_stm!, tbp.x0, tbp.tspan,
                         tbp.kwargs, tbp.stm0; kwargs...)
end
