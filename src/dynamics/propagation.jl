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
