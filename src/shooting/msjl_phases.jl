export load_msjl_phases, save_msjl_phases

const COMPONENTS = ("x", "y", "z", "vx", "vy", "vz", "mass")
const RESTART_VERSION = "hddp-shooting-v1"

function shooting_options(d)
    keys_ok = ("max_minor_iter", "tol_feasible", "tol_optimal", "initial_weight", "is_silent", "record_policy")
    all(k -> k in keys_ok, keys(d)) || throw(ArgumentError("unknown shooting solver option"))
    for key in ("record_policy", "is_silent")
        get(d, key, true) isa Bool || throw(ArgumentError("$key must be boolean"))
    end
    n = get(d, "max_minor_iter", 1)
    n isa Int && n >= 0 || throw(ArgumentError("invalid iteration limit"))
    for k in ("tol_feasible", "tol_optimal", "initial_weight")
        haskey(d, k) && msjl_positive(d[k], k)
    end
    return dict2namedtuple(d)
end

function check_shooting_keys(d, allowed, context)
    d isa AbstractDict || throw(ArgumentError("expected a table for $context"))
    for k in keys(d)
        k in allowed || throw(ArgumentError("unknown $context key: $k"))
    end
end

function node_decision(defs, name, value)
    name isa AbstractString || throw(ArgumentError("expected a parameter name"))
    isempty(name) && return value
    haskey(defs, name) || throw(ArgumentError("missing parameter definition: $name"))
    d = defs[name]
    check_shooting_keys(d, ("lower", "upper", "scale"), "parameter $name")
    return StaticParameter(name, value; lower = get(d, "lower", -Inf), upper = get(d, "upper", Inf),
                           scale = get(d, "scale", max(1., abs(value))))
end

function epoch_condition(item, n)
    check_shooting_keys(item, ("node", "et_s", "scale_s"), "epoch_target")
    j = get(item, "node", 0)
    j isa Int && 1 <= j <= n || throw(ArgumentError("invalid epoch target node"))
    t = only(msjl_vector([item["et_s"]], 1, "et_s"))
    return (j, t, msjl_positive(item["scale_s"], "scale_s"))
end

function shooting_arc(config, guess, extra, defs, spec)
    # tof, dt [s] — signed MSJL time and positive duration / MSJL の符号付き時間と正の飛行時間
    check_shooting_keys(spec, ("phase_index", "direction", "duration_parameter", "optimize_controls"), "arc")
    i = spec["phase_index"]
    i isa Int && 1 <= i <= length(guess["phase"]) ||
        throw(ArgumentError("invalid MSJL phase index"))
    dir = spec["direction"]
    dir in ("forward", "backward") || throw(ArgumentError("invalid arc direction"))
    key = dir == "forward" ? "fwd" : "back"
    ph = guess["phase"][i]
    tof = only(msjl_vector([ph["tof_" * key]], 1, "time of flight"))
    dt = msjl_positive(dir == "forward" ? tof : -tof, "signed duration for $dir")
    n = msjl_grid(ph, "tau_" * key)
    # All matching conditions are defined on explicit physical nodes. The
    # single-phase rendezvous terms are not used in this formulation.
    info = msjl_model(config, config["phase"][i], extra, dt, n, zeros(6))
    native = uses_throttle(info.model)
    u, layout = msjl_thrust(ph, n, info.tmax; native, key = "control_" * key)
    if !native
        u ./= info.force
    end
    dir == "backward" && (u = reverse(u; dims = 2))
    dur = node_decision(defs, get(spec, "duration_parameter", ""), dt)
    opt = get(spec, "optimize_controls", true)
    opt isa Bool || throw(ArgumentError("optimize_controls must be boolean"))
    a = ShootingPhase(info.model, u; direction = Symbol(dir), duration_s = dur, optimize_controls = opt)
    return a, (; i, key, layout, info.force, info.tmax)
end

"""
    load_msjl_phases(config, guess, supplement)

Read a chronological set of two-body MSJL arcs. The supplement specifies
chronological nodes and their free components. Positive durations become
negative tof_back only at the MSJL boundary. Times are seconds, positions
km, velocities km/s, masses kg, and physical thrust N.
"""
function load_msjl_phases(config_file, guess_file, supplement_file)
    # nodes (7 × node count) [km, km/s, kg] — shared boundaries / 隣接する弧が共有する境界
    # λ — 7 matching rows per arc, then epoch targets / 各弧の接続7成分、続いて時刻条件の乗数
    config, guess = msjl_toml(config_file), msjl_toml(guess_file)
    extra = TOML.parsefile(supplement_file)
    get(extra, "format", "") == RESTART_VERSION || throw(ArgumentError("invalid shooting format"))
    length(config["phase"]) == length(guess["phase"]) ||
        throw(DimensionMismatch("MSJL configuration and input differ in phase count"))
    n = length(extra["node"])
    length(extra["arc"]) == n - 1 && n >= 2 ||
        throw(DimensionMismatch("expected one more node than arcs"))
    defs = get(extra, "parameter", Dict())
    phases, bindings = ShootingPhase[], NamedTuple[]
    anchors = Dict{Int, Int}()
    sides = Set{Tuple{Int, String}}()
    nodes = Matrix{NodeValue}(undef, 7, n)
    for (j, spec) in enumerate(extra["arc"])
        a, link = shooting_arc(config, guess, extra, defs, spec)
        (link.i, link.key) in sides && throw(ArgumentError("repeated MSJL control arc"))
        push!(sides, (link.i, link.key))
        at = entrance(a, j)
        get!(anchors, link.i, at) == at || throw(ArgumentError("a phase can have only one anchor"))
        push!(phases, a)
        push!(bindings, link)
    end
    for (i, j) in anchors, side in ("fwd", "back")
        (i, side) in sides && continue
        ph = guess["phase"][i]
        all(k -> isempty(get(ph, k * side, [])), ("control_", "native_control_", "tau_")) &&
            get(ph, "tof_" * side, 0.) == 0 ||
            throw(ArgumentError("specify both nonempty sides of MSJL phase $i"))
    end
    for (j, node) in enumerate(extra["node"])
        check_shooting_keys(node, ("state", "free"), "node $j")
        idx = [i for (i, at) in anchors if j == at]
        if isempty(idx)
            haskey(node, "state") || throw(ArgumentError("missing unanchored state $j"))
            state = msjl_vector(node["state"], 7, "state")
        else
            !haskey(node, "state") || throw(ArgumentError("duplicate anchored state $j"))
            states = [msjl_vector(guess["phase"][i]["state_node"], 7, "state_node") for i in idx]
            all(==(first(states)), states) || throw(ArgumentError("inconsistent states at node $j"))
            state = first(states)
        end
        set = get(node, "free", Dict())
        check_shooting_keys(set, COMPONENTS, "node $j free")
        for (k, name) in enumerate(COMPONENTS)
            nodes[k, j] = node_decision(defs, get(set, name, ""), state[k])
        end
    end
    et = only(msjl_vector([extra["epoch_s"]], 1, "epoch_s"))
    start = node_decision(defs, get(extra, "epoch_parameter", ""), et)
    targets = [epoch_condition(d, n) for d in get(extra, "epoch_target", [])]
    problem = MultiPhaseProblem(phases, nodes; epoch_s = start,
        equalities = b -> [(b.epoch_s[j] - time) / scale for (j, time, scale) in targets])
    Set(Symbol.(keys(defs))) == Set(keys(problem.index)) ||
        throw(ArgumentError("each named parameter must be used"))
    epochs = boundaries(problem, zeros(length(problem.parameters))).epoch_s
    for (i, j) in anchors
        raw = only(msjl_vector([guess["phase"][i]["et_node"]], 1, "et_node"))
        isapprox(raw, epochs[j]; atol = 1e-6, rtol = 0.) ||
            throw(ArgumentError("MSJL epoch for phase $i differs from node $j"))
    end
    options = shooting_options(get(extra, "solver", Dict()))
    if haskey(extra, "lagrange_multiplier")
        λ = msjl_vector(extra["lagrange_multiplier"], 7 * length(phases) + length(targets), "lagrange_multiplier")
        options = (; options..., initial_multipliers = λ)
    end
    return (; problem, options, guess, extra, anchors, bindings, filename = basename(guess_file))
end

function thrust_history(prob::MultiPhaseProblem, traj::MultiPhaseTrajectory)
    length(prob.phases) == length(traj.phases) || throw(DimensionMismatch("phase count mismatch"))
    all(a -> a.model isa TwoBodyProblem, prob.phases) || throw(ArgumentError("expected two-body phases"))
    parts = [thrust_history(a, traj, i) for (i, a) in enumerate(prob.phases)]
    elapsed = [0.]
    for (i, h) in enumerate(parts)
        append!(elapsed, last(elapsed) .+ h.elapsed_s[2:end])
        elapsed[end] = sum(view(traj.durations_s, 1:i))
    end
    combine(k) = reduce(vcat, [getproperty(h, k) for h in parts])
    return (; elapsed_s = elapsed, components_N = reduce(hcat, [h.components_N for h in parts]),
        magnitude_N = combine(:magnitude_N), flow_equivalent_N = combine(:flow_equivalent_N),
        mass_used_kg = combine(:mass_used_kg), predicted_mass_used_kg = combine(:predicted_mass_used_kg))
end

save_thrust_history(p::MultiPhaseProblem, traj::MultiPhaseTrajectory, path) =
    write_thrust_history(thrust_history(p, traj), path)

function export_arc!(ph, link, a, phase_traj, dt)
    # dt [s] — positive arc duration / 正の飛行時間。逆伝播時は出力時に符号を反転。
    # q (nu × N) — native controls, u (3 × N) — physical thrust [N]
    # q は伝播順のモデル指令、u は同順序の物理推力。
    k = link.key
    # The MSJL reader visits controls in integration order.
    q = k == "back" ? reverse(phase_traj.u_all; dims = 2) : phase_traj.u_all
    u = msjl_forces(a.model, q, link.force, link.tmax)
    ph["tof_" * k] = propagation_sign(a) * dt
    ph["tau_" * k] = Float64.(ph["tau_" * k])
    ph["control_" * k] = msjl_flat(u, link.layout)
    if uses_throttle(a.model)
        ph["control_formulation"] = Dynamics.RELAXED
        ph["massflow_model"] = "native"
        ph["effective_dm_eps"] = 0.
        ph["native_control_" * k] = vec(q)
    elseif haskey(ph, "native_control_" * k)
        ph["native_control_" * k] = vec(throttle_controls(u, link.tmax))
    end
end

# Keep the resolved scale on restart even if it was initially inferred from
# a mass or time that changed during optimization.
function shooting_restart(c, traj)
    p = c.problem
    neq = 7 * length(p.phases) + length(get(c.extra, "epoch_target", []))
    length(traj.phases) == length(p.phases) && length(traj.p) == length(p.parameters) &&
        all(isfinite, traj.p) && length(traj.residual) == neq && all(isfinite, traj.residual) &&
        isfinite(traj.cost) || throw(ArgumentError("invalid shooting output"))
    b = physical_boundaries(p, traj.p)
    b.p == traj.parameters && b.states == traj.nodes && b.durations_s == traj.durations_s &&
        b.epoch_s == traj.epoch_s && all(isfinite, traj.epoch_s) ||
        throw(ArgumentError("boundaries or epochs differ from the output parameters"))
    traj.residual[7 * length(p.phases) + 1:end] == p.equalities(b) ||
        throw(ArgumentError("epoch residuals do not match the saved times"))
    # Leave input nodes and definitions unmodified and skip old histories.
    extra = copy(c.extra)
    extra["node"] = copy.(c.extra["node"])
    if !isempty(p.parameters)
        defs = Dict{String, Any}()
        for (var, value) in zip(p.parameters, traj.p)
            var.lower <= value <= var.upper || throw(ArgumentError("invalid value for $(var.name)"))
            name = string(var.name)
            defs[name] = merge(c.extra["parameter"][name], Dict("scale" => var.scale))
        end
        extra["parameter"] = defs
    end
    extra["epoch_s"] = traj.epoch_s[1]
    extra["lagrange_multiplier"] = msjl_vector(traj.λ, neq, "lagrange_multiplier")
    return extra
end

function check_arc_output(a, phase_traj, traj, i)
    scale = state_units(a.model)
    size(phase_traj.u_all) == size(a.controls) && phase_traj.p == traj.p && phase_traj.λ == traj.λ &&
        phase_traj.x_all[:, entrance(a, first(march(a)))] == traj.nodes[:, entrance(a, i)] ./ scale &&
        phase_traj.x_all[:, final_node(a)] .- traj.nodes[:, exit_node(a, i)] ./ scale == traj.residual[7i - 6:7i] ||
        throw(ArgumentError("arc $i does not match the boundaries, residual or control grid"))
    if !isnothing(phase_traj.policy)
        s = validate_policy(phase_traj.policy)
        s.method == :linearized && s.direction == a.direction && s.p == traj.p &&
            s.λ_ref == traj.λ && s.x_ref == phase_traj.x_all && s.u_ref == phase_traj.u_all ||
            throw(ArgumentError("policy for arc $i does not match the trajectory"))
    end
    return scale
end

"""Save a restartable MSJL guess, phase diagnostics, policy files and physical history."""
function save_msjl_phases(c, status, trace, traj::MultiPhaseTrajectory, directory)
    # traj.nodes (7 × nodes) — boundary states [km, km/s, kg] / 境界状態
    # traj.phases[i].x_all (7 × (N + 1)) — scaled arc states / 各弧の無次元状態
    ispath(directory) && throw(ArgumentError("choose a new output directory"))
    occursin(r"^(hddp-result\.toml|hddp-policy-\d+\.toml|thrust\.csv)$"i, c.filename) &&
        throw(ArgumentError("reserved MSJL filename"))
    p = c.problem
    extra = shooting_restart(c, traj)
    guess = deepcopy(c.guess)
    history = thrust_history(p, traj)
    for (i, j) in c.anchors
        ph = guess["phase"][i]
        ph["state_node"] = traj.nodes[:, j]
        ph["et_node"] = traj.epoch_s[j]
    end
    for (j, node) in enumerate(extra["node"])
        haskey(node, "state") && (node["state"] = traj.nodes[:, j])
    end
    diagnostics = Dict{String, Any}("status" => string(status), "objective" => traj.cost,
        "residual_inf_scaled" => norm(traj.residual, Inf), "residual" => traj.residual,
        "parameters" => Dict(string(k) => v for (k, v) in pairs(traj.parameters)),
        "epochs_s" => traj.epoch_s, "durations_s" => traj.durations_s,
        "accepted_updates" => haskey(trace, :update) ? count(values(trace, :update)) : 0,
        "mass_used_kg" => sum(history.mass_used_kg),
        "predicted_mass_used_kg" => sum(history.predicted_mass_used_kg),
        "coast_mass_loss_kg" => 0., "relaxation_gap_kg" => 0.,
        "mass_balance_error_kg" => sum(history.mass_used_kg - history.predicted_mass_used_kg),
        "max_thrust_N" => maximum(history.magnitude_N))
    if haskey(trace, :stationarity_gap)
        diagnostics["last_checked_gap"] = last(trace, :stationarity_gap)[2]
    end
    extra["diagnostics"] = diagnostics
    extra["history"] = Dict(string(k) => Dict("iteration" => it, "value" => v)
        for k in keys(trace) for (it, v) in (get(trace, k),))
    records = Dict{String, Any}[]
    offset = 0
    cost = 0.
    for (i, a) in enumerate(p.phases)
        link = c.bindings[i]
        phase_traj = traj.phases[i]
        scale = check_arc_output(a, phase_traj, traj, i)
        cost += stage_total(a, phase_traj.x_all, phase_traj.u_all)
        # A relaxed nonzero throttle can have zero delivered force. Only
        # a zero throttle counts as a coast for the four-control model.
        native = uses_throttle(a.model)
        m = a.model.params
        dt = traj.durations_s[i] / size(phase_traj.u_all, 2)
        for k in axes(phase_traj.u_all, 2)
            j = offset + k
            mag = history.magnitude_N[j]
            if iszero(native ? phase_traj.u_all[1, k] : mag)
                diagnostics["coast_mass_loss_kg"] += history.mass_used_kg[j]
            end
            if native
                slack = max(0., history.flow_equivalent_N[j] - mag)
                diagnostics["relaxation_gap_kg"] += dt * slack / (1000 * m.g0 * m.isp * m.tsf)
            end
        end
        offset += size(phase_traj.u_all, 2)
        export_arc!(guess["phase"][link.i], link, a, phase_traj, traj.durations_s[i])
        item = Dict{String, Any}("direction" => string(a.direction), "phase_index" => link.i,
            "et_s" => collect(range(traj.epoch_s[i], traj.epoch_s[i + 1]; length = size(phase_traj.x_all, 2))),
            "state_units" => ["km", "km", "km", "km/s", "km/s", "km/s", "kg"],
            "state_by_node" => [x .* scale for x in eachcol(phase_traj.x_all)],
            "match_error_physical" => phase_traj.x_all[:, final_node(a)] .* scale - traj.nodes[:, exit_node(a, i)])
        if !isnothing(phase_traj.policy)
            item["policy_file"] = "hddp-policy-$i.toml"
            item["policy_method"] = string(phase_traj.policy.method)
        end
        push!(records, item)
    end
    cost == traj.cost || throw(ArgumentError("objective differs from total fuel cost"))
    extra["trajectory"] = records
    paths = (; guess = joinpath(directory, c.filename), supplement = joinpath(directory, "hddp-result.toml"),
           thrust = joinpath(directory, "thrust.csv"))
    write_msjl_outputs(directory, paths, guess, extra, history)
    for (phase_traj, item) in zip(traj.phases, records)
        haskey(item, "policy_file") && save_policy_to_toml(phase_traj, joinpath(directory, item["policy_file"]))
    end
    return paths
end
