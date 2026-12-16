# Ordered MSJL arcs. Only free entries appear in w. Fixed values remain in the anchor.
# 時系列の各弧。固定値はアンカーに残し、自由成分だけを w に格納する。
const STATE_KEYS = ("x", "y", "z", "vx", "vy", "vz", "mass")
const LINK_GROUPS = Dict("position" => 1:3, "velocity" => 4:6, "mass" => 7:7, "time" => 8:8)

function check_msjl_keys(table, allowed, name)
    table isa AbstractDict || throw(ArgumentError("expected $name table"))
    for key in keys(table)
        key in allowed || throw(ArgumentError("unsupported $name key $key"))
    end
end

function msjl_flag(table, key, default = false)
    value = get(table, key, default)
    value isa Bool || throw(ArgumentError("$key must be boolean"))
    return value
end

function recursive_msjl_options(extra)
    solver = get(extra, "solver", Dict())
    check_msjl_keys(solver, ("algorithm", "max_minor_iter", "record_policy", "tol_feasible",
        "tol_stationarity", "tol_optimal", "trust_region", "sigma", "k_sigma", "safeguards",
        "scaling", "cyclic_boundary", "storage", "active_tol"), "solver")
    get(solver, "algorithm", "") == "recursive_hddp" ||
        throw(ArgumentError("phase tables require solver.algorithm = recursive_hddp"))
    settings = (;)
    for (key, value) in solver
        key in ("algorithm", "trust_region", "storage") && continue
        k = key == "sigma" ? :σ : key == "k_sigma" ? :kσ : Symbol(key)
        v = key in ("scaling", "cyclic_boundary") ? Symbol(value) : value
        settings = merge(settings, NamedTuple{(k,)}((v,)))
    end
    storage = Symbol(get(solver, "storage", "store"))
    return msjl_tolerances(extra, (; settings..., workspace = HDDPWorkspace(; storage)))
end

function msjl_link(item, i, a)
    check_msjl_keys(item, ("from", "to", "continuity", "position_km", "velocity_km_s",
        "mass_kg", "time_s", "match_state"), "link")
    get(item, "from", nothing) === i && get(item, "to", nothing) === i + 1 ||
        throw(ArgumentError("links must be ordered from i to i+1"))
    names = get(item, "continuity", nothing)
    names isa Vector && !isempty(names) && all(haskey(LINK_GROUPS, k) for k in names) &&
        allunique(names) || throw(ArgumentError("invalid or duplicate continuity group"))
    scale(key, base) = msjl_positive(get(item, key, base), key)
    scales = [fill(scale("position_km", a.scale[1]), 3); fill(scale("velocity_km_s", a.scale[4]), 3);
              scale("mass_kg", a.scale[7]); scale("time_s", a.model.params.tsf)]
    indices = Int[j for name in names for j in LINK_GROUPS[name] if j <= 7]
    match = haskey(item, "match_state") ? msjl_vector(item["match_state"], 7, "match_state") : nothing
    return (; indices, time = "time" in names, scales, match)
end

function msjl_arc(config, guess, extra, spec, i)
    check_msjl_keys(spec, ("phase_index", "direction", "free_epoch", "free_duration",
        "free_initial_mass", "free_terminal_mass", "free_anchor_state", "optimize_controls",
        "epoch_bounds_s", "duration_bounds_s", "mass_bounds_kg", "u_scale", "w_scale",
        "lambda_scale", "lagrange_multiplier", "dynamics", "target_duration_s",
        "target_mass_kg"), "phase")
    get(spec, "phase_index", i) === i || throw(ArgumentError("phases must be in chronological order"))
    direction = get(spec, "direction", "")
    direction in ("forward", "backward") || throw(ArgumentError("invalid phase direction"))
    forward = direction == "forward"
    side, other = forward ? ("fwd", "back") : ("back", "fwd")
    ph = guess["phase"][i]
    all(isempty(get(ph, key * other, [])) for key in ("control_", "native_control_", "tau_")) &&
        get(ph, "tof_" * other, 0.) == 0 || throw(ArgumentError("one signed arc per MSJL phase required"))
    x = msjl_vector(ph["state_node"], 7, "state_node")
    norm(x[1:3]) > 0 && x[7] > 0 || throw(ArgumentError("invalid anchor position or mass"))
    et, tof = msjl_vector([ph["et_node"], ph["tof_" * side]], 2, "epoch and flight time")
    T = msjl_positive(forward ? tof : -tof, "signed duration")
    n = msjl_grid(ph, "tau_" * side)
    local_extra = haskey(spec, "dynamics") ? merge(extra, Dict("dynamics" => spec["dynamics"])) : extra
    a = msjl_model(config, config["phase"][i], local_extra, T, n, zeros(6))
    native = uses_throttle(a.model)
    u, layout = msjl_thrust(ph, n, a.tmax; native, key = "control_" * side)
    native || (u ./= a.force)
    forward || reverse!(u; dims = 2)
    # q = [et, T, r, v, m] in physical units. w stores selected scaled values.
    # 時刻・時間 [s]、位置 [km]、速度 [km/s]、質量 [kg]。w は各基準量で割る。
    q = [et; T; x]
    units = [a.model.params.tsf; a.model.params.tsf; a.scale]
    free = [msjl_flag(spec, "free_epoch"), msjl_flag(spec, "free_duration"), falses(7)...]
    state = get(spec, "free_anchor_state", [])
    state isa Vector && all(k -> k in STATE_KEYS, state) && allunique(state) ||
        throw(ArgumentError("invalid free_anchor_state"))
    for name in state
        free[2 + findfirst(==(name), STATE_KEYS)] = true
    end
    mi, mf = msjl_flag(spec, "free_initial_mass"), msjl_flag(spec, "free_terminal_mass")
    (forward ? mf : mi) && throw(ArgumentError("free mass must refer to the anchored end of this arc"))
    free[9] |= mi || mf
    lo, hi = fill(-Inf, 9), fill(Inf, 9)
    lo[2] = lo[9] = eps(Float64)
    for (j, key) in ((1, "epoch_bounds_s"), (2, "duration_bounds_s"), (9, "mass_bounds_kg"))
        haskey(spec, key) || continue
        lo[j], hi[j] = msjl_vector(spec[key], 2, key)
        free[j] && (j == 1 || lo[j] > 0) && lo[j] < hi[j] ||
            throw(ArgumentError("invalid bounds or fixed variable for $key"))
    end
    idx = findall(free)
    names = ["epoch"; "duration"; collect(STATE_KEYS)][idx]
    return (; a..., i, spec, side, forward, direction = Symbol(direction), q, units, idx, names, n,
            layout, u, w = q[idx] ./ units[idx], lower = lo[idx] ./ units[idx], upper = hi[idx] ./ units[idx])
end

function anchor(a, w)
    # Keep dual numbers in all free components / 自由成分では自動微分の型を維持する。
    q = Vector{promote_type(Float64, eltype(w))}(a.q)
    for (j, k) in enumerate(a.idx)
        q[k] = w[j] * a.units[k]
    end
    return q
end

function attach_match(a, link)
    # A backward arc starts physically at its propagated exit. Expose its early
    # state to the previous boundary via w, and enforce the matching rows here.
    # 逆弧の時間始点は伝播の出口。前相から参照する接続点を w に追加し、出口と結ぶ。
    ids = isnothing(link) || a.forward ? Int[] : link.indices
    if isempty(ids)
        !isnothing(link) && !isnothing(link.match) && throw(ArgumentError("unused match_state"))
        return (; a..., match_indices = ids)
    end
    match = link.match
    if isnothing(match)
        F = TwoBodyMap(a.model, a.n; duration_s = a.q[2], direction = a.direction)
        x = a.q[3:9] ./ a.scale
        for k in a.n:-1:1
            x = F(x, a.u[:, k], a.w, k)
        end
        match = x .* a.scale
    end
    names = [a.names; ["match_" * STATE_KEYS[k] for k in ids]]
    w = [a.w; match[ids] ./ a.scale[ids]]
    lower = [a.lower; [k == 7 ? eps(Float64) : -Inf for k in ids]]
    upper = [a.upper; fill(Inf, length(ids))]
    return (; a..., w, names, lower, upper, match_indices = ids)
end

match_values(a, w) = w[length(a.idx)+1:end] .* a.scale[a.match_indices]

function link_residual(a, b, incoming, outgoing, x, w, xn, wn)
    # x is the propagated exit, xn the next anchor, both in their own model units.
    # x は伝播出口、xn は次相アンカー。照合前にそれぞれを物理単位へ戻す。
    incoming_rows = isempty(a.match_indices) ? eltype(x)[] :
        (x[a.match_indices] .* a.scale[a.match_indices] - match_values(a, w)) ./
            incoming.scales[a.match_indices]
    isnothing(outgoing) && return incoming_rows
    ids = outgoing.indices
    qa, qb = anchor(a, w), anchor(b, wn)
    left = a.forward ? x[ids] .* a.scale[ids] : qa[2 .+ ids]
    right = b.forward ? xn[ids] .* b.scale[ids] : match_values(b, wn)
    ψ = [incoming_rows; (left - right) ./ outgoing.scales[ids]]
    outgoing.time || return ψ
    δt = (qa[1] - qb[1]) + (a.forward ? qa[2] : 0.) + (b.forward ? 0. : qb[2])
    return [ψ; δt / outgoing.scales[8]]
end

function msjl_hddp_phase(a, b, incoming, outgoing, cmf)
    initial(w) = anchor(a, w)[3:9] ./ a.scale
    dynamics = TwoBodyMap(a.model, a.n; duration_s = w -> anchor(a, w)[2], direction = a.direction)
    equalities(x, w, xn, wn) = link_residual(a, b, incoming, outgoing, x, w, xn, wn)
    # Positive propellant cost also for reverse integration / 時間順に消費質量 [kg] を評価。
    targets = [(j, msjl_positive(a.spec[key], key)) for (j, key) in
               ((2, "target_duration_s"), (9, "target_mass_kg")) if haskey(a.spec, key)]
    all(t -> first(t) in a.idx, targets) || throw(ArgumentError("target requires a free variable"))
    function phase_cost(x, w, xn, wn)
        q = anchor(a, w)
        J = cmf * (a.forward ? 1 : -1) * (q[9] - x[7] * a.scale[7])
        for (j, target) in targets
            J += ((q[j] - target) / a.units[j])^2
        end
        return J
    end
    nc = length(a.match_indices) + (isnothing(outgoing) ? 0 : length(outgoing.indices) + outgoing.time)
    field(name, default) = msjl_vector(get(a.spec, name, default), length(default), name)
    λ = field("lagrange_multiplier", zeros(nc))
    bounds = native_bounds(a.model)
    if !msjl_flag(a.spec, "optimize_controls", true)
        bounds = merge(bounds, (; u_lower = a.u, u_upper = a.u))
    end
    return HDDPPhase(a.u; initial, dynamics, equalities, phase_cost, a.direction, a.w, λ, bounds...,
        w_lower = a.lower, w_upper = a.upper, u_scale = field("u_scale", ones(size(a.u, 1))),
        w_scale = field("w_scale", ones(length(a.w))), λ_scale = field("lambda_scale", ones(nc)))
end

function recursive_msjl_case(config, guess, extra, filename)
    specs = get(extra, "phase", [])
    links = get(extra, "link", [])
    n = length(specs)
    specs isa Vector && links isa Vector && n > 0 && n == length(config["phase"]) ==
        length(guess["phase"]) && length(links) == n - 1 ||
        throw(ArgumentError("expected one spec per phase and one link per consecutive pair"))
    check_msjl_keys(extra, ("phase", "link", "solver", "center_id", "target_frame", "gm_km3_s2",
        "control_formulation", "cmf", "dynamics", "trust_region", "optimality", "quality",
        "diagnostics", "trajectory", "history"), "recursive HDDP supplement")
    options = recursive_msjl_options(extra)
    cmf = only(msjl_vector([get(extra, "cmf", .05)], 1, "cmf"))
    cmf >= 0 || throw(ArgumentError("cmf must be nonnegative"))
    raw = [msjl_arc(config, guess, extra, spec, i) for (i, spec) in enumerate(specs)]
    connections = [msjl_link(link, i, raw[i]) for (i, link) in enumerate(links)]
    incoming(i) = i == 1 ? nothing : connections[i - 1]
    arcs = [attach_match(a, incoming(i)) for (i, a) in enumerate(raw)]
    phases = [msjl_hddp_phase(a, arcs[mod1(i + 1, n)], incoming(i),
                              i == n ? nothing : connections[i], cmf) for (i, a) in enumerate(arcs)]
    return (; problem = RecursiveHDDP(phases), options, arcs, connections, guess, extra, filename)
end
