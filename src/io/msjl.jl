export load_msjl_case, save_msjl_result

# MSJL stores physical Cartesian thrust in N. Older inputs concatenate the
# three component histories. save_low_thrust_solution uses vec(3×N) instead.
function msjl_vector(a, n, name)
    a isa AbstractVector && length(a) == n &&
        all(x -> x isa Real && !(x isa Bool) && isfinite(x), a) ||
        throw(ArgumentError("$name must contain $n finite numbers"))
    return Float64.(a)
end

function msjl_positive(x, name)
    x isa Real && !(x isa Bool) && isfinite(x) && x > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return Float64(x)
end

function msjl_cartesian(phase, key, n)
    raw = get(phase, key, nothing)
    raw isa AbstractVector || throw(ArgumentError("expected an array for $key"))
    layout = get(phase, "physical_control_layout", "component_major")
    layout in ("component_major", "column_major") ||
        throw(ArgumentError("unknown physical_control_layout: $layout"))
    if raw isa AbstractVector && !isempty(raw) && first(raw) isa AbstractVector
        length(raw) == 3 || throw(ArgumentError("expected three Cartesian rows"))
        u = permutedims(hcat([msjl_vector(r, n, "$key row") for r in raw]...))
    else
        flat = msjl_vector(raw, 3n, key)
        u = layout == "column_major" ? reshape(flat, 3, n) : permutedims(reshape(flat, n, 3))
    end
    return u, layout
end

# Julia TOML reads an array of arrays as Vector{Any}. The reference MSJL
# reader then treats it as a flat array and miscounts the intervals. Accept
# three-row inputs but write a flat Float64 vector in the phase's axis order.
msjl_flat(u, layout) = layout == "column_major" ? vec(u) : vec(permutedims(u))

function msjl_control_pair(phase, key, n, tmax; native, preserve_slack = false)
    u, layout = msjl_cartesian(phase, key, n)
    all(v -> norm(v) <= tmax * (1 + 8 * eps()), eachcol(u)) ||
        throw(ArgumentError("initial thrust exceeds Tmax"))
    form = get(phase, "control_formulation", Dynamics.CARTESIAN)
    native_key = "native_" * key
    if form == Dynamics.RELAXED
        haskey(phase, native_key) || throw(ArgumentError("missing $native_key"))
        q = reshape(msjl_vector(phase[native_key], 4n, native_key), 4, n)
        for (a, b) in zip(eachcol(q), eachcol(u))
            throttle_feasible(a, 8 * eps()) && 0 <= a[1] <= 1 ||
                throw(ArgumentError("invalid native throttle or direction"))
            if !native && !preserve_slack && !iszero(a[1]) && !isapprox(norm(a[2:4]), 1; atol = 1e-9)
                throw(ArgumentError("select magnitude_relaxed_direction to retain a slack direction"))
            end
            isapprox(tmax * a[1] * a[2:4], b; rtol = 1e-10, atol = 1e-14 * tmax) ||
                throw(ArgumentError("native and physical thrust disagree in $key"))
        end
        return u, q, layout
    elseif form != Dynamics.CARTESIAN || haskey(phase, native_key)
        throw(ArgumentError("unsupported or ambiguous control_formulation"))
    end
    return u, native ? throttle_controls(u, tmax) : Float64[], layout
end

function msjl_thrust(phase, n, tmax; native = false, key = "control_fwd")
    u, q, layout = msjl_control_pair(phase, key, n, tmax; native)
    return native ? q : u, layout
end

# The formulation tag applies to both time directions. Preserve the physical
# backward arc, including a nonuniform grid, when converting its storage.
function msjl_backward(phase, tmax, native)
    back = get(phase, "control_back", [])
    grid = get(phase, "tau_back", [])
    back isa AbstractVector && grid isa AbstractVector &&
        get(phase, "native_control_back", []) isa AbstractVector ||
        throw(ArgumentError("expected arrays for backward controls and grid"))
    if haskey(phase, "tof_back")
        value = phase["tof_back"]
        values = value isa AbstractVector ? value : [value]
        msjl_vector(values, length(values), "tof_back")
    end
    if isempty(back) && isempty(grid)
        isempty(get(phase, "native_control_back", [])) ||
            throw(ArgumentError("native backward controls without a grid"))
        return Float64[], Float64[], Float64[]
    end
    n = length(grid) - 1
    n > 0 && !isempty(back) || throw(ArgumentError("invalid backward grid or controls"))
    tau = msjl_vector(grid, n + 1, "tau_back")
    first(tau) == 0 && last(tau) == 1 && all(>(0), diff(tau)) ||
        throw(ArgumentError("tau_back must increase strictly from 0 to 1"))
    # MSJL reads native_control_back preferentially even when HDDP solves a
    # Cartesian forward arc. Validate both fields without normalizing the
    # backward direction, since that arc is preserved and never optimized.
    u, q, layout = msjl_control_pair(phase, "control_back", n, tmax; native, preserve_slack = true)
    return tau, msjl_flat(u, layout), vec(q)
end

# Keep offsets in MSJL metadata as strings. Julia's TOML parser does not
# support bare offset datetimes. Do not rewrite quoted strings or comments.
function msjl_toml(path)
    raw = read(path, String)
    datetime = r"(?m)^(\s*[\w.-]+\s*=\s*)(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d+)?[+-]\d\d:\d\d)(?=\s*(?:#|$))"
    return TOML.parse(replace(raw, datetime => s"\1\"\2\""))
end

function msjl_options(d)
    allowed = ("max_minor_iter", "tol_feasible", "tol_optimal", "is_silent",
        "trust_region", "forward", "backward", "recursive", "throttle_step", "record_policy")
    all(k -> k in allowed, keys(d)) || throw(ArgumentError("unknown HDDP solver option"))
    for k in ("tol_feasible", "tol_optimal")
        haskey(d, k) && msjl_positive(d[k], k)
    end
    n = get(d, "max_minor_iter", 1)
    n isa Integer && !(n isa Bool) && n >= 0 || throw(ArgumentError("invalid max_minor_iter"))
    get(d, "record_policy", true) isa Bool || throw(ArgumentError("record_policy must be boolean"))
    return dict2namedtuple(d)
end

function msjl_grid(phase, key; uniform = true)
    get(phase, key, nothing) isa AbstractVector ||
        throw(ArgumentError("expected an array for $key"))
    n = length(phase[key]) - 1
    n >= 1 || throw(ArgumentError("a control grid is required"))
    tau = msjl_vector(phase[key], n + 1, key)
    first(tau) == 0 && last(tau) == 1 && all(>(0), diff(tau)) ||
        throw(ArgumentError("$key must increase strictly from 0 to 1"))
    !uniform || all(t -> isapprox(t, 1 / n; rtol = 1e-9), diff(tau)) ||
        throw(ArgumentError("$key must be uniform from 0 to 1"))
    return n
end

function msjl_model(config, cfg, extra, tof, n, target)
    # lsf [km], tsf [s], msf [kg] — model scales / 長さ・時間・質量の基準量
    # force [N] — 1000 converts km to m / km から m への換算を含む力の基準量
    aux = merge_recursive(dict2namedtuple(get(config, "auxdata", Dict())),
                          dict2namedtuple(get(cfg, "auxdata", Dict())))
    get(aux, :nx, 6) == 7 || throw(ArgumentError("expected a seven-state low-thrust phase"))
    formulation = get(aux, :control_formulation, "magnitude_relaxed_direction")
    (formulation == "magnitude_relaxed_direction" ||
        (formulation == "cartesian" && get(aux, :nu, 0) == 3)) ||
        throw(ArgumentError("unsupported MSJL control dimension or formulation"))
    flow = get(aux, :massflow_model, "native")
    flow in ("native", "physical_norm") || throw(ArgumentError("unknown massflow_model"))
    # Keep legacy HDDP inputs Cartesian unless the MSJL configuration or
    # the supplement explicitly requests the native four-variable law.
    default = haskey(aux, :control_formulation) && flow == "native" ?
        formulation : Dynamics.CARTESIAN
    control_formulation = Dynamics.control_formulation(get(extra, "control_formulation", default))
    native = control_formulation == Dynamics.RELAXED
    native && flow != "native" &&
        throw(ArgumentError("four-control HDDP requires massflow_model = native"))
    dyn = cfg["dynamics"]
    center = aux.id_center
    center == extra["center_id"] && aux.ref_frame == extra["target_frame"] ||
        throw(ArgumentError("HDDP target frame or central body differs from MSJL"))
    aux.ref_frame in ("J2000", "ECLIPJ2000") || throw(ArgumentError("expected an inertial frame"))
    kind = lowercase(dyn["model"])
    kind in ("2bp", "two_body") && formulation != "cartesian" &&
        throw(ArgumentError("MSJL 2bp requires cartesian controls"))
    (kind in ("2bp", "two_body") || (kind == "nbp" && dyn["nbp"]["list_bodies"] == [center])) ||
        throw(ArgumentError("only two-body gravity about id_center is supported"))
    !haskey(dyn, "flyby") || get(dyn["flyby"], "state", "") == "rv_inertial" ||
        throw(ArgumentError("flyby state must be inertial position and velocity"))
    lsf = msjl_positive(aux.scaling.lsf, "lsf")
    tsf = msjl_positive(aux.scaling.tsf, "tsf")
    msf = msjl_positive(aux.scaling.msf, "msf")
    scale = [fill(lsf, 3); fill(lsf / tsf, 3); msf]
    force = msjl_positive(1000 * msf * lsf / tsf^2, "force scale")
    tmax = msjl_positive(aux.engine.Tmax, "Tmax")
    # MSJL selects the gravity model. HDDP selects its propagation independently.
    # MSJL の重力モデルと HDDP の伝播方式を分け、指定の衝突を検出する。
    modes = Symbol[]
    for table in (get(config, "dynamics", Dict()), dyn)
        haskey(table, "propagation") && push!(modes, propagation_name(table["propagation"]))
    end
    haskey(extra, "dynamics") && push!(modes, dynamics_settings(extra["dynamics"]).propagation)
    length(unique(modes)) <= 1 || throw(ArgumentError("conflicting propagation settings"))
    propagation = isempty(modes) ? :continuous_thrust : first(modes)
    common = (; lsf, tsf, msf,
        μ = msjl_positive(extra["gm_km3_s2"], "gm_km3_s2") * tsf^2 / lsf^3,
        g0 = msjl_positive(aux.g0, "g0"), isp = msjl_positive(aux.engine.Isp, "Isp") / tsf,
        control_formulation, dm_eps = get(aux, :dm_eps, 1e-7),
        max_thrust = tmax / force)
    model = if haskey(extra, "fixed_angle")
        propagation == :sundman || throw(ArgumentError("fixed_angle requires sundman propagation"))
        msjl_angular_model(common, extra)
    else
        TwoBodyProblem(; common..., propagation, Δt = tof / n / tsf,
            xf_target = target ./ scale[1:6],
            cxf = msjl_vector(get(extra, "cxf", [10, 10, 10, 100, 100, 100]), 6, "cxf"),
            cmf = only(msjl_vector([get(extra, "cmf", 0.05)], 1, "cmf")))
    end
    return (; model, scale, force, tmax, formulation, flow)
end

"""
    load_msjl_case(config_file, guess_file, supplement_file)

Build a forward arc with phase_index (fixed time or fixed_angle), or use
solver.algorithm = "recursive_hddp" and ordered phase/link tables to build
a RecursiveHDDP with signed arcs. See examples/missions/README.md for units and scope.
"""
function load_msjl_case(config_file, guess_file, supplement_file)
    # x (7) [km, km/s, kg], et, tof [s] — MSJL inputs before scaling / 無次元化前の初期状態・時刻・飛行時間
    config = msjl_toml(config_file)
    guess = msjl_toml(guess_file)
    extra = TOML.parsefile(supplement_file)
    if haskey(extra, "phase") || haskey(extra, "link") || haskey(get(extra, "solver", Dict()), "algorithm")
        return recursive_msjl_case(config, guess, extra, basename(guess_file))
    end
    i = extra["phase_index"]
    i isa Integer && !(i isa Bool) && 1 <= i <= length(guess["phase"]) == length(config["phase"]) ||
        throw(ArgumentError("phase_index or number of phases does not match"))
    cfg, phase = config["phase"][i], guess["phase"][i]
    x = msjl_vector(phase["state_node"], 7, "state_node")
    x[7] > 0 && norm(x[1:3]) > 0 || throw(ArgumentError("invalid mass or position"))
    et = only(msjl_vector([phase["et_node"]], 1, "et_node"))
    tof = msjl_positive(phase["tof_fwd"], "tof_fwd")
    angular = haskey(extra, "fixed_angle")
    n = msjl_grid(phase, "tau_fwd"; uniform = !angular)
    target = angular ? nothing : msjl_vector(extra["target_rv"], 6, "target_rv")
    (; model, scale, force, tmax, formulation, flow) = msjl_model(config, cfg, extra, tof, n, target)
    native = uses_throttle(model)
    thrust, layout = msjl_thrust(phase, n, tmax; native)
    tau_back, control_back, native_back = msjl_backward(phase, tmax, native)
    p = get(extra, "static_param", Float64[])
    nc = model.num_phase_constraints
    data = Dict("phase" => [Dict("state_node" => x ./ scale,
        "control_fwd" => collect(eachrow(native ? thrust : thrust ./ force)),
        "lagrange_multiplier" => msjl_vector(get(extra, "lagrange_multiplier", zeros(nc)), nc, "lagrange_multiplier"),
        "static_param" => msjl_vector(p, length(p), "static_param"))])
    options = msjl_options(get(extra, "solver", Dict()))
    options = msjl_tolerances(extra, options)
    return (; problem = HDDP(model, data), options, guess, extra, i, et, tof, formulation, flow,
        scale, force, tmax, layout, tau_back, control_back, native_back, filename = basename(guess_file))
end

function msjl_tolerances(extra, options)
    trust = trust_table(extra)
    if !isnothing(trust)
        trust isa AbstractDict || throw(ArgumentError("expected [trust_region]"))
        options = merge(options, (; trust_region = trust_region_settings(trust)))
    end
    if haskey(extra, "optimality")
        table = extra["optimality"]
        table isa AbstractDict || throw(ArgumentError("expected [optimality]"))
        options = merge(options, (; optimality = optimality_settings(table)))
    end
    if haskey(extra, "quality")
        quality = tolerance_table(extra["quality"], :quality, QUALITY_KEYS)
        options = merge(options, (; quality))
    end
    return options
end

function msjl_forces(model, controls, force, tmax)
    # controls (nu × N) — model commands / モデル単位の指令
    # Return physical thrust (3 × N) [N] / 戻り値は各区間の物理推力3成分
    if uses_throttle(model)
        all(a -> 0 <= a[1] <= 1 && throttle_feasible(a, 8 * eps()), eachcol(controls)) ||
            throw(ArgumentError("invalid output throttle or direction"))
    end
    u = cartesian_thrust(model, controls) .* force
    all(v -> norm(v) <= tmax * (1 + 8 * eps()), eachcol(u)) ||
        throw(ArgumentError("nonfinite or out-of-bounds output thrust"))
    # Leave headroom for roundoff in the MSJL reader's strict Tmax check.
    for v in eachcol(u)
        norm(v) > tmax && (v .*= prevfloat(tmax) / norm(v))
    end
    return u
end

# Patch only the selected forward arc. Recompute both representations when
# MSJL stores native controls, as MSJL preferentially reads the native values.
function msjl_updated_guess(c, traj)
    model = c.problem.model
    size(traj.u_all) == (c.problem.nᵤ, c.problem.n_stage) &&
        size(traj.x_all) == (7, c.problem.n_stage + 1) && traj.x_all[:, 1] == c.problem.x0 ||
        throw(ArgumentError("result grid or initial state does not match the selected phase"))
    all(isfinite, traj.x_all) && all(>(0), traj.x_all[7, :]) ||
        throw(ArgumentError("invalid trajectory or mass"))
    u = msjl_forces(model, traj.u_all, c.force, c.tmax)
    result = deepcopy(c.guess)
    phase = result["phase"][c.i]
    phase["control_fwd"] = msjl_flat(u, c.layout)
    # The reference reader discards grids with integer or mixed TOML types.
    phase["tau_fwd"] = Float64.(phase["tau_fwd"])
    if !isempty(c.tau_back)
        phase["tau_back"] = copy(c.tau_back)
        phase["control_back"] = copy(c.control_back)
    end
    if uses_throttle(model)
        phase["control_formulation"] = Dynamics.RELAXED
        phase["massflow_model"] = "native"
        phase["effective_dm_eps"] = 0.0
        phase["native_control_fwd"] = vec(copy(traj.u_all))
        phase["native_control_back"] = copy(c.native_back)
    elseif haskey(phase, "native_control_fwd")
        q = reshape(Float64.(phase["native_control_fwd"]), 4, :)
        for (a, v) in zip(eachcol(q), eachcol(u))
            mag = norm(v)
            a[1] = mag / c.tmax
            if mag > 0
                a[2:4] .= v ./ mag
            end
        end
        phase["native_control_fwd"] = vec(q)
    end
    return result
end

function msjl_diagnostics(c, status, trace, traj, history = thrust_history(c.problem.model, traj))
    model = c.problem.model
    # A restart may contain all previous histories. Only replace top-level keys.
    out = copy(c.extra)
    out["lagrange_multiplier"] = msjl_vector(traj.λ, model.num_phase_constraints, "lagrange_multiplier")
    out["static_param"] = msjl_vector(traj.p, c.problem.nₚ, "static_param")
    r = phase_constraint_func(model, traj.x_all[:, end], traj.p)
    native = uses_throttle(model)
    out["control_formulation"] = model.params.control_formulation
    mode = propagation_mode(model)
    out["dynamics"] = Dict("propagation" => string(mode))
    magnitudes = history.magnitude_N
    h = history.flow_equivalent_N
    used = history.mass_used_kg
    mass = (traj.x_all[7, 1] - traj.x_all[7, end]) * model.params.msf
    predicted = sum(history.predicted_mass_used_kg)
    coast = native ? iszero.(traj.u_all[1, :]) : iszero.(magnitudes)
    dt = model isa AngularModel ? diff(history.elapsed_s) : c.tof / length(h)
    factor = dt ./ (1000 * model.params.g0 * model.params.isp * model.params.tsf)
    # Compare both flow choices at the same interval entry mass / 同じ区間入口質量で消費差を計算
    gap = factor .* max.(0., h .- magnitudes)
    if native && mode == :impulse_kepler
        m = traj.x_all[7, 1:end-1] .* model.params.msf
        gap .= -m .* exp.(-factor .* magnitudes ./ m) .* expm1.(-gap ./ m)
    end
    out["thrust"] = Dict{String, Any}(
        "interpretation" => mode == :impulse_kepler ? "equivalent_interval_force" : "constant_inertial_force",
        "frame" => c.extra["target_frame"],
        "center_id" => c.extra["center_id"],
        "elapsed_s" => history.elapsed_s,
        "components_N" => collect.(eachcol(history.components_N)),
        "magnitude_N" => magnitudes,
        "flow_equivalent_N" => h,
        "mass_used_kg" => used,
        "predicted_mass_used_kg" => history.predicted_mass_used_kg)
    if native
        out["thrust"]["throttle"] = traj.u_all[1, :]
        out["thrust"]["direction_norm"] = norm.(eachcol(traj.u_all[2:4, :]))
    end
    # Include any running barrier at the returned nodes, even without a trace.
    # 返却点の目的関数。交点半径を制約する例の区間バリアも含む。
    running = sum(stage_cost_func(model, traj.x_all, traj.u_all, NaN, traj.p))
    out["diagnostics"] = Dict{String, Any}(
        "status" => string(status),
        "termination_reason" => string(traj.termination_reason),
        "failure_reason" => string(traj.failure_reason),
        "quality" => string(traj.quality),
        "second_order" => string(traj.second_order),
        "scope" => "selected_forward_arc",
        "propagation" => string(mode),
        "mass_update" => mode == :impulse_kepler ? "exponential_entry_mass" : "integrated_flow",
        "time_grid" => model isa AngularModel ? "fixed_angle" : "fixed_seconds",
        "msjl_control_formulation" => c.formulation,
        "msjl_massflow_model" => c.flow,
        "hddp_dm_eps" => model.params.dm_eps,
        "hddp_control_formulation" => model.params.control_formulation,
        "hddp_massflow_model" => native ? "native" : "physical_norm",
        "method" => string(traj.method),
        "step_method" => isempty(keys(trace)) ? "none" : "hddp",
        "mass_used_kg" => mass,
        "predicted_mass_used_kg" => predicted,
        "mass_balance_error_kg" => mass - predicted,
        "coast_mass_loss_kg" => sum(used[coast]),
        "relaxation_gap_kg" => native ? sum(gap) : 0.0,
        "cost" => running + phase_cost_func(model, traj.x_all[:, end], traj.p),
        "residual_inf_scaled" => norm(r, Inf),
        "residual_scaled" => r,
        "duration_s" => last(history.elapsed_s),
        "max_thrust_N" => maximum(magnitudes),
        "accepted_updates" => haskey(trace, :update) ? count(values(trace, :update)) : 0)
    if model isa AngularModel
        out["diagnostics"]["residual_names"] = angular_residual_names(model)
    else
        out["diagnostics"]["residual_rv"] = r .* c.scale[1:6]
    end
    # Only returned_point describes this trajectory. The last test may precede an update.
    # 返却点の検査値と、更新前に調べた最後の履歴を分けて保存する。
    for (key, table) in (("quality_tolerances", traj.quality_tolerances),
                         ("criteria", traj.criteria), ("returned_point", traj.optimality))
        isnothing(table) && continue
        out["diagnostics"][key] = Dict(string(k) => v for (k, v) in pairs(table))
    end
    if haskey(trace, :acceptance_rule)
        out["diagnostics"]["acceptance_rule"] = last(trace, :acceptance_rule)[2]
    end
    if haskey(trace, :stationarity)
        out["diagnostics"]["recursion"] = traj.method == :recursive_hddp ? "part1" : "legacy"
        out["diagnostics"]["last_stationarity"] = last(trace, :stationarity)[2]
        out["diagnostics"]["tested_iteration"] = last(trace, :stationarity)[1]
        out["diagnostics"]["optimality_reference"] = "before_trial"
        out["diagnostics"]["last_test"] = Dict(string(k) => last(trace, k)[2] for k in OPTIMALITY_KEYS)
    end
    out["trajectory"] = Dict(
        "et_s" => c.et .+ history.elapsed_s,
        "state_units" => ["km", "km", "km", "km/s", "km/s", "km/s", "kg"],
        "state_by_node" => [x .* c.scale for x in eachcol(traj.x_all)])
    out["history"] = Dict(string(k) => Dict("iteration" => it, "value" => v)
        for k in keys(trace) for (it, v) in (get(trace, k),))
    return out
end

"""
    save_msjl_result(case, status, trace, trajectory, directory)

Write the MSJL guess under its original basename and a restartable
`hddp-result.toml` with states and diagnostics, and a physical `thrust.csv`
to a **new** directory.
The status refers to the selected arc only, not to the full MSJL mission.
"""
function save_msjl_result(c, status, trace, traj::Trajectory, directory)
    status == traj.status || throw(ArgumentError("status does not match the returned trajectory"))
    isempty(traj.x_all) && throw(ArgumentError("no propagated trajectory to save"))
    if haskey(trace, :stationarity_gap) || (!isnothing(traj.policy) && traj.policy.method != :hddp)
        throw(ArgumentError("use the originating solver to save comparison results"))
    end
    return write_msjl_result(msjl_diagnostics, c, status, trace, traj, directory)
end

function write_msjl_result(diagnostics, c, status, trace, traj, directory)
    # traj.x_all (7 × (N + 1)) — scaled states / 無次元状態
    # traj.u_all (nu × N) — Cartesian or throttle and direction / 直交3成分またはスロットルと方向
    lowercase(c.filename) in ("hddp-result.toml", "hddp-policy.toml", "thrust.csv", "states.csv",
        "convergence.csv", "figures") && throw(ArgumentError("reserved guess filename"))
    guess = msjl_updated_guess(c, traj)
    history = thrust_history(c.problem.model, traj)
    if c.problem.model isa AngularModel
        set_msjl_clock!(guess["phase"][c.i], history.elapsed_s)
    end
    supplement = diagnostics(c, status, trace, traj, history)
    files = (; guess = joinpath(directory, c.filename), supplement = joinpath(directory, "hddp-result.toml"))
    if !isnothing(traj.policy)
        validate_policy(traj.policy)
        supplement["diagnostics"]["policy_file"] = "hddp-policy.toml"
        supplement["diagnostics"]["policy_method"] = string(traj.policy.method)
    end
    write_msjl_outputs(directory, files, guess, supplement, history)
    if diagnostics === msjl_diagnostics
        times = supplement["trajectory"]["et_s"]
        write_state_csv(joinpath(directory, "states.csv"), [(; index = c.i, times, states = traj.x_all .* c.scale)])
        write_convergence(joinpath(directory, "convergence.csv"), trace)
    end
    isnothing(traj.policy) || save_policy_to_toml(traj, joinpath(directory, "hddp-policy.toml"))
    return files
end

# Stream each record directly. Do not retain another pair of serialized
# trajectory strings in memory alongside the output data.
function write_msjl_outputs(directory, files, guess, supplement, history)
    mkdir(directory)
    for (file, data) in ((files.guess, guess), (files.supplement, supplement))
        open(io -> TOML.print(io, data; sorted = true), file, "w")
    end
    write_thrust_history(history, joinpath(directory, "thrust.csv"))
end
