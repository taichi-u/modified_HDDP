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

function msjl_thrust(phase, n, tmax)
    raw = phase["control_fwd"]
    layout = get(phase, "physical_control_layout", "component_major")
    layout in ("component_major", "column_major") ||
        throw(ArgumentError("unknown physical_control_layout: $layout"))
    if raw isa AbstractVector && !isempty(raw) && first(raw) isa AbstractVector
        length(raw) == 3 || throw(ArgumentError("expected three Cartesian rows"))
        u = permutedims(hcat([msjl_vector(r, n, "control_fwd row") for r in raw]...))
        layout = "rows"
    else
        flat = msjl_vector(raw, 3n, "control_fwd")
        u = layout == "column_major" ? reshape(flat, 3, n) : permutedims(reshape(flat, n, 3))
    end

    form = get(phase, "control_formulation", "cartesian")
    if form == "magnitude_relaxed_direction"
        # A slack direction can have a different mass flow at identical thrust.
        q = reshape(msjl_vector(phase["native_control_fwd"], 4n, "native_control_fwd"), 4, n)
        for (a, b) in zip(eachcol(q), eachcol(u))
            0 <= a[1] <= 1 && norm(a[2:4]) <= 1 + 1e-9 &&
                (iszero(a[1]) || isapprox(norm(a[2:4]), 1; atol=1e-9)) ||
                throw(ArgumentError("cannot map relaxed throttle or non-unit thrust direction losslessly"))
            isapprox(tmax * a[1] * a[2:4], b; rtol=1e-10, atol=1e-14*tmax) ||
                throw(ArgumentError("native and physical thrust disagree"))
        end
    elseif form != "cartesian" || haskey(phase, "native_control_fwd")
        throw(ArgumentError("unsupported or ambiguous control_formulation"))
    end
    all(v -> norm(v) <= tmax * (1 + 8eps()), eachcol(u)) ||
        throw(ArgumentError("initial thrust exceeds Tmax"))
    return u, layout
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
        "trust_region", "forward", "backward")
    all(k -> k in allowed, keys(d)) || throw(ArgumentError("unknown HDDP solver option"))
    for k in ("tol_feasible", "tol_optimal")
        haskey(d, k) && msjl_positive(d[k], k)
    end
    n = get(d, "max_minor_iter", 1)
    n isa Integer && !(n isa Bool) && n >= 0 || throw(ArgumentError("invalid max_minor_iter"))
    return dict2namedtuple(d)
end

"""
    load_msjl_case(config_file, guess_file, supplement_file)

Build one fixed-time forward TwoBodyProblem from an MSJL TOML pair and an
HDDP supplement. The explicit 1-based phase index also selects the only
control arc modified on export. See data/msjl/README.md for units and scope.
"""
function load_msjl_case(config_file, guess_file, supplement_file)
    config = msjl_toml(config_file)
    guess = msjl_toml(guess_file)
    extra = TOML.parsefile(supplement_file)
    i = extra["phase_index"]
    i isa Integer && !(i isa Bool) && 1 <= i <= length(guess["phase"]) == length(config["phase"]) ||
        throw(ArgumentError("phase_index or number of phases does not match"))
    cfg, phase = config["phase"][i], guess["phase"][i]
    aux = merge_recursive(dict2namedtuple(get(config, "auxdata", Dict())),
                          dict2namedtuple(get(cfg, "auxdata", Dict())))
    get(aux, :nx, 6) == 7 || throw(ArgumentError("expected a seven-state low-thrust phase"))
    formulation = get(aux, :control_formulation, "magnitude_relaxed_direction")
    (formulation == "magnitude_relaxed_direction" ||
        (formulation == "cartesian" && get(aux, :nu, 0) == 3)) ||
        throw(ArgumentError("unsupported MSJL control dimension or formulation"))
    flow = get(aux, :massflow_model, "native")
    flow in ("native", "physical_norm") || throw(ArgumentError("unknown massflow_model"))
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
    x = msjl_vector(phase["state_node"], 7, "state_node")
    x[7] > 0 && norm(x[1:3]) > 0 || throw(ArgumentError("invalid mass or position"))
    et = only(msjl_vector([phase["et_node"]], 1, "et_node"))
    tof = msjl_positive(phase["tof_fwd"], "tof_fwd")
    n = length(phase["tau_fwd"]) - 1
    n >= 1 || throw(ArgumentError("a forward control grid is required"))
    tau = msjl_vector(phase["tau_fwd"], n+1, "tau_fwd")
    first(tau) == 0 && last(tau) == 1 &&
        all(t -> isapprox(t, 1/n; rtol=1e-9), diff(tau)) ||
        throw(ArgumentError("tau_fwd must be uniform from 0 to 1"))

    lsf = msjl_positive(aux.scaling.lsf, "lsf")
    tsf = msjl_positive(aux.scaling.tsf, "tsf")
    msf = msjl_positive(aux.scaling.msf, "msf")
    scale = [fill(lsf, 3); fill(lsf/tsf, 3); msf]
    force = msjl_positive(1000 * msf * lsf / tsf^2, "force scale")
    tmax = msjl_positive(aux.engine.Tmax, "Tmax")
    thrust, layout = msjl_thrust(phase, n, tmax)
    target = msjl_vector(extra["target_rv"], 6, "target_rv")
    model = TwoBodyProblem(; lsf, tsf, msf, Δt=tof/n/tsf,
        μ=msjl_positive(extra["gm_km3_s2"], "gm_km3_s2") * tsf^2 / lsf^3,
        g0=msjl_positive(aux.g0, "g0"), isp=msjl_positive(aux.engine.Isp, "Isp")/tsf,
        dm_eps=msjl_positive(get(aux, :dm_eps, 1e-7), "dm_eps"),
        max_thrust=tmax/force, xf_target=target ./ scale[1:6],
        cxf=msjl_vector(get(extra, "cxf", [10,10,10,100,100,100]), 6, "cxf"),
        cmf=only(msjl_vector([get(extra, "cmf", 0.05)], 1, "cmf")))
    p = get(extra, "static_param", Float64[])
    data = Dict("phase" => [Dict("state_node" => x ./ scale,
        "control_fwd" => collect(eachrow(thrust ./ force)),
        "lagrange_multiplier" => msjl_vector(get(extra, "lagrange_multiplier", zeros(6)), 6, "lagrange_multiplier"),
        "static_param" => msjl_vector(p, length(p), "static_param"))])
    options = msjl_options(get(extra, "solver", Dict()))
    return (; problem=HDDP(model, data), options, guess, extra, i, et, tof, formulation, flow,
        scale, force, tmax, layout, filename=basename(guess_file))
end

# Patch only the selected forward arc. Recompute both representations when
# MSJL stores native controls, as MSJL preferentially reads the native values.
function msjl_updated_guess(c, z)
    size(z.u_all) == (3, c.problem.n_stage) &&
        size(z.x_all) == (7, c.problem.n_stage + 1) && z.x_all[:, 1] == c.problem.x0 ||
        throw(ArgumentError("result grid or initial state does not match the selected phase"))
    all(isfinite, z.x_all) && all(>(0), z.x_all[7, :]) ||
        throw(ArgumentError("invalid trajectory or mass"))
    u = z.u_all .* c.force
    all(v -> norm(v) <= c.tmax * (1 + 8eps()), eachcol(u)) ||
        throw(ArgumentError("nonfinite or out-of-bounds output thrust"))
    # Leave headroom for roundoff in the MSJL reader's strict Tmax check.
    for v in eachcol(u)
        norm(v) > c.tmax && (v .*= prevfloat(c.tmax) / norm(v))
    end
    result = deepcopy(c.guess)
    phase = result["phase"][c.i]
    phase["control_fwd"] = c.layout == "rows" ? [collect(v) for v in eachrow(u)] :
        c.layout == "column_major" ? vec(u) : vec(permutedims(u))
    if haskey(phase, "native_control_fwd")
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

function msjl_diagnostics(c, status, trace, z)
    model = c.problem.model
    out = deepcopy(c.extra)
    out["lagrange_multiplier"] = msjl_vector(z.λ, 6, "lagrange_multiplier")
    out["static_param"] = msjl_vector(z.p, c.problem.nₚ, "static_param")
    r = phase_constraint_func(model, z.x_all[:, end], z.p)
    # TwoBodyProblem has zero running cost. Compute from the actual returned
    # trajectory, including runs that terminate before recording a trace.
    out["diagnostics"] = Dict(
        "status" => string(status),
        "scope" => "selected_forward_arc",
        "msjl_control_formulation" => c.formulation,
        "msjl_massflow_model" => c.flow,
        "hddp_dm_eps" => model.params.dm_eps,
        "cost" => phase_cost_func(model, z.x_all[:, end], z.p),
        "residual_inf_scaled" => norm(r, Inf),
        "residual_rv" => r .* c.scale[1:6],
        "max_thrust_N" => maximum(norm, eachcol(z.u_all)) * c.force,
        "accepted_updates" => haskey(trace, :update) ? count(values(trace, :update)) : 0)
    out["trajectory"] = Dict(
        "et_s" => c.et .+ c.tof .* c.guess["phase"][c.i]["tau_fwd"],
        "state_units" => ["km", "km", "km", "km/s", "km/s", "km/s", "kg"],
        "state_by_node" => [x .* c.scale for x in eachcol(z.x_all)])
    out["history"] = Dict(string(k) => Dict("iteration" => it, "value" => v)
        for k in keys(trace) for (it, v) in (get(trace, k),))
    return out
end

"""
    save_msjl_result(case, status, trace, trajectory, directory)

Write the MSJL guess under its original basename and a restartable
`hddp-result.toml` with full states and diagnostics to a **new** directory.
The status refers to the selected arc only, not to the full MSJL mission.
"""
function save_msjl_result(c, status, trace, z::Trajectory, directory)
    lowercase(c.filename) == "hddp-result.toml" && throw(ArgumentError("reserved guess filename"))
    guess = msjl_updated_guess(c, z)
    supplement = msjl_diagnostics(c, status, trace, z)
    files = (; guess=joinpath(directory, c.filename), supplement=joinpath(directory, "hddp-result.toml"))
    texts = [sprint(io -> TOML.print(io, d; sorted=true)) for d in (guess, supplement)]
    mkdir(directory)
    write(files.guess, texts[1])
    write(files.supplement, texts[2])
    return files
end
