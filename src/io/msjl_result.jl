# Values in w are scaled. Physical inputs remain chronological except for MSJL's
# backward command arrays, which start at the late anchor.
# w はモデル単位。逆弧の指令だけは MSJL の後端起点の順序に戻す。
function update_msjl_arc!(guess, extra, a, p, z)
    i = a.i
    ph = guess["phase"][i]
    spec = extra["phase"][i]
    q = anchor(a, z.w)
    size(z.x) == (7, a.n + 1) && size(z.u) == size(a.u) && length(z.w) == length(p.w) &&
        length(z.λ) == length(p.λ) && phase_start(p, z) == p.initial(z.w) ||
        throw(ArgumentError("phase $i result does not match the input problem"))
    controls = a.forward ? z.u : reverse(z.u; dims = 2)
    F = msjl_forces(a.model, controls, a.force, a.tmax)
    ph["state_node"] = q[3:9]
    ph["et_node"] = q[1]
    ph["tof_" * a.side] = a.forward ? q[2] : -q[2]
    ph["tau_" * a.side] = Float64.(ph["tau_" * a.side])
    ph["control_" * a.side] = msjl_flat(F, a.layout)
    if uses_throttle(a.model)
        ph["control_formulation"] = Dynamics.RELAXED
        ph["massflow_model"] = "native"
        ph["effective_dm_eps"] = 0.
        ph["native_control_" * a.side] = vec(controls)
        ph[a.forward ? "native_control_back" : "native_control_fwd"] = Float64[]
    elseif haskey(ph, "native_control_" * a.side)
        ph["native_control_" * a.side] = vec(throttle_controls(F, a.tmax))
    end
    spec["lagrange_multiplier"] = z.λ
    states = z.x .* a.scale
    if !isempty(a.match_indices)
        match = copy(states[:, 1])
        match[a.match_indices] = match_values(a, z.w)
        extra["link"][i - 1]["match_state"] = match
    end
    start = a.forward ? q[1] : q[1] - q[2]
    times = start .+ q[2] .* (0:a.n) ./ a.n
    history = interval_history(a.model, (; x_all = z.x, u_all = z.u), fill(q[2] / a.n, a.n))
    arc = Dict{String,Any}("direction" => string(a.direction), "propagation" => string(propagation_mode(a.model)),
        "state_by_node" => collect.(eachcol(states)), "et_s" => times, "duration_s" => q[2],
        "w_names" => a.names, "w" => z.w, "lambda" => z.λ,
        "model_units" => a.scale, "time_unit_s" => a.model.params.tsf,
        "control_formulation" => a.model.params.control_formulation,
        "mass_used_kg" => sum(history.mass_used_kg), "predicted_mass_used_kg" => sum(history.predicted_mass_used_kg))
    return (; arc, times, states, history)
end

function write_state_csv(path, phases)
    open(path, "w") do io
        println(io, "phase,node,et_s,x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s,mass_kg")
        for (i, a) in enumerate(phases), k in eachindex(a.times)
            println(io, join((get(a, :index, i), k, a.times[k], a.states[:, k]...), ','))
        end
    end
end

function write_recursive_thrust(path, phases)
    # Elapsed thrust time is cumulative. Preserve both physical epochs even if
    # a link is infeasible or omits time continuity / 時刻不連続を実時刻列に残す。
    open(path, "w") do io
        println(io, "start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,flow_equivalent_N,mass_used_kg,predicted_mass_used_kg,phase,et_start_s,et_end_s")
        offset = 0.
        for (i, a) in enumerate(phases)
            h = a.history
            for k in eachindex(h.magnitude_N)
                println(io, join((offset + h.elapsed_s[k], offset + h.elapsed_s[k + 1],
                    h.components_N[:, k]..., h.magnitude_N[k], h.flow_equivalent_N[k],
                    h.mass_used_kg[k], h.predicted_mass_used_kg[k], i, a.times[k], a.times[k + 1]), ','))
            end
            offset += last(h.elapsed_s)
        end
    end
end

function write_convergence(path, trace::AbstractVector)
    open(path, "w") do io
        println(io, "iteration,cost_before,primal_feasibility,kkt_residual,expected_reduction,radius_before,radius_after,ratio,accepted,decision")
        for row in trace
            println(io, join((row.iteration, row.cost, row.primal_feasibility, row.kkt_residual,
                row.expected_reduction, row.Δ, row.Δ_next, row.ρ, row.accepted, row.decision), ','))
        end
    end
end

function write_convergence(path, trace::MVHistory)
    open(path, "w") do io
        println(io, "iteration,cost_after,residual_after,primal_before,kkt_before,expected_reduction,radius_before,radius_after,ratio,accepted,decision")
        haskey(trace, :update) || return
        # Failed sweeps can omit KKT metrics. Match their iteration numbers,
        # otherwise later measurements move to earlier trials in the CSV.
        function field(key, j)
            haskey(trace, key) || return NaN
            iterations, samples = get(trace, key)
            pos = searchsortedfirst(iterations, j)
            return pos <= length(iterations) && iterations[pos] == j ? samples[pos] : NaN
        end
        for j in first(get(trace, :update))
            println(io, join((j, field(:cost, j), field(:phase_constraint, j), field(:primal_feasibility, j),
                field(:kkt_residual, j), abs(field(:dj_exp, j)), field(:trust_radius_before, j),
                field(:trust_radius_after, j), field(:ratio, j), field(:update, j), field(:decision, j)), ','))
        end
    end
end

toml_value(v::Symbol) = string(v)
toml_value(v) = v
toml_record(row) = Dict(string(k) => toml_value(v) for (k, v) in pairs(row))

"""Save a recursive MSJL result. Both TOMLs are inputs to load_msjl_case on restart."""
function save_msjl_result(c, status, trace::AbstractVector, z::NamedTuple, directory)
    c.problem isa RecursiveHDDP && z.method == :recursive_hddp && status == z.status &&
        length(z.phases) == length(c.arcs) || throw(ArgumentError("no matching recursive result"))
    ispath(directory) && throw(ArgumentError("output directory already exists"))
    lowercase(c.filename) in ("hddp-result.toml", "hddp-policy.toml", "thrust.csv", "states.csv",
        "convergence.csv", "figures") && throw(ArgumentError("reserved guess filename"))
    guess = deepcopy(c.guess)
    extra = deepcopy(c.extra)
    phases = [update_msjl_arc!(guess, extra, a, c.problem.phases[i], z.phases[i])
              for (i, a) in enumerate(c.arcs)]
    mass = sum(p.arc["mass_used_kg"] for p in phases)
    predicted = sum(p.arc["predicted_mass_used_kg"] for p in phases)
    diagnostics = toml_record((; status, z.termination_reason, z.failure_reason, z.quality, z.second_order,
        z.method, z.cyclic_boundary, z.acceptance_rule, z.cost, residual_inf_scaled = z.residual_inf,
        residual = z.residual, mass_used_kg = mass, predicted_mass_used_kg = predicted,
        mass_balance_error_kg = mass - predicted, iterations = length(trace),
        accepted_updates = count(r -> r.accepted, trace), penalty = z.σ))
    for (name, entry) in (("returned_point", z.optimality), ("quality_tolerances", z.quality_tolerances),
                          ("criteria", z.criteria))
        isnothing(entry) || (diagnostics[name] = toml_record(entry))
    end
    if !isnothing(z.policy)
        diagnostics["policy_file"] = "hddp-policy.toml"
        diagnostics["policy_method"] = "recursive_hddp"
    end
    extra["diagnostics"] = diagnostics
    extra["trajectory"] = [p.arc for p in phases]
    extra["history"] = toml_record.(trace)
    # Preserve the actual propagation on restart, including per-phase overrides.
    # 相ごとの伝播法を再開時にも固定する。
    for (spec, a) in zip(extra["phase"], c.arcs)
        spec["dynamics"] = Dict("propagation" => string(propagation_mode(a.model)))
    end
    files = (; guess = joinpath(directory, c.filename), supplement = joinpath(directory, "hddp-result.toml"),
        states = joinpath(directory, "states.csv"), thrust = joinpath(directory, "thrust.csv"),
        convergence = joinpath(directory, "convergence.csv"))
    mkdir(directory)
    for (file, data) in ((files.guess, guess), (files.supplement, extra))
        open(io -> TOML.print(io, data; sorted = true), file, "w")
    end
    isnothing(z.policy) || save_policy_to_toml(z.policy, joinpath(directory, "hddp-policy.toml"))
    write_state_csv(files.states, phases)
    write_recursive_thrust(files.thrust, phases)
    write_convergence(files.convergence, trace)
    return files
end
