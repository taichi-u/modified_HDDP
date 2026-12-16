# Store the reference and all three laws together. All arrays use Julia order.
# 制御、乗数、静的変数の更新則と基準点を列優先で保存する。
function recursive_policy_data(policy::RecursivePolicy)
    phases = Dict{String, Any}[]
    for law in policy.phases
        z = law.ref
        push!(phases, Dict{String, Any}(
            "nx" => size(z.x, 1), "nu" => size(z.u, 1), "intervals" => size(z.u, 2),
            "nw" => length(z.w), "nlambda" => length(z.λ), "direction" => string(law.direction),
            "max_step" => law.max_step, "closing" => isempty(phases) && size(law.Bw, 2) > 0,
            "state_reference" => vec(z.x), "control_reference" => vec(z.u),
            "static_reference" => z.w, "lambda_reference" => z.λ,
            gain_tables(law)...))
    end
    return Dict("format" => "hddp-recursive-policy-v2", "method" => "recursive_hddp",
                "cyclic_boundary" => string(policy.cyclic_boundary),
                "order" => "column-major", "iteration" => policy.iteration,
                "outcome" => string(policy.outcome), "phase" => phases)
end

function read_recursive_policy(doc)
    # Only :coupled carries [local w; w₁] for i>1. Cw uses the preceding layout.
    # 同一反復方式の場合のみ、後続相で局所 w の後に初相 w₁ を付ける。
    v2 = get(doc, "format", nothing) == "hddp-recursive-policy-v2"
    mode = get(doc, "cyclic_boundary", v2 ? nothing : "coupled")
    mode in ("paper", "coupled") || throw(ArgumentError("invalid cyclic boundary"))
    tables = get(doc, "phase", nothing)
    iteration = get(doc, "iteration", nothing)
    get(doc, "method", nothing) == "recursive_hddp" && get(doc, "order", nothing) == "column-major" &&
        get(doc, "outcome", nothing) in ("accepted", "converged", "criteria_met") && iteration isa Int && iteration > 0 &&
        tables isa Vector && !isempty(tables) || throw(ArgumentError("invalid recursive policy metadata"))
    laws = PhaseLaw[]
    nxp = nwp = nlp = 0
    for d in tables
        d isa AbstractDict && get(d, "direction", nothing) in ("forward", "backward") ||
            throw(ArgumentError("invalid phase"))
        v2 && (d = unpack_gains(d))
        dimensions = map(k -> get(d, k, nothing), ("nx", "nu", "nw", "nlambda", "intervals"))
        all(v -> v isa Int && 0 <= v < typemax(Int) ÷ 2, dimensions) ||
            throw(ArgumentError("invalid phase dimensions"))
        nx, nu, nw, nl, N = dimensions
        nx > 0 && N > 0 || throw(ArgumentError("empty phase"))
        cap = get(d, "max_step", v2 ? nothing : Inf)
        cap isa Real && !(cap isa Bool) && 0 < cap <= Inf || throw(ArgumentError("invalid step cap"))
        closing = get(d, "closing", false)
        closing isa Bool || throw(ArgumentError("invalid closing flag"))
        if closing
            isempty(laws) && length(tables) > 1 && mode == "paper" && nw > 0 ||
                throw(ArgumentError("unexpected cyclic feedback"))
            final = last(tables)
            final isa AbstractDict || throw(ArgumentError("invalid final phase"))
            nxp, nwp, nlp = (get(final, k, nothing) for k in ("nx", "nw", "nlambda"))
            all(t -> t isa Int && t >= 0, (nxp, nwp, nlp)) && nxp > 0 ||
                throw(ArgumentError("invalid final dimensions"))
        end
        columns = nw + (mode == "paper" || isempty(laws) ? 0 : length(first(laws).ref.w))
        function array(key, dims...)
            v = get(d, key, nothing)
            v isa Vector && all(t -> t isa Real && !(t isa Bool) && isfinite(t), v) ||
                throw(ArgumentError("missing or invalid $key"))
            prod(big.(dims)) == length(v) || throw(DimensionMismatch("wrong length for $key"))
            return reshape(convert(Vector{Float64}, v), dims)
        end
        z = PhasePoint(array("state_reference", nx, N + 1), array("control_reference", nu, N),
                       array("static_reference", nw), array("lambda_reference", nl))
        push!(laws, PhaseLaw(array("alpha", nu, N), array("beta", nu, nx, N),
            array("C", nu, columns, N), array("gamma", nu, nl, N),
            array("A_lambda", nl), array("C_lambda", nl, columns),
            array("Aw", nw), array("Bw", nw, nxp), array("Cw", nw, nwp), array("Dw", nw, nlp),
            z, Symbol(d["direction"]), Float64(cap)))
        nxp, nwp, nlp = nx, columns, nl
    end
    return RecursivePolicy(laws, iteration, Symbol(doc["outcome"]), Symbol(mode))
end

function save_policy_to_toml(policy::RecursivePolicy, path)
    check_policy_destination(true, path)
    data = recursive_policy_data(policy)
    read_recursive_policy(data)
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    return path
end
