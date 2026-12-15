# Store the reference and all three laws together. All arrays use Julia order.
# 制御、乗数、静的変数の更新則と基準点を列優先で保存する。
function recursive_policy_data(policy::RecursivePolicy)
    phases = Dict{String, Any}[]
    for law in policy.phases
        z = law.ref
        push!(phases, Dict{String, Any}(
            "nx" => size(z.x, 1), "nu" => size(z.u, 1), "intervals" => size(z.u, 2),
            "nw" => length(z.w), "nlambda" => length(z.λ), "direction" => string(law.direction),
            "state_reference" => vec(z.x), "control_reference" => vec(z.u),
            "static_reference" => z.w, "lambda_reference" => z.λ,
            "alpha" => vec(law.α), "beta" => vec(law.β), "C" => vec(law.C), "gamma" => vec(law.γ),
            "A_lambda" => law.Aλ, "C_lambda" => vec(law.Cλ),
            "Aw" => law.Aw, "Bw" => vec(law.Bw), "Cw" => vec(law.Cw), "Dw" => vec(law.Dw)))
    end
    return Dict("format" => "hddp-recursive-policy-v1", "method" => "recursive_hddp",
                "order" => "column-major", "iteration" => policy.iteration,
                "outcome" => string(policy.outcome), "phase" => phases)
end

function read_recursive_policy(doc)
    # Columns of C and C_lambda: [local w; w₁] for i>1. Cw uses the preceding layout.
    # 第 2 相以降は局所 w の後に初相 w₁ が並ぶ。Cw の列は前相と同じ構成。
    tables = get(doc, "phase", nothing)
    iteration = get(doc, "iteration", nothing)
    get(doc, "method", nothing) == "recursive_hddp" && get(doc, "order", nothing) == "column-major" &&
        get(doc, "outcome", nothing) in ("accepted", "converged") && iteration isa Int && iteration > 0 &&
        tables isa Vector && !isempty(tables) || throw(ArgumentError("invalid recursive policy metadata"))
    laws = PhaseLaw[]
    nxp = nwp = nlp = 0
    for d in tables
        d isa AbstractDict && get(d, "direction", nothing) in ("forward", "backward") ||
            throw(ArgumentError("invalid phase"))
        dimensions = map(k -> get(d, k, nothing), ("nx", "nu", "nw", "nlambda", "intervals"))
        all(v -> v isa Int && 0 <= v < typemax(Int) ÷ 2, dimensions) ||
            throw(ArgumentError("invalid phase dimensions"))
        nx, nu, nw, nl, N = dimensions
        nx > 0 && N > 0 || throw(ArgumentError("empty phase"))
        columns = nw + (isempty(laws) ? 0 : length(first(laws).ref.w))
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
            z, Symbol(d["direction"])))
        nxp, nwp, nlp = nx, columns, nl
    end
    return RecursivePolicy(laws, iteration, Symbol(doc["outcome"]))
end

function save_policy_to_toml(policy::RecursivePolicy, path)
    check_policy_destination(true, path)
    data = recursive_policy_data(policy)
    read_recursive_policy(data)
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    return path
end
