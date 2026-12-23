module AnalyticalExamples
using HybridDifferentialDynamicProgramming, TOML
export analytical_ids, load_analytical_case, read_analytical_case, analytical_paths

const analytical_ids = ("lqr", "bounded_lqr", "double_integrator")
const filenames = ("config001.toml", "iniguess001.toml", "hddp001.toml")

function analytical_paths(id)
    id in analytical_ids || throw(ArgumentError("unknown analytical example $id"))
    return joinpath.(@__DIR__, id, filenames)
end

# A (2×2), B (2), x = [position, velocity], u (1), all in model units.
# A は行ごとに読み、B は列ベクトル。位置・速度とスカラー入力はモデル単位。
function linear_model(cfg)
    kind = get(cfg, "model", nothing)
    kind in ("lqr", "double_integrator") || throw(ArgumentError("unknown model $kind"))
    required = ("title", "model", "A", "B", "xf_target", "max_thrust", "cu", "cxf")
    allowed = kind == "lqr" ? required : (required..., "eps")
    Set(keys(cfg)) == Set(allowed) || throw(ArgumentError("expected $allowed for $kind"))
    cfg["title"] isa String && !isempty(strip(cfg["title"])) ||
        throw(ArgumentError("expected a nonempty title"))
    valid(v) = v isa Real && !(v isa Bool) && isfinite(v)
    pair(x) = x isa AbstractVector && length(x) == 2 && all(valid, x)
    A = cfg["A"]
    A isa AbstractVector && length(A) == 2 && all(pair, A) &&
        all(k -> pair(cfg[k]), ("B", "xf_target", "cxf")) ||
        throw(ArgumentError("expected a 2×2 A and two-component B, xf_target and cxf"))
    all(k -> valid(cfg[k]) && cfg[k] >= 0, ("cu", "max_thrust")) &&
        all(>=(0), cfg["cxf"]) || throw(ArgumentError("invalid cost weights or control limit"))
    params = (; a_mat = Float64.(stack(A; dims = 1)), b_mat = Float64.(cfg["B"]),
              xf_target = Float64.(cfg["xf_target"]), max_thrust = Float64(cfg["max_thrust"]),
              cu = Float64(cfg["cu"]), cxf = Float64.(cfg["cxf"]))
    return kind == "lqr" ? LQR(; params...) : DoubleIntegrator(; params..., eps = cfg["eps"])
end

"""Read the same three inputs for HDDP and the comparison adapters. / 各解法で同じ3ファイルを読む。"""
function read_analytical_case(config, guess_file, supplement)
    cfg = TOML.parsefile(config)
    model = linear_model(cfg)
    guess = load_trjdata_from_toml(guess_file)
    options = load_config_from_toml(supplement)
    return (; title = cfg["title"], problem = HDDP(model, guess), guess, options)
end

load_analytical_case(id) = read_analytical_case(analytical_paths(id)...)
end
