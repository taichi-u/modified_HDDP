# File catalog only. Model, controls, target and solver settings live in the three TOMLs.
# 一覧はファイルの場所だけを管理する。力学・制御・終端目標・解法は各TOMLで定義する。
module MSJLExamples
export example_paths, example_catalog, example_id

const root = normpath(@__DIR__, "..")
const missions = joinpath(root, "examples", "missions")
const rendezvous = joinpath(missions, "two_arc_rendezvous")
const example_catalog = NamedTuple[]

function register(id, title, directory, config, guess, supplement; legacy = nothing)
    paths = map(p -> isabspath(p) ? p : joinpath(directory, p), (config, guess, supplement))
    push!(example_catalog, (; id, title, paths, legacy))
end

for n in (3, 4)
    suffix = n == 4 ? "-native001.toml" : "001.toml"
    register("two_arc_rendezvous_$n", "太陽中心・2区間ランデブー（$n 変数）", rendezvous,
             "config" * suffix, "iniguess001.toml", "hddp" * suffix; legacy = "msjl$n")
end

for (name, title, old) in (("circular_orbit_coast", "円軌道の惰行", "coast_sundman"),
                           ("inclined_ellipse_coast", "傾斜楕円軌道の惰行", "coast_spiral"),
                           ("equatorial_orbit_step", "赤道面の軌道条件・1反復検査", "sundman"),
                           ("far_node_step", "遠い側の交点半径・1反復検査", "spiral"))
    for n in (3, 4)
        suffix = n == 4 ? "001.toml" : "-cartesian001.toml"
        register("$(name)_$n", "$title（$n 変数）", joinpath(missions, name),
                 "config" * suffix, "iniguess" * suffix, "hddp001.toml"; legacy = "$old$n")
    end
end

# Same engine and units as the three-control rendezvous. / 推進系と単位設定は3変数ランデブーと共通。
register("solar_transfer_40", "太陽中心・40区間の軌道遷移", joinpath(missions, "solar_transfer_40"),
         joinpath(rendezvous, "config001.toml"), "iniguess001.toml", "hddp001.toml")
for (name, title, supplement) in (("signed_mass_time", "順逆2相・質量と時間の接続", "hddp001.toml"),
                                  ("signed_fuel", "順逆2相・燃料費用の検査", "fuel.toml"))
    register(name, title, joinpath(missions, "case001"),
             "config001.toml", "iniguess001.toml", supplement)
end

function example_paths(id)
    index = findfirst(e -> id == e.id || (!isnothing(e.legacy) && id == e.legacy), example_catalog)
    isnothing(index) && throw(ArgumentError("unknown example $id"))
    return example_catalog[index].paths
end

function example_id(legacy)
    index = findfirst(e -> legacy == e.legacy, example_catalog)
    return isnothing(index) ? legacy : example_catalog[index].id
end
end
