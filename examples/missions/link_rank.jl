# A separate, finite-difference check for case001 with fixed thrust.
# 推力固定の順逆2相について独立に接続ヤコビアンを計算する。
using LinearAlgebra, TOML

include("rk4.jl")

function rank_check(spec, guess, step)
    link = only(spec["link"])
    a, b = guess["phase"]
    # Use model units for w, then apply the trust-region scales to the columns.
    # 列の順序は T₁, m₀, T₂, mf, 接続状態7変数。制約行は指定の物理単位で割る。
    units = [1e6, 1e3, 1e6, 1e3, 1e8, 1e8, 1e8, 100., 100., 100., 1000.]
    wscale = vcat([get(p, "w_scale", ones(n)) for (p,n) in zip(spec["phase"], (2,9))]...)
    rows = [fill(link["position_km"],3); fill(link["velocity_km_s"],3); link["mass_kg"]]
    F1 = collect(eachcol(permutedims(reshape(a["control_fwd"], 2, 3))))
    F2 = collect(eachcol(permutedims(reshape(b["control_back"], 2, 3))))
    function residual(y)
        T1, m0, T2, mf = y
        x1 = rk4_endpoint([a["state_node"][1:6]; m0], T1, F1)
        x2 = rk4_endpoint([b["state_node"][1:6]; mf], -T2, F2)
        dt = (a["et_node"] - b["et_node"]) + T1 + T2
        return [(x1 - y[5:11]) ./ rows; dt / link["time_s"]; (x2 - y[5:11]) ./ rows]
    end
    y = [a["tof_fwd"]; a["state_node"][7]; -b["tof_back"]; b["state_node"][7]; zeros(7)]
    # The seven matching columns are linear and exact / 接続変数の7列は厳密に与える。
    A = zeros(15, 11)
    for j in 1:4
        d = zeros(11)
        d[j] = step * units[j]
        A[:, j] = (residual(y + d) - residual(y - d)) / (2step)
    end
    for j in 1:7
        A[j, 4+j] = A[8+j, 4+j] = -units[4+j] / rows[j]
    end
    s = svdvals(A * Diagonal(wscale))
    r = count(>(first(s) * 1e-10), s)
    return (; step, rank = r, redundant_rows = size(A, 1) - r, largest = first(s),
            smallest = last(s), condition = first(s) / last(s))
end

function main(path)
    ispath(path) && error("output already exists")
    dir = joinpath(@__DIR__, "case001")
    guess = TOML.parsefile(joinpath(dir, "iniguess001.toml"))
    open(path, "w") do io
        println(io, "case,step,rank,redundant_rows,largest,smallest,condition")
        for name in ("hddp001", "fuel")
            spec = TOML.parsefile(joinpath(dir, name * ".toml"))
            trials = [rank_check(spec, guess, step) for step in (1e-6, 5e-7, 2.5e-7)]
            @assert all(r -> r.rank == 11, trials)
            @assert maximum(r -> r.condition, trials) / minimum(r -> r.condition, trials) < 1.01
            for row in trials
                println(io, join((name, values(row)...), ','))
            end
        end
    end
end
main(only(ARGS))
