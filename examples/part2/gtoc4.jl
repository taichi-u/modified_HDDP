# Part 2 §7, Tables 5 and 7, doi:10.1007/s10957-012-0038-1.
# Only the epochs and masses are used from Table 7. Its first two velocity
# components duplicate the epochs. This is a boundary test, not a Lambert seed.
# 表7の時刻と初期質量だけを使う。欠落した出発速度は復元しない。
function gtoc_body(elements)
    id, epoch, a_AU, e, i, Ω, ω, anomaly = elements
    a = a_AU * AU
    rot(θ) = [cosd(θ) -sind(θ) 0.; sind(θ) cosd(θ) 0.; 0. 0. 1.]
    R = rot(Ω) * [1. 0. 0.; 0. cosd(i) -sind(i); 0. sind(i) cosd(i)] * rot(ω)
    n = sqrt(MU / a^3)
    function body(t)
        # MJD to mean anomaly, E in rad / MJD から平均近点角に変換
        mean = deg2rad(anomaly) + n * (t - epoch) * DAY * V / L
        E = mean
        for _ in 1:16
            E -= (E - e * sin(E) - mean) / (1 - e * cos(E))
        end
        abs(E - e * sin(E) - mean) < 1e-12 || throw(DomainError(E, "eccentric anomaly"))
        s, c = sincos(E)
        b = sqrt(1 - e^2)
        r = a * R * [c - e, b * s, 0.]
        v = a * n / (1 - e * c) * R * [-s, b * c, 0.]
        return [r; v]
    end
    return body
end

function gtoc_data()
    rows(name) = [parse.(Float64, split(line, ',')) for line in readlines(joinpath(@__DIR__, name))[2:end]]
    elements = rows("gtoc4-elements.csv")
    epochs = rows("gtoc4-epochs.csv")
    return (; elements, epochs, bodies = gtoc_body.(elements))
end

function gtoc_boundaries(data = gtoc_data())
    # Inject each target to check ψ and independently propagate the zero-excess
    # launch with no thrust. The two checks deliberately use different endpoints.
    # 接続式を満たす状態を代入する試験と、無推力での伝播誤差を区別する。
    (; elements, epochs, bodies) = data
    return map(eachindex(epochs)) do i
        phase, m0, t0, tf = epochs[i]
        final = i == length(epochs)
        w = [zeros(3); m0 / M; t0; tf]
        wn = final ? Float64[] : [zeros(3); epochs[i + 1][2] / M; epochs[i + 1][3:4]]
        start = departure(bodies[i], w)
        goal = [bodies[i + 1](tf); final ? m0 / M : wn[4]]
        ψ = encounter(bodies[i + 1], goal, w, wn; final)
        coast = kepler(start[1:3], start[4:6], (tf - t0) * DAY * V / L)
        drift = coast - bodies[i](tf)
        miss = encounter(bodies[i + 1], [coast; start[7]], w, wn; final)
        (; phase = i, t0, tf, m0, constraints = length(ψ), match_inf = norm(ψ, Inf),
           propagation_inf = norm(drift, Inf), coast_miss_km = L * norm(miss[1:3]))
    end
end
