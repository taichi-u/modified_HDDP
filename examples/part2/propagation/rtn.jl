# r, vr, vt, m in model units. Transverse speed vt = |r × v|/r is positive.
# 連続回転する RTN 基底では面外力は面の向きだけを変える。到着経度と面は自由。
const OrbitODE = HybridDifferentialDynamicProgramming.Dynamics.DifferentialEquations

function rtn_time!(dy, y, forces, t)
    r, vr, vt, m = y
    Fr, Ft, flow = forces
    r > 0 && m > 0 && vt > 0 || throw(DomainError(y, "singular RTN state"))
    dy[1] = vr
    dy[2] = (vt * vt - MU / r) / r + Fr / m
    dy[3] = -vr * vt / r + Ft / m
    dy[4] = -flow / (G0 * 2000 / V)
    return nothing
end

rtn_rate(y) = y[1] / y[3]

function rtn_angle!(dy, y, args, s)
    forces, Δν = args
    rtn_time!(dy, y, forces, s)
    dy[5] = 1
    dy .*= Δν * rtn_rate(y)
    return nothing
end

function continuous_rtn(x, d, τ, Tmax, dt, mode; amplitude = τ)
    # d = (dR, dT, dN), τ = commanded flow fraction / 局所方向と流量に対応する推力率
    f = Tmax * L / (1000 * M * V^2)
    h = f * amplitude
    forces = (h * d[1], h * d[2], f * τ)
    y = [x[1], x[4], x[5], x[7]] .+ zero(sum(forces))
    if mode == :continuous_thrust
        # Four equal substeps per ~29 day interval. Independently checked in physical units.
        # 約29日間を四分割。別実装の七状態 RK4 で節点を検算する。
        prob = OrbitODE.ODEProblem(rtn_time!, y, (0., dt), forces)
        sol = OrbitODE.solve(prob, OrbitODE.Vern9(); adaptive = false, dt = dt / 4,
                             save_start = false, save_everystep = false)
        OrbitODE.SciMLBase.successful_retcode(sol) && last(sol.t) == dt ||
            throw(DomainError(dt, "incomplete RTN integration"))
        yf = last(sol.u)
    elseif mode == :sundman
        yf = HybridDifferentialDynamicProgramming.clock_endpoint(
            rtn_angle!, rtn_rate, [y; zero(y[1])], dt, forces)
    else
        throw(ArgumentError("continuous RTN flow requires a time or angular integrator"))
    end
    R, vr, vt, m = yf
    H = R * vt
    return [inv(2 / R - (vt * vt + vr * vr) / MU) / R_TARGET, H * vt / MU - 1, H * vr / MU, m]
end
