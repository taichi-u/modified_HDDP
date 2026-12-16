# η = dt/dν, ν the swept angle in radians / 軌道角に対する時間の変化率
function sundman_rate(y)
    r, v = view(y, 1:3), view(y, 4:6)
    h = norm(cross(r, v))
    h > 0 || throw(DomainError(h, "undefined Sundman angle"))
    return dot(r, r) / h
end

function angular_clock!(dy, y, args, s)
    # s = ν / Δν, y = [r; v; m; command; t] / 正規化角度、状態・一定指令・モデル時刻
    p, Δν = args
    indices = 1:(length(y) - 1)
    Dynamics.eom_tbp!(view(dy, indices), view(y, indices), p, s)
    dy[end] = 1
    dy .*= Δν * sundman_rate(y)
    return nothing
end

function clock_endpoint(rhs!, rate, y, dt, p)
    # Shooting on the clock only. Two extra Newton steps recover both AD orders.
    # 時刻の一変数方程式を解く。収束後も二回補正し、二階感度まで含める。
    Δν = dt / rate(y)
    converged = 0
    for _ in 1:14
        prob = Dynamics.ODEProblem(rhs!, y, (0., 1.), (p, Δν))
        sol = Dynamics.solve_to_endpoint(prob; reltol = 2e-13, abstol = 2e-14,
                                          save_everystep = false, save_start = false)
        yf = last(sol.u)
        residual = yf[end] - dt
        if abs(residual) <= 1e-12 * max(1., abs(dt))
            converged += 1
            converged >= 3 && return yf
        else
            converged = 0
        end
        Δν -= residual / rate(yf)
    end
    throw(DomainError(dt, "Sundman clock failed to reach the time node"))
end
