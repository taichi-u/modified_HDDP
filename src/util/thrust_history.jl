export thrust_history, save_thrust_history

# Time is an extra quadrature for a Sundman arc. Deriving Δt from mass
# loss would be undefined at a coast. Carry the same integrated state across
# switches so the exported epochs belong to one continuous trajectory.
function stage_durations(model::TwoBodyProblem, traj)
    return fill(model.params.Δt * model.params.tsf, size(traj.u_all, 2))
end

function stage_durations(model::Union{TwoBodySundman, DestinySpiral}, traj)
    # ν [rad] — independent angle / 独立変数の角度
    # durations (N) [s] — integrated time per interval / 各区間で積分した経過時間
    function with_time!(dy, y, p, ν)
        r, v = view(y, 1:3), view(y, 4:6)
        n = length(y) - 1
        Dynamics.eom_tbp_sundman!(view(dy, 1:n), view(y, 1:n), p, ν)
        dy[end] = norm(r)^2 / norm(cross(r, v))
        return nothing
    end
    durations = zeros(size(traj.u_all, 2))
    x = traj.x_all[:, 1]
    for k in eachindex(durations)
        arc = make_propagator(model, [x; traj.u_all[:, k]], false)
        problem = Dynamics.ODEProblem(with_time!, [arc.x0; 0.0], arc.νspan, arc.kwargs)
        sol = Dynamics.solve_to_endpoint(problem; reltol = 1e-13, abstol = 1e-13,
                                         save_everystep = false, save_start = false)
        x = sol.u[end][1:7]
        x[7] > 0 || throw(ArgumentError("nonpositive mass during time reconstruction"))
        durations[k] = sol.u[end][end] * model.params.tsf
    end
    return durations
end

"""
    thrust_history(model, trajectory)

Return N+1 elapsed times in seconds and N physical thrust vectors in newtons.
Each column is constant on the associated interval. The flow-equivalent
force includes the commanded throttle or the Cartesian smoothing term.
For Sundman arcs the epochs are reconstructed from the initial state and the
entire control history. Measured mass changes always use the supplied nodes.
"""
function thrust_history(model::LowThrustModel, traj::Trajectory)
    # F (3 × N) [N] — delivered thrust / 各区間の実推力
    # h (N) [N] — force used for mass flow / 質量流量の計算に使う等価推力
    # dt [s], mass [kg], predicted [kg] — duration, mass drop, predicted use per interval
    # 各区間の時間、状態の質量差、指令から予測した消費量。N は区間数。
    n = size(traj.u_all, 2)
    n > 0 && size(traj.x_all) == (7, n + 1) ||
        throw(DimensionMismatch("expected N controls and N+1 seven-state nodes"))
    all(isfinite, traj.x_all) && all(>(0), traj.x_all[7, :]) && all(isfinite, traj.u_all) ||
        throw(ArgumentError("nonfinite command, state or invalid mass"))
    check_control_size(model, traj.u_all)
    native = uses_throttle(model)
    if native && !all(q -> 0 <= q[1] <= 1 && throttle_feasible(q, 8 * eps()), eachcol(traj.u_all))
        throw(ArgumentError("invalid throttle or direction"))
    end
    p = model.params
    scale = 1000 * p.msf * p.lsf / p.tsf^2
    F = cartesian_thrust(model, traj.u_all) .* scale
    magnitude = norm.(eachcol(F))
    h = native ? p.max_thrust .* scale .* traj.u_all[1, :] :
        sqrt.(magnitude.^2 .+ p.dm_eps * scale^2)
    dt = stage_durations(model, traj)
    all(x -> isfinite(x) && x > 0, dt) || throw(ArgumentError("invalid stage duration"))
    mass = (traj.x_all[7, 1:n] .- traj.x_all[7, 2:n + 1]) .* p.msf
    predicted = dt .* h ./ (1000 * p.g0 * p.isp * p.tsf)
    return (; elapsed_s = [0.0; cumsum(dt)], components_N = F, magnitude_N = magnitude,
            flow_equivalent_N = h, mass_used_kg = mass, predicted_mass_used_kg = predicted)
end

"""Save one row per constant-thrust interval with the start and end times."""
function save_thrust_history(model::LowThrustModel, traj::Trajectory, path)
    return write_thrust_history(thrust_history(model, traj), path)
end

function write_thrust_history(h, path)
    open(path, "w") do io
        println(io, "start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,flow_equivalent_N,mass_used_kg,predicted_mass_used_kg")
        for k in eachindex(h.magnitude_N)
            println(io, join((h.elapsed_s[k], h.elapsed_s[k + 1], h.components_N[:, k]...,
                h.magnitude_N[k], h.flow_equivalent_N[k], h.mass_used_kg[k],
                h.predicted_mass_used_kg[k]), ','))
        end
    end
    return path
end
