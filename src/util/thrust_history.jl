export thrust_history, save_thrust_history

# Time is an extra quadrature for a Sundman arc. Deriving Δt from mass
# loss would be undefined at a coast. Reuse the very same stage RHS.
stage_seconds(model::TwoBodyProblem, x, u) = model.params.Δt * model.params.tsf
function stage_seconds(model::Union{TwoBodySundman,DestinySpiral}, x, u)
    arc = make_propagator(model, [x; u], false)
    function with_time!(dy, y, p, ν)
        r, v = view(y,1:3), view(y,4:6)
        Dynamics.eom_tbp_sundman!(view(dy,1:length(y)-1), view(y,1:length(y)-1), p, ν)
        dy[end] = norm(r)^2 / norm(cross(r, v))
        return nothing
    end
    problem = Dynamics.ODEProblem(with_time!, [arc.x0; 0.0], arc.νspan, arc.kwargs)
    sol = Dynamics.solve_to_endpoint(problem; reltol=1e-11, abstol=1e-12, save_everystep=false)
    return sol.u[end][end] * model.params.tsf
end

"""
    thrust_history(model, trajectory)

Return N+1 elapsed times in seconds and N physical thrust vectors in newtons.
Each column is constant on the associated interval. The flow-equivalent
force includes the commanded throttle or the Cartesian smoothing term.
Sundman stages require a separate time quadrature, including at zero thrust.
"""
function thrust_history(model::LowThrustModel, z::Trajectory)
    n = size(z.u_all, 2)
    n > 0 && size(z.x_all) == (7, n+1) ||
        throw(DimensionMismatch("expected N controls and N+1 seven-state nodes"))
    all(isfinite, z.x_all) && all(>(0), z.x_all[7,:]) && all(isfinite, z.u_all) ||
        throw(ArgumentError("nonfinite command, state or invalid mass"))
    check_control_size(model, z.u_all)
    native = uses_throttle(model)
    if native && !all(q -> 0 <= q[1] <= 1 && throttle_feasible(q, 8eps()), eachcol(z.u_all))
        throw(ArgumentError("invalid throttle or direction"))
    end
    p = model.params
    scale = 1000 * p.msf * p.lsf / p.tsf^2
    F = cartesian_thrust(model, z.u_all) .* scale
    magnitude = norm.(eachcol(F))
    h = native ? p.max_thrust .* scale .* z.u_all[1,:] :
        sqrt.(magnitude.^2 .+ p.dm_eps * scale^2)
    dt = [stage_seconds(model, z.x_all[:,k], z.u_all[:,k]) for k in 1:n]
    all(x -> isfinite(x) && x > 0, dt) || throw(ArgumentError("invalid stage duration"))
    mass = (z.x_all[7,1:n] .- z.x_all[7,2:n+1]) .* p.msf
    predicted = dt .* h ./ (1000 * p.g0 * p.isp * p.tsf)
    return (; elapsed_s=[0.0; cumsum(dt)], components_N=F, magnitude_N=magnitude,
            flow_equivalent_N=h, mass_used_kg=mass, predicted_mass_used_kg=predicted)
end

"""Save one row per constant-thrust interval with the start and end times."""
function save_thrust_history(model::LowThrustModel, z::Trajectory, path)
    h = thrust_history(model, z)
    open(path, "w") do io
        println(io, "start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,flow_equivalent_N,mass_used_kg,predicted_mass_used_kg")
        for k in eachindex(h.magnitude_N)
            println(io, join((h.elapsed_s[k], h.elapsed_s[k+1], h.components_N[:,k]...,
                h.magnitude_N[k], h.flow_equivalent_N[k], h.mass_used_kg[k],
                h.predicted_mass_used_kg[k]), ','))
        end
    end
    return path
end
