uses_throttle(model) = false
uses_throttle(model::LowThrustModel) = model.params.control_formulation == Dynamics.RELAXED

function check_control_size(model::LowThrustModel, u)
    n = uses_throttle(model) ? 4 : 3
    size(u, 1) == n || throw(DimensionMismatch("expected $n control rows"))
end

"""Return the Cartesian thrust history in model force units (3 × stages)."""
function cartesian_thrust(model::LowThrustModel, u::AbstractMatrix)
    # u (nu × N) — Cartesian forces or dimensionless (τ, d) / 直交推力または無次元指令
    # F = Tmax τ d (3 × N) — model force units / モデル単位の推力。N は区間数。
    check_control_size(model, u)
    uses_throttle(model) || return copy(u)
    return model.params.max_thrust .* u[1:1, :] .* u[2:4, :]
end

function initial_controls(model::LowThrustModel, x0, controls, λ)
    length(x0) == 7 || throw(DimensionMismatch("low thrust requires seven states"))
    all(isfinite, x0) && x0[7] > 0 && norm(x0[1:3]) > 0 ||
        throw(ArgumentError("expected finite states, positive mass and nonzero position"))
    all(isfinite, controls) && all(isfinite, λ) ||
        throw(ArgumentError("controls and multipliers must be finite"))
    length(λ) == model.num_phase_constraints ||
        throw(DimensionMismatch("wrong number of terminal multipliers for this model"))
    size(controls, 2) > 0 || throw(ArgumentError("at least one control interval is required"))
    if uses_throttle(model) && size(controls, 1) == 3
        return throttle_controls(controls, model.params.max_thrust)
    end
    check_control_size(model, controls)
    if uses_throttle(model)
        all(q -> 0 <= q[1] <= 1 && throttle_feasible(q, 8 * eps()), eachcol(controls)) ||
            throw(ArgumentError("initial throttle or direction is outside its bounds"))
    end
    return controls
end
