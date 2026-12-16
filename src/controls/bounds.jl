using LinearAlgebra

function check_thrust_limit(limit)
    limit isa Real && !(limit isa Bool) && isfinite(limit) && limit >= 0 || throw(ArgumentError("max_thrust must be finite and nonnegative"))
end

# Custom models may define their own constraints without a thrust bound.
function controls_feasible(model, u_all, tol)
    all(isfinite, u_all) || return false
    uses_throttle(model) && return all(q -> throttle_feasible(q, tol), eachcol(u_all))
    hasproperty(model, :params) && hasproperty(model.params, :max_thrust) || return true
    return all(u -> norm(u) <= model.params.max_thrust + tol, eachcol(u_all))
end

function saturate!(u, limit)
    check_thrust_limit(limit)
    n = norm(u)
    if n > limit
        u .*= limit / n
    end
    return u
end

# The magnitude and direction constraints have different units from the
# physical thrust bound. Never project a four-control column onto a force ball.

function project_control!(model, u)
    if uses_throttle(model)
        u[1] = clamp(u[1], 0, 1)
        saturate!(view(u, 2:4), 1.0)
    else
        saturate!(u, model.params.max_thrust)
    end
    return u
end

function stage_constraint_func(model::LowThrustModel, x, u, t, p)
    # g ≤ 0 — one squared force residual or three dimensionless bounds per stage
    # 各区間で直交形式は推力二乗の差、4変数形式は無次元の3不等式。
    check_control_size(model, u)
    if uses_throttle(model)
        τ = u[1:1, :]
        return vcat(-τ, τ .- 1, sum(abs2, u[2:4, :]; dims = 1) .- 1)
    end
    g = u[1, :].^2 .+ u[2, :].^2 .+ u[3, :].^2 .- model.params.max_thrust^2
    return reshape(g, 1, :)
end

function stage_constraint_func_diff(model::LowThrustModel, x, u, t, p, dg)
    check_control_size(model, u)
    dg.dx .= 0
    dg.du .= 0
    dg.dp .= 0
    if uses_throttle(model)
        dg.du[1, 1, :] .= -1
        dg.du[2, 1, :] .= 1
        dg.du[3, 2:4, :] .= 2 .* u[2:4, :]
    else
        dg.du[1, :, :] = 2 .* u
    end
    return dg
end

function native_bounds(model)
    limit = model.params.max_thrust
    if uses_throttle(model)
        return (; u_lower = [0., -Inf, -Inf, -Inf], u_upper = [1., Inf, Inf, Inf],
                inequalities = (x, u, w, k) -> [sum(abs2, u[2:4]) - 1.])
    end
    return (; u_lower = fill(-limit, 3), u_upper = fill(limit, 3),
            inequalities = (x, u, w, k) -> [sum(abs2, u) - limit^2])
end

# Native directions live in the unit ball. Reapply the physical bound after
# feedback since Eq. (40) is only a tangent approximation to a curved surface.
# 方向ベクトルの有効制約は接平面近似なので、前進時に物理上限を再適用する。
function enforce_native_bounds!(p, u, k)
    F = p.dynamics
    if F isa FixedAngleMap || (F isa TwoBodyMap && F.command === native_command)
        project_control!(F.model, u)
        all(p.u_lower[:, k] .<= u .<= p.u_upper[:, k]) ||
            throw(DomainError(u, "bounded command violates component bounds"))
    end
    return u
end
