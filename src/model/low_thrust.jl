const LowThrustModel = Union{TwoBodyProblem, TwoBodySundman, DestinySpiral}

stage_value(::Union{TwoBodyProblem, TwoBodySundman}, x, u, k, p) = 0.0
stage_value(m::DestinySpiral, x, u, k, p) = spiral_barrier(m.params, view(x, :, k))

# Both Sundman models use the same weighted least-squares terminal cost.
# The Hessian also contains the residual-weighted constraint curvature.
const AngularModel = Union{TwoBodySundman, DestinySpiral}

function phase_cost_func(model::AngularModel, xf, p)
    ψ = phase_constraint_func(model, xf, p)
    return -model.params.cmf * xf[7] + ψ' * diagm(model.params.cxf) * ψ
end

function phase_cost_func_diff(model::AngularModel, xf, p, dϕ)
    return terminal_cost_diff(model, xf, p, dϕ,
        phase_constraint_func_diff(model, xf, p, Diffψx(model.num_phase_constraints, 7)))
end

terminal_cost_diff(model, xf, p, dϕ, dψ) = phase_cost_func_diff(model, xf, p, dϕ)

function terminal_cost_diff(model::AngularModel, xf, p, dϕ, dψ)
    ψ = phase_constraint_func(model, xf, p)
    weighted = 2 .* model.params.cxf .* ψ
    dϕ.dx .= dψ.dx' * weighted
    dϕ.dx[7] = -model.params.cmf
    dϕ.dxx .= 2 .* (dψ.dx' * Diagonal(model.params.cxf) * dψ.dx)
    for k in eachindex(ψ)
        @views dϕ.dxx .+= weighted[k] .* dψ.dxx[k, :, :]
    end
    return dϕ
end
