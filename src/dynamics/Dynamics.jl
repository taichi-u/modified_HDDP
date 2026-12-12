module Dynamics

using DifferentialEquations

struct PropagationError <: Exception
    retcode
    reached
    target
end

function Base.showerror(io::IO, e::PropagationError)
    print(io, "Propagation failed (", e.retcode, "), last sample ", e.reached, ", expected ", e.target)
end

# Model callers consume the last saved column as the terminal state.
function solve_to_endpoint(prob; kwargs...)
    sol = solve(prob, Vern7(); kwargs...)
    target = last(prob.tspan)
    reached = isempty(sol.t) ? nothing : last(sol.t)
    if !DifferentialEquations.SciMLBase.successful_retcode(sol) ||
            reached != target || !all(isfinite, last(sol.u))
        throw(PropagationError(sol.retcode, reached, target))
    end
    return sol
end

include("SolarSystemDynamics.jl")
include("TwoBodyPropagator.jl")
include("TwoBodySundmanPropagator.jl")

end
