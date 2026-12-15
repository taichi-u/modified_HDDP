export StaticParameter, ShootingPhase, MultiPhaseProblem, MultiPhaseTrajectory

"""
    StaticParameter(name, initial; lower=-Inf, upper=Inf, scale=max(1,abs(initial)))

A bounded scalar decision. Use the same parameter at multiple nodes to
tie values together. A numeric literal instead of a parameter fixes a value.
The scale is the physical change represented by a unit solver step.
"""
struct StaticParameter
    name::Symbol
    initial::Float64
    lower::Float64
    upper::Float64
    scale::Float64
    function StaticParameter(name, initial; lower = -Inf, upper = Inf, scale = max(1., abs(initial)))
        name isa Union{Symbol, AbstractString} && !isempty(string(name)) ||
            throw(ArgumentError("a parameter needs a name"))
        all(x -> x isa Real && !(x isa Bool), (initial, lower, upper, scale)) &&
            isfinite(initial) && lower < upper && lower <= initial <= upper &&
            0 < scale < Inf || throw(ArgumentError("invalid bounds, value or scale for $name"))
        new(Symbol(name), initial, lower, upper, scale)
    end
end

const NodeValue = Union{StaticParameter, Float64}
const LinearModel = Union{LQR, DoubleIntegrator}
node_value(p::StaticParameter) = p
node_value(v) = v isa Real && !(v isa Bool) && isfinite(v) ? Float64(v) :
    throw(ArgumentError("a node component must be a finite number or StaticParameter"))
lower_value(p::StaticParameter) = p.lower
lower_value(v::Float64) = v
state_units(::LinearModel) = ones(2)
function state_units(m::LowThrustModel)
    p = m.params
    return [fill(p.lsf, 3); fill(p.lsf / p.tsf, 3); p.msf]
end

"""
    ShootingPhase(model, controls; direction=:forward, duration_s=nothing,
                  optimize_controls=true)

Columns always follow increasing physical time, even for :backward. Controls
are in the original model units. TwoBodyProblem accepts a positive duration
in seconds or a StaticParameter. Discrete linear models retain their given
transition matrices and have no variable time step.
"""
struct ShootingPhase{M}
    model::M
    controls::Matrix{Float64}
    direction::Symbol
    duration_s::NodeValue
    optimize_controls::Bool
    function ShootingPhase(model, controls::AbstractMatrix; direction = :forward,
                           duration_s = nothing, optimize_controls::Bool = true)
        direction in (:forward, :backward) || throw(ArgumentError("invalid phase direction"))
        n = size(controls, 2)
        n > 0 && all(v -> v isa Real && !(v isa Bool) && isfinite(Float64(v)), controls) ||
            throw(ArgumentError("empty or invalid controls"))
        if model isa TwoBodyProblem
            dt = isnothing(duration_s) ? n * model.params.Δt * model.params.tsf : node_value(duration_s)
            lower_value(dt) > 0 || throw(ArgumentError("duration needs a strictly positive lower bound"))
            check_control_size(model, controls)
        elseif model isa LinearModel
            isnothing(duration_s) || throw(ArgumentError("discrete linear maps have no variable duration"))
            dt = Float64(n)
            size(controls, 1) == 1 || throw(DimensionMismatch("linear model requires scalar controls"))
            p = model.params
            size(p.a_mat) == (2, 2) && length(p.b_mat) == 2 && all(isfinite, p.a_mat) &&
                all(isfinite, p.b_mat) && isfinite(p.cu) && p.cu >= 0 ||
                throw(ArgumentError("invalid linear map or cost"))
            direction == :backward && !issuccess(lu(float.(p.a_mat); check = false)) &&
                throw(ArgumentError("backward linear dynamics require invertible A"))
        else
            throw(ArgumentError("shooting supports LQR, DoubleIntegrator and physical-time TwoBodyProblem"))
        end
        if uses_throttle(model)
            all(t -> 0 <= t <= 1, controls[1, :]) || throw(ArgumentError("invalid throttle"))
        end
        controls_feasible(model, controls, 8 * eps()) || throw(ArgumentError("controls exceed model bounds"))
        new{typeof(model)}(model, Matrix{Float64}(controls), direction, dt, optimize_controls)
    end
end
ShootingPhase(p::HDDP; kwargs...) = ShootingPhase(p.model, p.u_all_guess; kwargs...)

"""
    MultiPhaseProblem(phases, nodes; epoch_s=0, parameters=[],
                      objective=b->0.0, equalities=b->Float64[])

Specify one physical state per boundary (km, km/s, kg for TwoBodyProblem).
An interior node is shared by adjacent phases. A fixed number holds a
component, a StaticParameter makes it a bounded decision. All phases must
use a common inertial frame and center. Different model scales are allowed.

The differentiable callbacks receive b.states (columns in physical units),
b.epoch_s (boundary epochs), b.durations_s and b.p (named parameters). They
add to the stage or fuel objective and to the full-state shooting equalities.
For linear models the clock counts discrete steps. Original phase targets
and terminal penalties are replaced by the explicit boundary conditions.
"""
struct MultiPhaseProblem{F, G}
    phases::Vector{ShootingPhase}
    nodes::Matrix{NodeValue}
    epoch_s::NodeValue
    parameters::Vector{StaticParameter}
    index::Dict{Symbol, Int}
    objective::F
    equalities::G
    function MultiPhaseProblem(phases, nodes; epoch_s = 0., parameters = StaticParameter[],
                               objective = b -> 0., equalities = b -> Float64[])
        arcs = ShootingPhase[phases...]
        !isempty(arcs) || throw(ArgumentError("at least one phase is required"))
        physical = first(arcs).model isa TwoBodyProblem
        nx = physical ? 7 : 2
        all(a -> (a.model isa TwoBodyProblem) == physical, arcs) ||
            throw(ArgumentError("incompatible state spaces"))
        x = nodes isa AbstractMatrix ? nodes : hcat(nodes...)
        size(x) == (nx, length(arcs) + 1) || throw(DimensionMismatch("expected one state per boundary"))
        states = Matrix{NodeValue}(node_value.(x))
        if physical
            all(m -> lower_value(m) > 0, states[7, :]) ||
                throw(ArgumentError("all masses need a strictly positive lower bound"))
            for i in axes(states, 2)
                if all(x -> x isa Float64, states[1:3, i]) && all(iszero, states[1:3, i])
                    throw(ArgumentError("a boundary cannot be at the gravity center"))
                end
            end
            for a in arcs
                m = a.model.params
                isfinite(m.cmf) && m.cmf >= 0 || throw(ArgumentError("invalid fuel weight"))
            end
        end
        epoch = node_value(epoch_s)
        vars, index = StaticParameter[], Dict{Symbol, Int}()
        for p in (states..., epoch, (a.duration_s for a in arcs)..., parameters...)
            p isa StaticParameter || continue
            if haskey(index, p.name)
                vars[index[p.name]] == p || throw(ArgumentError("inconsistent definition of $(p.name)"))
            else
                push!(vars, p)
                index[p.name] = length(vars)
            end
        end
        all(p -> p isa StaticParameter, parameters) || throw(ArgumentError("invalid extra parameters"))
        new{typeof(objective), typeof(equalities)}(arcs, states, epoch, vars, index, objective, equalities)
    end
end

"""Chronological trajectories with native model states plus physical boundary data."""
struct MultiPhaseTrajectory
    phases::Vector{Trajectory}
    p::Vector{Float64}
    parameters::NamedTuple
    nodes::Matrix{Float64}
    epoch_s::Vector{Float64}
    durations_s::Vector{Float64}
    λ::Vector{Float64}
    residual::Vector{Float64}
    cost::Float64
end

# Keep a single dimensionless parameter vector. Dispatch on the slot type
# so that a fixed value is not confused with a variable index.
# The feasible projection handles the optimization bounds. Avoid suppressing
# the derivative at an active bound when differentiating the callbacks.
parameter_value(p, δ) = p.initial + δ * p.scale
parameter_value(p, δ::Float64) = clamp(p.initial + δ * p.scale, p.lower, p.upper)

function boundaries(prob, y)
    vals = [parameter_value(p, y[i]) for (i, p) in enumerate(prob.parameters)]
    return physical_boundaries(prob, vals)
end

function physical_boundaries(prob, vals)
    # states (nx × nodes) — physical two-body states [km, km/s, kg] / 二体問題の物理状態
    # epochs, durations — seconds for two-body arcs, steps for linear models / 二体問題は秒、線形系はステップ数
    readslot(x::Float64) = x
    readslot(p::StaticParameter) = vals[prob.index[p.name]]
    states = readslot.(prob.nodes)
    durations = [readslot(a.duration_s) for a in prob.phases]
    epochs = readslot(prob.epoch_s) .+ [0.; cumsum(durations)]
    p = NamedTuple{Tuple(v.name for v in prob.parameters)}(Tuple(vals))
    return (; states, epoch_s = epochs, durations_s = durations, p)
end

function boundary_terms(prob, b)
    cost, eq = prob.objective(b), prob.equalities(b)
    cost isa Real && !(cost isa Bool) && eq isa AbstractVector &&
        all(x -> x isa Real && !(x isa Bool), eq) ||
        throw(ArgumentError("objective must be scalar and equalities a vector"))
    return [cost; eq]
end

# Dynamic control blocks always follow the small vector of static parameters.
struct ShootingLayout
    y0::Vector{Float64}
    lower::Vector{Float64}
    upper::Vector{Float64}
    controls::Vector{UnitRange{Int}}
    scales::Vector{Float64}
end

function ShootingLayout(prob::MultiPhaseProblem)
    # y (ny) — static offsets (p − p₀)/scale, then one block per free arc
    # 静的変数の無次元増分の後に、自由な弧の制御を区間順に格納する。
    # Two-body blocks use F/Fmax or (τ, τd). Linear controls retain model units.
    # 二体問題は最大推力比または (τ, τd)、線形系の制御はモデル単位。
    y = zeros(length(prob.parameters))
    lo = Float64[(p.lower - p.initial) / p.scale for p in prob.parameters]
    hi = Float64[(p.upper - p.initial) / p.scale for p in prob.parameters]
    ranges, scales = UnitRange{Int}[], Float64[]
    for a in prob.phases
        u = a.controls
        cone = uses_throttle(a.model)
        scale = a.model isa TwoBodyProblem && !cone ? a.model.params.max_thrust : 1.
        push!(scales, iszero(scale) ? 1. : scale)
        start = length(y) + 1
        if a.optimize_controls && a.model.params.max_thrust > 0
            q = cone ? vcat(u[1:1, :], u[2:4, :] .* u[1:1, :]) : u ./ last(scales)
            append!(y, vec(q))
        end
        push!(ranges, start:length(y))
    end
    return ShootingLayout(y, lo, hi, ranges, scales)
end
