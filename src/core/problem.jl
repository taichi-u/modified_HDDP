initial_controls(model, x0, controls, λ) = controls

function initial_controls(::Union{LQR, DoubleIntegrator}, x0, controls, λ)
    length(x0) == length(λ) == 2 && size(controls, 1) == 1 && size(controls, 2) > 0 ||
        throw(DimensionMismatch("expected two states, one control per interval and two multipliers"))
    all(isfinite, x0) && all(isfinite, controls) && all(isfinite, λ) ||
        throw(ArgumentError("initial state, controls and multipliers must be finite"))
    return controls
end

"""
    HDDP(model, iniguess)
    HDDP([phase1, phase2, ...])

Both forms use the same phase recursion. Model inputs keep the single-trajectory
return type. Explicit phases expose the full per-phase result and trace.
"""
abstract type HDDP end

"""
# Hybrid Differential Dynamic Programming

# Arguments
- `nₓ` : Dimension of the state vector
- `nᵤ` : Dimension of the control vector
- `nₚ` : Dimension of the static parameter vector
- `n_g` : Number of stage constraints
- `n_λ` : Number of phase constraints
- `n_stage` : Number of stages
- `m_phase` : Number of phases
- `x0` : Initial state
- `u_all_guess` : Initial guess of control inputs
- `λ` : Lagrange multiplier
- `p` : Static parameters
"""
struct ModelHDDP{T<:HDDPModel} <: HDDP
    # Fields
    model::T # Model of the problem
    nₓ::Int # State dimension / 状態次元
    nᵤ::Int # Control dimension / 制御次元
    nₚ::Int # Static parameter count / 静的パラメータ数
    n_g::Int # Stage inequalities / 区間ごとの不等式数
    n_λ::Int # Terminal equalities / 終端等式数
    n_stage::Int # Intervals / 区間数
    m_phase::Int # Phases / フェーズ数
    x0::Array{Float64, 1} # Initial state / 初期状態
    u_all_guess::Array{Float64, 2} # Initial controls / 初期制御履歴
    λ::Array{Float64, 1} # Terminal multipliers / 終端乗数
    p::Array{Float64, 1} # Static parameters / 静的パラメータ

    # Constructor of the Struct
    function ModelHDDP(model::T, iniguess) where {T<:HDDPModel}
        length(iniguess["phase"]) == 1 || throw(ArgumentError("model input requires one phase, use HDDP([phase1, ...]) for multiple phases"))
        # Getting Initial Guess Data
        x0_ = iniguess["phase"][1]["state_node"]
        u_all_guess_ = reduce(hcat, iniguess["phase"][1]["control_fwd"])'
        λ_ = iniguess["phase"][1]["lagrange_multiplier"]
        p_ = iniguess["phase"][1]["static_param"]
        u_all_guess_ = initial_controls(model, x0_, u_all_guess_, λ_)
        all(isfinite, p_) || throw(ArgumentError("static parameters must be finite"))

        # Calculate the dimensions of the state/control vector and the number of time steps
        nₓ_ = length(x0_)
        nᵤ_ = size(u_all_guess_, 1)
        nₚ_ = length(p_)
        n_stage_ = size(u_all_guess_, 2)

        # Substitute the value to the fields
        new{T}(
            model,
            nₓ_,
            nᵤ_,
            nₚ_,
            model.num_stage_constraints, # n_g
            model.num_phase_constraints, # n_λ
            n_stage_,
            length(iniguess["phase"]),            #= m_phase_ =#
            x0_,
            u_all_guess_,
            λ_,
            p_,)
    end
end

HDDP(model::HDDPModel, iniguess) = ModelHDDP(model, iniguess)

const LinearModel = Union{LQR, DoubleIntegrator}

"""One or more phases solved by the same second-order backward recursion."""
struct RecursiveHDDP <: HDDP
    phases::Vector{HDDPPhase}
    function RecursiveHDDP(phases::AbstractVector{HDDPPhase})
        isempty(phases) && throw(ArgumentError("no phases"))
        new(copy(phases))
    end
end
RecursiveHDDP(phases::HDDPPhase...) = RecursiveHDDP(collect(HDDPPhase, phases))

HDDP(phases::AbstractVector{HDDPPhase}) = RecursiveHDDP(phases)
HDDP(phase::HDDPPhase, rest::HDDPPhase...) = RecursiveHDDP(phase, rest...)
RecursiveHDDP(prob::ModelHDDP; kwargs...) = HDDP(HDDPPhase(prob; kwargs...))

# Eq. (6). Use exact scalar bounds instead of their squared representation.
# 式 (6) の上下限を直接使用する。固定の p は最適化する w と区別する。
function HDDPPhase(prob::ModelHDDP; u_scale = ones(prob.nᵤ), λ_scale = ones(prob.n_λ))
    m = prob.model
    m isa LowThrustModel && return two_body_phase(prob, u_scale, λ_scale)
    m isa LinearModel || throw(ArgumentError("supply differentiable HDDPPhase callbacks for this model"))
    limit = m.params.max_thrust
    return HDDPPhase(clamp.(prob.u_all_guess, -limit, limit);
        initial = w -> prob.x0, λ = prob.λ,
        dynamics = (x, u, w, k) -> dynamics_func(m, x, u, k, prob.p),
        stage_cost = (x, u, w, k) -> stage_value(m, x, reshape(u, :, 1), 1, prob.p),
        phase_cost = (x, w, xn, wn) -> phase_cost_func(m, x, prob.p),
        equalities = (x, w, xn, wn) -> phase_constraint_func(m, x, prob.p),
        u_lower = [-limit], u_upper = [limit], u_scale, λ_scale)
end
