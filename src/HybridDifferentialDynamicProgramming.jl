module HybridDifferentialDynamicProgramming
using ValueHistories
using ForwardDiff
using Printf
using OSQP
using TensorOperations
using Dates
using TOML
using NamedTupleTools

export HDDP
export solve, cartesian_thrust, throttle_controls
export dynamics_func, dynamics_func_diff
export stage_cost_func, stage_cost_func_diff
export phase_cost_func, phase_cost_func_diff
export stage_constraint_func, stage_constraint_func_diff
export phase_constraint_func, phase_constraint_func_diff

abstract type HDDPModel end

include("dynamics/Dynamics.jl")
include("dynamics/propagation.jl")
include("dynamics/impulse_kepler.jl")
include("dynamics/sundman.jl")
include("core/differentials.jl")
include("core/trajectory.jl")
include("core/options.jl")
include("core/result.jl")

# Physical models and control coordinates / 力学モデルと制御表現
include("model/model_lqr.jl")
include("model/model_double_integrator.jl")
include("model/model_twobody.jl")
include("model/model_twobody_sundman.jl")
include("model/model_destiny_spiral.jl")
include("model/low_thrust.jl")
include("controls/cartesian.jl")
include("controls/throttle_direction.jl")
include("controls/throttle_angles.jl")
include("controls/bounds.jl")
include("dynamics/continuous_thrust.jl")
include("dynamics/two_body.jl")
include("dynamics/fixed_angle.jl")
include("core/phase.jl")
include("core/problem.jl")
include("core/policy.jl")
include("core/gains.jl")

# Local models, backward and forward passes / 二次近似と後退・前進計算
include("hddp/expansion.jl")
include("core/workspace.jl")
include("hddp/interphase.jl")
include("hddp/cyclic_boundary.jl")
include("hddp/trust_region.jl")
include("hddp/acceptance.jl")
include("hddp/variants.jl")
include("hddp/active_set.jl")
include("hddp/backward_sweep.jl")
include("hddp/forward_sweep.jl")
include("diagnostics/feasibility.jl")
include("diagnostics/kkt.jl")
include("diagnostics/curvature.jl")
include("hddp/optimality.jl")
include("hddp/solve.jl")

# Single-phase API and compatibility / 単相 API と従来版
include("hddp/single.jl")
include("hddp/legacy/diagnostics.jl")
include("hddp/legacy/forward_sweep.jl")
include("hddp/legacy/backward_sweep.jl")
include("hddp/legacy/solve.jl")
include("hddp/dispatch.jl")

include("io/hddp.jl")
include("io/history.jl")
include("io/single_policy.jl")
include("io/policy.jl")
include("io/msjl.jl")
include("io/msjl_phases.jl")
include("io/msjl_result.jl")

end # module HybridDifferentialDynamicProgramming
