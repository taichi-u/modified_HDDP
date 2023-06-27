using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming
using TOML
using NamedTupleTools

# Load Data
current_directory = dirname(abspath(@__FILE__))
iniguess = TOML.parsefile(current_directory * "/../data/doubleinteg_traj_optimal001.toml")
config = TOML.parsefile(current_directory * "/../data/doubleinteg_config001.toml")

# f_helper(x) = x
# f_helper(d::Dict) = NamedTuple(Symbol(k) => f_helper(v) for (k, v) in d)
# symbol_nt(d::Dict) = f_helper(d)

# config2 = symbol_nt(config)

prob = HDDP(iniguess)
hddp_status, trace, x_all, u_all, λ, p, l_cost_all, ϕ_cost, ψ_constr = solve(prob)

# Reoptimization
iniguess_reopt = deepcopy(iniguess)
iniguess_reopt["phase"][1]["control_fwd"] = [vec(u_all)]
u_all_guess_ = reduce(hcat, iniguess_reopt["phase"][1]["control_fwd"])'
iniguess_reopt["phase"][1]["lagrange_multiplier"] = λ

prob_reopt = HDDP(iniguess_reopt)
hddp_status, trace, x_all, u_all, λ, p, l_cost_all, ϕ_cost, ψ_constr = solve(prob_reopt)