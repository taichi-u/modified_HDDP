using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming
using TOML

# Load Data
current_directory = dirname(abspath(@__FILE__))
iniguess = TOML.parsefile(current_directory * "/../data/doubleinteg_traj_iniguess001.toml")

prob = HDDP(iniguess)
hddp_status, trace, x_all, u_all, l_cost_all, ϕ_cost, ψ_constr = solve(prob, max_minor_iter=100, Δ_trust_region_ini=1.0e+5, trust_region_scaling_for_λ=1.0e-10, safe_guard_param_1=1.0e+1, tol_feasible=1.0e+10)