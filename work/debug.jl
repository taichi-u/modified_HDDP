using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming

# Load Data
current_directory = dirname(abspath(@__FILE__))
iniguess = load_trjdata_from_toml(current_directory * "/../data/lqr_traj_iniguess001.toml")
config = load_config_from_toml(current_directory * "/../data/lqr_config001.toml")

# Solve Problem
model = LQR()
prob = HDDP(model, iniguess)
hddp_status, trace, results = solve(prob; config...)
# solve(prob, max_minor_iter=1000, trust_region=(; Δ_ini=1.0e+5, scaling_for_λ=1.0e-10), tol_feasible=1.0e-3)

# Save Data
save_trjdata_to_toml(results, current_directory * "/../data/lqr_traj_optimal001.toml", title="Initial guess file for LQR problem", comment="This sample problem corresponds to used in MATLAB DDP")