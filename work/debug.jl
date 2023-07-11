using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming

# Load Data
current_directory = dirname(abspath(@__FILE__))
# iniguess = load_trjdata_from_toml(current_directory * "/../data/twobody_traj_optimal001.toml")
iniguess = load_trjdata_from_toml(current_directory * "/../data/twobodysundman_traj_iniguess001.toml")
config = load_config_from_toml(current_directory * "/../data/twobodysundman_config001.toml")

iniguess["phase"][1]["control_fwd"] = [zeros(1000), zeros(1000), zeros(1000)]

# Solve Problem
model = TwoBodySundman()
prob = HDDP(model, iniguess)
hddp_status, trace, results = solve(prob; config...)

# Save Data
iniguess_reopt = save_trjdata_to_toml(results, current_directory * "/../data/twobodysundman_traj_optimal001.toml", title="Initial guess file for twobody problem", comment="This sample problem corresponds to used in MATLAB DDP")