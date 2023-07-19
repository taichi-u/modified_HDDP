using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming

# Load Data
current_directory = dirname(abspath(@__FILE__))
iniguess = load_trjdata_from_toml(current_directory * "/../data/destiny_spiral_iniguess202.toml")
config = load_config_from_toml(current_directory * "/../data/destiny_spiral_config001.toml")

# 120 revolution
# iniguess["phase"][1]["control_fwd"] = [zeros(12000), zeros(12000), zeros(12000)]


# Solve Problem
model = DestinySpiral()
prob = HDDP(model, iniguess)
hddp_status, trace, results = solve(prob; config...)

# Save Data
iniguess_reopt = save_trjdata_to_toml(results, current_directory * "/../data/destiny_spiral_optimal202.toml", title="Initial guess file for twobody problem", comment="This sample problem corresponds to used in MATLAB DDP")

# Reoptimization
# prob_reopt = HDDP(model, iniguess_reopt)
# hddp_status, trace, results = solve(prob_reopt; config...)

# iniguess_reopt = save_trjdata_to_toml(results, current_directory * "/../data/twobody_traj_optimal002.toml", title="Initial guess file for two-body problem", comment="This sample problem corresponds to used in MATLAB DDP")