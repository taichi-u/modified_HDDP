using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming

# Load Data
current_directory = dirname(abspath(@__FILE__))
iniguess = load_trjdata_from_toml(current_directory * "/../data/destiny_spiral_iniguess001.toml")
config = load_config_from_toml(current_directory * "/../data/destiny_spiral_config001.toml")

# 220 revolution + 42 deg (in true anomaly)
iniguess["phase"][1]["control_fwd"] = [zeros(22012), zeros(22012), zeros(22012)]


# Solve Problem
model = DestinySpiral()
prob = HDDP(model, iniguess)
hddp_status, trace, results = solve(prob; config...)

# Save Data
iniguess_reopt = save_trjdata_to_toml(results, current_directory * "/../data/destiny_spiral_optimal001.toml", title="Initial guess file for twobody problem", comment="This sample problem corresponds to used in MATLAB DDP")