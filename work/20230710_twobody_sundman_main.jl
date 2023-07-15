using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming

# Load Data
current_directory = dirname(abspath(@__FILE__))
# iniguess = load_trjdata_from_toml(current_directory * "/../data/twobody_traj_optimal001.toml")
iniguess = load_trjdata_from_toml(current_directory * "/../data/twobodysundman_traj_iniguess103.toml")
config = load_config_from_toml(current_directory * "/../data/twobodysundman_config101.toml")

# iniguess["phase"][1]["control_fwd"] = [zeros(10000), zeros(10000), zeros(10000)]

# Set Up Parameters
_lsf = 1.0e5
_tsf = 1.0e5
_msf = 1.0e3

# Solve Problem
model = TwoBodySundman(; max_thrust=7.0e-4 / (_msf * _lsf / _tsf^2))
prob = HDDP(model, iniguess)
hddp_status, trace, results = solve(prob; config...)

# Save Data
iniguess_reopt = save_trjdata_to_toml(results, current_directory * "/../data/twobodysundman_traj_optimal103.toml", title="Initial guess file for twobody problem", comment="This sample problem corresponds to used in MATLAB DDP")