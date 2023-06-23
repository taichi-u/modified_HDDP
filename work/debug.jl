using Revise
using LinearAlgebra
using HybridDifferentialDynamicProgramming
using TOML

# Load Data
current_directory = dirname(abspath(@__FILE__))
iniguess = TOML.parsefile(current_directory * "/../data/doubleinteg_traj_iniguess001.toml")

prob = HDDP(iniguess)
trace = solve(prob)