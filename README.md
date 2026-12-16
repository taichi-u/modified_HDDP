# Hybrid Differential Dynamic Programming in Julia

This is an independent development copy of [Naoya Ozaki's HDDP solver](https://github.com/naoyaozaki/HybridDifferentialDynamicProgramming.jl).
The Julia package name remains `HybridDifferentialDynamicProgramming`.

## Run the package

The changes in [PR #2](https://github.com/taichi-u/modified_HDDP/pull/2) are on the review branch. Clone that branch and instantiate the Julia environment.

```sh
git clone --branch codex/hddp-correctness https://github.com/taichi-u/modified_HDDP.git
cd modified_HDDP
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
```

For the Windows setup with package images disabled, use
`julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/test-windows.jl`.

## Low-thrust models

`TwoBodyProblem`, `TwoBodySundman` and `DestinySpiral` use three Cartesian
force components by default. Select `magnitude_relaxed_direction` to use
four controls per interval and consume exactly zero propellant at zero
throttle. Existing three-row initial guesses within the thrust limit are
converted on load.

```julia
using HybridDifferentialDynamicProgramming
model = TwoBodyProblem(control_formulation=:magnitude_relaxed_direction)
initial = load_trjdata_from_toml("data/twobody_traj_iniguess001.toml")
opts = load_config_from_toml("data/twobody_config001.toml")
status, trace, z = solve(HDDP(model, initial); opts..., is_silent=true)
@assert status == :solved
save_thrust_history(model, z, "thrust.csv")
```

```sh
julia --project=. scripts/plot-thrust.jl thrust.csv figures
```

The four rows of `z.u_all` store throttle τ and direction d, with 0 ≤ τ ≤ 1
and ‖d‖ ≤ 1. The physical force is Tmax τ d, and mass flow is based on
Tmax τ even if ‖d‖ < 1. The CSV reports the magnitude and three signed
components in newtons, flow-equivalent force, and interval mass balance.
The plotting script writes `thrust-magnitude`, `thrust-x`, `thrust-y` and
`thrust-z`, a three-axis `thrust-components` plot and a four-panel
`thrust-history` plot as PDF and PNG files. For histories longer than
1,000 intervals, `thrust-first-300` gives a closer view of the switches.

The four-control mode defaults to a projected first-order search in (τ, τd)
to allow restart from a coast. Use `solve(problem; throttle_step="hddp")`
for the quadratic HDDP update. Cartesian models always use HDDP. See the
[numerical checks and figures](docs/review/2026-12-12-thrust/README.md),
the [interactive histories](docs/review/2026-12-12-thrust/thrust-viewer.html)
and the [Marp slides in Japanese](docs/review/2026-12-12-thrust/hddp-thrust.pdf).

Download `thrust-viewer.html` and open it in a browser to inspect all six
examples or load another `thrust.csv` locally.

## MSJL low-thrust TOML files

Use the [MSJL example and HDDP supplement](data/msjl/README.md) to optimize
one fixed-time, two-body forward arc. The following command writes the
updated guess, a restartable HDDP supplement, a thrust CSV and figures to a
new directory.

```sh
julia --project=. scripts/run-msjl.jl data/msjl/config-native001.toml data/msjl/iniguess001.toml data/msjl/hddp-native001.toml result-native --plot
```

See the [Cartesian example](docs/review/2026-12-12-msjl/hddp-msjl.pdf)
and [solver corrections](docs/review/2026-12-12-fixes/hddp-fixes.pdf).

## Reference

1. David H. Jacobson, and David Q. Mayne, "Differential Dynamic Programming," New York: American Elsevier Pub. Co., 1970.
2. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 1: Theory," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
3. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 2: Application," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
