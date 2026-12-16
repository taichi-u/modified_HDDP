# Hybrid Differential Dynamic Programming in Julia

This is an independent development copy of [Naoya Ozaki's HDDP solver](https://github.com/naoyaozaki/HybridDifferentialDynamicProgramming.jl).
The Julia package name remains `HybridDifferentialDynamicProgramming`.

[Numerical notation and source guide / 数式と実装の対応表](docs/notation.md)

## Run the package

The phase and policy branch builds on [PR #2](https://github.com/taichi-u/modified_HDDP/pull/2).
Clone the review branch and instantiate the Julia environment.

```sh
git clone --branch codex/hddp-phases https://github.com/taichi-u/modified_HDDP.git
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
status, trace, traj = solve(HDDP(model, initial); opts..., is_silent=true)
@assert status == :solved
save_thrust_history(model, traj, "thrust.csv")
```

```sh
julia --project=. scripts/plot-thrust.jl thrust.csv figures
```

The four rows of `traj.u_all` store throttle τ and direction d, with 0 ≤ τ ≤ 1
and ‖d‖ ≤ 1. The physical force is Tmax τ d, and mass flow is based on
Tmax τ even if ‖d‖ < 1. The CSV reports the magnitude and three signed
components in newtons, flow-equivalent force, and interval mass balance.
The plotting script writes `thrust-magnitude`, `thrust-x`, `thrust-y` and
`thrust-z`, a three-axis `thrust-components` plot and a four-panel
`thrust-history` plot as PDF and PNG files. For histories longer than
1,000 intervals, `thrust-first-300` gives a closer view of the switches.

The four-control mode defaults to a projected first-order search in (τ, τd)
to allow restart from a coast. Use `solve(problem; throttle_step="hddp")`
for the quadratic HDDP update. In `solve(::HDDP)`, Cartesian controls use
the quadratic step. See the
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

## Free boundary states, mass, time and multiple phases

[This example](data/msjl/phases/README.md) solves a two-body transfer from
zero thrust, propagating forward from departure and backward from arrival.
It frees all seven components of the common node, final mass, departure
epoch and the first flight time. The restart uses the original configuration
plus the two new TOML files. To also vary launch mass, departure vx, arrival
vy and both durations with a free arrival date, use the
[alternative supplement](data/msjl/phases/hddp-free.toml) with the same MSJL inputs.

```sh
julia --project=. scripts/run-phases.jl data/msjl/phases/config.toml data/msjl/phases/iniguess.toml data/msjl/phases/hddp.toml transfer --plot
julia --project=. scripts/run-phases.jl data/msjl/phases/config.toml transfer/iniguess.toml transfer/hddp-result.toml again
```

```julia
using HybridDifferentialDynamicProgramming
c = load_msjl_phases("data/msjl/phases/config.toml", "data/msjl/phases/iniguess.toml", "data/msjl/phases/hddp.toml")
status, trace, traj = solve(c.problem; c.options...)
@show status traj.parameters traj.epoch_s traj.nodes[7, :]
files = save_msjl_phases(c, status, trace, traj, "transfer-api")
```

`solve(::MultiPhaseProblem)` uses projected multiple shooting, with
first derivatives of the transitions, a regularized equality step and
a merit line search. The original `solve(::HDDP)` remains available.
Use `StaticParameter` in place of a fixed number in a boundary state,
epoch or positive two-body duration. The optional `objective` and
`equalities` callbacks receive physical boundaries and named parameters.
Discrete LQR and DoubleIntegrator phases retain their fixed time grid.
All phases share continuous states. Gravity is two-body in a common
inertial frame. There are no flyby resets or ephemeris constraints.

The [numerical review](docs/review/2026-12-12-phases/README.md) includes
analytic comparisons, allocation measurements, the MSJL reader check
and [Marp slides](docs/review/2026-12-12-phases/hddp-phases.pdf).

## Reusing a feedback policy

```julia
using HybridDifferentialDynamicProgramming
p = HDDP(LQR(), load_trjdata_from_toml("data/lqr_traj_iniguess001.toml"))
status, trace, traj = solve(p; policy_file="lqr-policy.toml")
s = load_policy_from_toml("lqr-policy.toml")
u = policy_control(p.model, s, 1, p.x0)
α, β, γ = traj.policy.α_all, traj.policy.β_all, traj.policy.γ_all
```

`solve` keeps one snapshot by default. In HDDP it contains the final converged
sweep or the last accepted sweep and its **pre-update** operating point.
A failed or zero-iteration run with no usable sweep returns `traj.policy === nothing`
and writes no policy. A projected run instead reports `method = :linearized` for
a separate local controller with frozen parameters and unit control regularization
around the returned trajectory. This feedback uses first variations and a
Gauss–Newton terminal metric. It is evaluated before projection and does not
differentiate the active set. It is not a record of the projected step.

In interval k the raw increment is
`α[:, k] + β[:, :, k] * (x - x_ref[:, i]) + γ[:, :, k] * Δλ`, with `i=k` for forward
and `i=k+1` for backward propagation. Use `policy_control` with the same model
for the stored step cap, units and projection. The cone controller updates
(τ, τd) and returns (τ, d). Set `Δλ=zeros(length(s.λ_ref))` to suppress the
stored multiplier increment. Check the status before using the trajectory.

Use `record_policy=false` to omit the snapshot. `save_trjdata_to_toml` includes
it by default, with `include_policy=false` for a compact restart.
`save_msjl_result` writes a separate `hddp-policy.toml` when available.
`save_msjl_phases` writes `hddp-policy-1.toml`, `hddp-policy-2.toml`, etc.
The suffix follows chronological arc order. Each file uses the full multiplier
vector. For fixed controls the auxiliary increments are zero.
Standalone policy files require a fresh path. The keys `alpha`, `beta`, `gamma`
are column-major arrays of sizes (nu,N), (nu,nx,N), (nu,nlambda,N).

## Reference

1. David H. Jacobson, and David Q. Mayne, "Differential Dynamic Programming," New York: American Elsevier Pub. Co., 1970.
2. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 1: Theory," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
3. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 2: Application," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
