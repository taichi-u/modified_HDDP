# Hybrid Differential Dynamic Programming in Julia

This is an independent development copy of [Naoya Ozaki's HDDP solver](https://github.com/naoyaozaki/HybridDifferentialDynamicProgramming.jl).
The Julia package name remains `HybridDifferentialDynamicProgramming`.

## HDDP Studio

[公開版を開く](https://hddp-studio.taichi-uchida-offici.chatgpt.site/) · [ローカル版 ZIP](https://github.com/taichi-u/modified_HDDP/releases/download/studio-v1.1.0/HDDP-Studio.zip) · [起動方法](studio/portable/README.md) · [操作ガイド](studio/README.md)

公開版は Julia で計算した 27 ケースの比較と、手元の入力のプレビューに対応します。独自条件での最適化には ZIP を展開し、Julia 1.12 以降を使ってローカル版を起動してください。

公開版の計算結果と ZIP は [Studio 1.1.0](https://github.com/taichi-u/modified_HDDP/releases/tag/studio-v1.1.0) で、単相・多相で共通の再帰ソルバーを使っています。Studio の画面で扱うのは単一の前進区間です。

The public viewer compares 27 precomputed cases. To optimize a new trajectory on your computer,
install Julia 1.12 or later, extract the release ZIP and run `Start-HDDP.cmd` on Windows
or `sh Start-HDDP.command` on macOS and Linux. The first run downloads the dependencies.

The viewer data and release ZIP use the unified solver in `studio-v1.1.0`.
To run Studio from source, set up the root project and run the following commands from this directory.
The first command installs the separate UI dependencies once.

```sh
julia --project=studio -e 'using Pkg; Pkg.instantiate()'
julia --project=studio --threads=2,1 --gcthreads=1 studio/start.jl
```

## 数値例と検証

[3手法の比較結果と再現手順](docs/review/2026-12-16-example-layout/README.md) ・ [Marp PDF](docs/review/2026-12-16-example-layout/layout.pdf)

[数値例の一覧](examples/README.md) ・ [解析例](examples/analytical/README.md) ・ [論文の再現](examples/paper/README.md) ・ [MSJL 軌道例](examples/missions/README.md) ・ [手法の比較](comparison/README.md) ・ [テスト](test/README.md)

問題の入力は `examples/` に置きます。通常の実行では `src/` の再帰版 HDDP を使います。比較用のスクリプトを実行すると、同じ問題を従来版 HDDP と多点シューティングでも計算できます。[以前の入力パスとの対応](data/README.md) も参照してください。

```sh
julia --project=. examples/analytical/run.jl --example lqr lqr-run
julia --project=. comparison/analytical.jl lqr
```

## Numerical guides

[単相・多相ソルバーの統一と比較結果](docs/review/2026-12-16-unified/README.md)
 · [Marp PDF](docs/review/2026-12-16-unified/unified.pdf)
 · [再現スクリプト](comparison/legacy_hddp/verify.jl)

[Numerical notation and source guide / 数式と実装の対応表](docs/notation.md)

[離散力積・連続推力・Sundman の選択と多周回4例の再最適化](docs/review/2026-12-16-propagation/README.md)
 · [Marp PDF](docs/review/2026-12-16-propagation/propagation.pdf)
 · [推力履歴と数値結果](docs/review/2026-12-16-propagation/results/solutions.csv)

In the HDDP supplement, set `[dynamics]` with `propagation = "continuous_thrust"`
(the default for MSJL and `TwoBodyProblem`), `"impulse_kepler"` (the default for
the Part 2 multi-revolution reproduction), or `"sundman"` (angle integration at
fixed time nodes). For Julia use `TwoBodyProblem(; dynamics_settings(path)...)`.
The four-control examples keep RTN components constant. MSJL keeps inertial
components constant. Select the model before solving and regenerate the states.

[Lantoine & Russell (2012), Parts 1 and 2 / 数値例と再現範囲](docs/review/2026-12-15-papers/README.md)
 · [全131式とテスト](docs/review/2026-12-15-papers/equations.md)
 · [Marp PDF](docs/review/2026-12-15-papers/audit.pdf)

[HDDP の収束判定・信頼領域・マスリークの感度試験](docs/review/2026-12-15-relaxation/README.md)
 · [地球・火星の推力履歴と数値結果 PDF](docs/review/2026-12-15-relaxation/relaxation.pdf)

[推力上限を一度上げてから戻す試験](docs/review/2026-12-15-thrust-limits/README.md)
 · [推力履歴と収束結果 PDF](docs/review/2026-12-15-thrust-limits/limits.pdf)

[多周回4例の終端条件・スケーリングと重みの比較](docs/review/2026-12-15-scaling/README.md)
 · [Marp PDF](docs/review/2026-12-15-scaling/scaling.pdf)
 · [リークなしの検算結果](docs/review/2026-12-15-scaling/results/solutions.csv)

[4変数推力と最大原理の検算　全段でマスリークなし](docs/review/2026-12-15-four-control/README.md)
 · [Marp PDF](docs/review/2026-12-15-four-control/four.pdf)
 · [各区間の噴射と切替条件](docs/review/2026-12-15-four-control/assets/switching.svg)

[信頼領域の採択3規則と多周回48試行](docs/review/2026-12-15-acceptance/README.md)
 · [Marp PDF](docs/review/2026-12-15-acceptance/acceptance.pdf)
 · [TOML 設定例](examples/paper/acceptance/trust-region.toml)

The common phase solver defaults to `acceptance_rule = :symmetric`.
Use `:one_sided` for the former legacy acceptance rule or `:symmetric_filter`
for the Part 2 filter. The existing four-input MSJL adapter retains its
outer tolerance of 0.5 unless overridden.

## Run the package

The recursive solver builds on [PR #3](https://github.com/taichi-u/modified_HDDP/pull/3).
Clone the review branch and instantiate the Julia environment.

```sh
git clone --branch codex/hddp-unified https://github.com/taichi-u/modified_HDDP.git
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
c = load_msjl_case("examples/missions/two_arc_rendezvous/config-native001.toml", "examples/missions/two_arc_rendezvous/iniguess001.toml",
                   "examples/missions/two_arc_rendezvous/hddp-native001.toml")
model = c.problem.model
status, trace, traj = solve(c.problem; c.options...)
@assert is_converged(status)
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

Every built-in model uses the same recursive HDDP sweep, including Cartesian
and four-control inputs at fixed time or fixed angle. Omit `throttle_step`
or use `"hddp"`. Physical bounds always apply. The four-control physical-time
sample uses a dedicated numerical preset for the control and multiplier scales.

The [comparison programs](comparison/README.md) contain the archived single-phase sweep,
projected method and multiple shooting for explicit comparisons. They load separately and never extend `solve`.
Old supplements selecting a different method are rejected by `solve`.
For the one-hour example, use the new supplement with the original guess.
For `impulse_kepler`, CSV forces denote equivalent impulses divided by the interval duration.
The four-control recursive sweep also supports angle integration with fixed time nodes.
[Results and plots](docs/review/2026-12-15-theory/README.md) include limitations
for coasting arcs and the exact initial conditions for the two-phase example.

## MSJL low-thrust TOML files

Select a [named orbital example](docs/review/2026-12-16-msjl-cases/README.md)
to create a fresh folder with `config001.toml`, `iniguess001.toml`, `hddp001.toml`
and a restartable `result/`. The 13 examples include fixed time, fixed angle
and two signed arcs. For a [fixed-angle arc](examples/missions/README.md) the returned
MSJL time knots come from integrating the clock along the optimized trajectory.

```sh
julia --project=. scripts/run-msjl.jl --list
julia --project=. scripts/run-msjl.jl --example circular_orbit_coast_4 circle --plot
julia --project=. scripts/run-msjl.jl circle/config001.toml circle/result/iniguess001.toml circle/result/hddp-result.toml circle-restart
```

For recursive HDDP on two signed arcs, see the [case001 supplement](examples/missions/case001/hddp001.toml)
and the [source guide and numerical checks](docs/review/2026-12-16-framework/README.md)
([Marp PDF](docs/review/2026-12-16-framework/framework.pdf)). The example fixes the thrust
history and estimates the two durations, endpoint masses and shared state.

```sh
julia --project=. scripts/run-msjl.jl examples/missions/case001/config001.toml examples/missions/case001/iniguess001.toml examples/missions/case001/hddp001.toml result-pair --plot
```

Use the [MSJL example and HDDP supplement](examples/missions/README.md) to optimize
one fixed-time, two-body forward arc. The following command writes the
updated guess, a restartable HDDP supplement, a thrust CSV and figures to a
new directory.

```sh
julia --project=. scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp-native001.toml result-native --plot
```

See the [Cartesian example](docs/review/2026-12-12-msjl/hddp-msjl.pdf)
and [solver corrections](docs/review/2026-12-12-fixes/hddp-fixes.pdf).

## Recursive single- and multi-phase HDDP

`HDDP(model, iniguess)` and `HDDP([phase1, phase2])` both build an HDDP
problem. The model adapter converts the input to a single `HDDPPhase` and
returns `(status, MVHistory, Trajectory)`, with `solution.method == :recursive_hddp`.
An explicit vector of phases returns the detailed trace and per-phase result.
In either form, `on_iteration = event -> ...` receives the current cost, equality
residual and acceptance flag after each decision.

The common [solver](src/hddp/solve.jl) performs a second-order backward sweep through
phase boundaries. Each `HDDPPhase` specifies its own static vector, initial
map, transition and outgoing equality constraints. The following example
solves two coupled phases from zero controls and a free match point.

```julia
using HybridDifferentialDynamicProgramming
arcs = [HDDPPhase(zeros(1, 1);
    w = i == 1 ? Float64[] : [0.], λ = [0.],
    initial = w -> i == 1 ? [0.] : w,
    dynamics = (x, u, w, k) -> x + u,
    stage_cost = (x, u, w, k) -> i * u[1]^2,
    equalities = (x, w, xn, wn) -> i == 1 ? x - xn : x .- 1) for i in 1:2]
prob = HDDP(arcs)
status, trace, result = solve(prob; Δ_ini = 10.)
@show status result.cost result.phases[2].w  # :optimal, 2/3, [2/3]
law = result.policy.phases[2]
@show law.α law.β law.C law.γ
```

For LQR, DoubleIntegrator, TwoBodyProblem, TwoBodySundman or DestinySpiral
use `solve(p)` directly. To inspect the phase or set scales explicitly, use
`HDDPPhase(p; u_scale, λ_scale)`. The previous `RecursiveHDDP(p)` spelling
still constructs an explicit phase problem. Model presets and the generic phase
defaults are [listed separately](docs/review/2026-12-16-unified/README.md).
For long arcs use `solve(p; workspace = HDDPWorkspace(storage = :recompute))`
to trade additional derivative evaluations for lower memory use.
The default is `:store`. Use one workspace per concurrent solve.
The [guide](docs/review/2026-12-15-theory/README.md)
covers per-variable scales, signed flight time, the policy TOML format and
the limits of the [two-phase transfer comparison](docs/review/2026-12-15-theory/compare.jl).
The signed two-phase [analytic test](test/integration/recursive_pair.jl) optimizes the endpoint states, masses, times and match point together.

## Stopping tests and cyclic boundaries

**API change.** Replace `status == :solved` with `is_converged(status)` for
first-order or stronger convergence. For a local second-order check require
`status == :optimal`. No status guarantees global optimality.

| Returned status | Interpretation |
| --- | --- |
| `:optimal` | All five KKT tests and applicable local sweep curvature checks passed |
| `:first_order_converged` | All five KKT tests passed, second order failed or remains unverified |
| `:feasible` | Both primal tests passed, first order unconfirmed |
| `:criteria_met` | Selected tests passed with primal infeasibility |
| `:max_iterations`, `:trust_region_failed`, `:numerical_failure` | Iteration cap, radius floor or numerical failure, regardless of returned-point quality |

Inspect `solution.termination_reason` (criteria met or a limit/failure),
`solution.failure_reason` (detail), `solution.quality` and `solution.second_order`.
`solution.optimality` holds the **returned point** metrics or `nothing` if unavailable.
A final accepted step can change the point after the last trace entry.

Default stopping requires small absolute expected change and five infinity
norm checks in model coordinates. These cover equalities, positive inequality
violations including bounds, stationarity, complementarity and negative
inequality multipliers. The default stop test also checks sweep stationarity and curvature.
An explicit [optimality table](examples/paper/optimality.toml) selects the
stop tests. All numeric keys must pass. Omission or `false` disables an individual
test. Use `quality` to set independent classification tolerances. These also
control the default checks. Upper limits are inclusive and the reduced
eigenvalue floor is strict. MSJL reads both top-level tables. See the
[definitions, defaults and examples](docs/review/2026-12-16-termination/README.md)
and [validation slides](docs/review/2026-12-16-termination/termination.pdf).

```julia
include("examples/paper/linear_quadratic.jl")
status, trace, solution = solve(paper_lq(); Δ_ini = 1e4, σ = 0.001,
    optimality = "examples/paper/optimality.toml", policy_file = "lq-paper.toml")
@show status solution.termination_reason solution.quality solution.second_order
@show solution.criteria solution.quality_tolerances solution.optimality
@show solution.policy.dynamic.C[2] solution.policy.static.D[2] solution.policy.multiplier.C[2]
```

For a closing link to the first phase, `cyclic_boundary = :paper` (default)
uses the last accepted feedback in the next terminal expansion. This is an
interpretation of footnote f, Part 1 p.33. The previous simultaneous treatment
is available with `cyclic_boundary = :coupled`. Optional Part 2 variants are
`safeguards = true`, `scaling = :hessian` or `:affine`, and `use_filter = true`.
Run `julia --project=. examples/paper/verify.jl out-papers` with a new output
directory for the numerical checks. Inspect `verification.toml` for individual
statuses. The Earth–Mars cold start and four multi-revolution cases remain
unconverged. The GTOC4 example checks boundary data only.

## Reusing a feedback policy

```julia
using HybridDifferentialDynamicProgramming
include("examples/analytical/cases.jl")
c = AnalyticalExamples.load_analytical_case("lqr")
p = c.problem
status, trace, traj = solve(p; c.options..., policy_file="lqr-policy.toml")
s = load_policy_from_toml("lqr-policy.toml")
u = policy_control(p.model, s, 1, p.x0)
α, β, γ = traj.policy.α_all, traj.policy.β_all, traj.policy.γ_all
```

`solve` keeps one snapshot by default. In HDDP it contains the stopping sweep
or the last accepted sweep and its **pre-update** operating point. A policy
with outcome `:criteria_met` may belong to an infeasible point.
A failed or zero-iteration run with no usable sweep returns `traj.policy === nothing`
and writes no policy.

In interval k the raw increment is
`α[:, k] + β[:, :, k] * (x - x_ref[:, i]) + γ[:, :, k] * Δλ`, with `i=k` for forward
and `i=k+1` for backward propagation. Use `policy_control` with the same model
for the stored step cap, units and bounds. Set `Δλ=zeros(length(s.λ_ref))` to suppress the
stored multiplier increment. Check the status before using the trajectory.

Use `record_policy=false` to omit the snapshot. `save_trjdata_to_toml` includes
it by default, with `include_policy=false` for a compact restart.
`save_msjl_result` writes a separate `hddp-policy.toml` when available.
HDDP writes `hddp-policy-v2` or `hddp-recursive-policy-v2` in column-major
order. Both readers also accept v1. The three groups are `dynamic` (A, B, C, D),
`static` (A, B, C, D) and `multiplier` (A, C). A single phase returns arrays
directly. Multiple phases return one array per phase under each letter.
Legacy α, β and γ correspond to dynamic A, B and D. Fixed parameters give
empty static dimensions. For recursive problems pass `policy_file="law.toml"`
to `solve`. Evaluate the stored laws with
`replay_policy(prob, load_policy_from_toml("law.toml"))` on the same model.

## Reference

1. David H. Jacobson, and David Q. Mayne, "Differential Dynamic Programming," New York: American Elsevier Pub. Co., 1970.
2. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 1: Theory," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 382–417, 2012. [DOI](https://doi.org/10.1007/s10957-012-0039-0)
3. Gregory Lantoine and Ryan P. Russell, "A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems. Part 2: Application," Journal of Optimization Theory and Applications, Vol. 154, No. 2, pp. 418-442, 2012.
