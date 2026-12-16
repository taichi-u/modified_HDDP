# 比較計算の再現

このディレクトリは検証用です。Julia パッケージの `src` からは一切読み込みません。
`solve` に別解法を追加する拡張もありません。コマンドはリポジトリのルートから実行します。

- `solve_legacy(p; ...)` は [従来の単相 HDDP](legacy_hddp/solve.jl) を明示的に実行します。旧LQRの設定もこのフォルダーに保存しています。`julia --project=. comparison/legacy_hddp/verify.jl new-results` で[比較表](../docs/review/2026-12-16-unified/README.md)を再計算できます。出力先には未使用のディレクトリ名を指定します。
- `solve_projected` は旧版の4入力用射影法です。[旧設定](hddp-native001.toml)で過去の出力を再現します。
- `solve_shooting` は旧版の射影型多点シューティングです。下の例に限って利用します。
- `solve_reference` は過去の混合ベンチマーク専用です。結果の `linearized` は解の周りで作った補助制御則です。評価には `reference_control` を使います。
- 現行の [単相・多相 HDDP の例](../docs/review/2026-12-15-theory/README.md) はこのモジュールを必要としません。

```julia
using HybridDifferentialDynamicProgramming
include("comparison/Comparison.jl")
using .Comparison
c = load_msjl_case("data/msjl/config-native001.toml", "data/msjl/iniguess001.toml",
                   "comparison/hddp-native001.toml")
st, t, z = solve_projected(c.problem; c.options...)
save_reference(c, st, t, z, "comparison-native")
```

## Free boundary states, mass, time and multiple phases

[This example](../data/msjl/phases/README.md) solves a two-body transfer from
zero thrust, propagating forward from departure and backward from arrival.
It frees all seven components of the common node, final mass, departure
epoch and the first flight time. The restart uses the original configuration
plus the two new TOML files. To also vary launch mass, departure vx, arrival
vy and both durations with a free arrival date, use the
[alternative supplement](../data/msjl/phases/hddp-free.toml) with the same MSJL inputs.

```sh
julia --project=. comparison/run-phases.jl data/msjl/phases/config.toml data/msjl/phases/iniguess.toml data/msjl/phases/hddp.toml transfer --plot
julia --project=. comparison/run-phases.jl data/msjl/phases/config.toml transfer/iniguess.toml transfer/hddp-result.toml again
```

```julia
using HybridDifferentialDynamicProgramming
include("comparison/Comparison.jl")
using .Comparison
c = load_msjl_phases("data/msjl/phases/config.toml", "data/msjl/phases/iniguess.toml", "data/msjl/phases/hddp.toml")
status, trace, traj = solve_shooting(c.problem; c.options...)
@show status traj.parameters traj.epoch_s traj.nodes[7, :]
files = save_msjl_phases(c, status, trace, traj, "transfer-api")
```

`solve_shooting(::MultiPhaseProblem)` uses projected multiple shooting, with
first derivatives of the transitions, a regularized equality step and
a merit line search. The original `solve(::HDDP)` remains available.
Use `StaticParameter` in place of a fixed number in a boundary state,
epoch or positive two-body duration. The optional `objective` and
`equalities` callbacks receive physical boundaries and named parameters.
Discrete LQR and DoubleIntegrator phases retain their fixed time grid.
All phases share continuous states. Gravity is two-body in a common
inertial frame. There are no flyby resets or ephemeris constraints.

The [numerical review](../docs/review/2026-12-12-phases/README.md) includes
analytic comparisons, allocation measurements, the MSJL reader check
and [Marp slides](../docs/review/2026-12-12-phases/hddp-phases.pdf).
