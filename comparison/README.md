# 比較計算の再現

このディレクトリは検証用です。Julia パッケージの `src` からは一切読み込みません。
`solve` に別解法を追加する拡張もありません。コマンドはリポジトリのルートから実行します。

- `solve_legacy(p; ...)` は [従来の単相 HDDP](legacy_hddp/solve.jl) を明示的に実行します。旧LQRの設定もこのフォルダーに保存しています。`julia --project=. comparison/legacy_hddp/verify.jl new-results` で[比較表](../docs/review/2026-12-16-unified/README.md)を再計算できます。出力先には未使用のディレクトリ名を指定します。
- `solve_projected` は旧版の4入力用射影法です。[旧設定](hddp-native001.toml)で過去の出力を再現します。
- `solve_shooting` は旧版の射影型多点シューティングです。解析例と下の軌道例の比較に使います。
- `solve_reference` は過去の混合ベンチマーク専用です。結果の `linearized` は解の周りで作った補助制御則です。評価には `reference_control` を使います。
- 現行の [単相・多相 HDDP の例](../docs/review/2026-12-15-theory/README.md) はこのモジュールを必要としません。

## 解析例で3手法を比較する

[同じ入力3ファイル](../examples/analytical/README.md) を読み、再帰版 HDDP、従来版 HDDP、多点シューティングを実行します。[比較表](../docs/review/2026-12-16-example-layout/comparison.csv) の差は再帰版を基準に、全区間の制御と全節点の状態について最大絶対差を計算した値です。各行の目的関数には終端費用も含めます。

```sh
julia --project=. comparison/analytical.jl lqr
julia --project=. comparison/analytical.jl --all > comparison.csv
```

モデル、入力上限、初期状態、初期制御、終端目標は共通です。従来版は [比較用の信頼領域設定](analytical.jl) に各例の指定値を重ねます。多点シューティングは両端を固定し、共通の反復上限と実行可能性の許容値を使います。`solved` は多点シューティング独自の終了判定です。

入力上限付き LQR では、終端誤差を直す最後の更新で費用変化と乗数項が相殺します。再帰版と従来版は[同じ丸め誤差の判定](../src/hddp/acceptance.jl)を使います。予測変化の絶対値と予測・実測の差がともに丸め幅以内で、等式残差の指標と不等式違反の大きい方が半分未満になるときだけ、採択判定に使う比を 1 とします。履歴の `ratio_cancelled` が `true` の回も `dj_exp` と `dj_act` に元の変化量が残ります。収束判定では更新後の制約と最適性を改めて調べます。

編集したファイルを使う場合は Julia から直接呼べます。

```julia
include("comparison/analytical.jl")
c = read_analytical_case("lqr-run/config001.toml", "lqr-run/iniguess001.toml", "lqr-run/hddp001.toml")
rows = compare_analytical(c)
```

## 4変数推力の射影法を再現する

```julia
using HybridDifferentialDynamicProgramming
include("comparison/Comparison.jl")
using .Comparison
c = load_msjl_case("examples/missions/two_arc_rendezvous/config-native001.toml", "examples/missions/two_arc_rendezvous/iniguess001.toml",
                   "comparison/hddp-native001.toml")
st, t, z = solve_projected(c.problem; c.options...)
save_reference(c, st, t, z, "comparison-native")
```

## Free boundary states, mass, time and multiple phases

[This example](../examples/missions/phases/README.md) solves a two-body transfer from
zero thrust, propagating forward from departure and backward from arrival.
It frees all seven components of the common node, final mass, departure
epoch and the first flight time. The restart uses the original configuration
plus the two new TOML files. To also vary launch mass, departure vx, arrival
vy and both durations with a free arrival date, use the
[alternative supplement](../examples/missions/phases/hddp-free.toml) with the same MSJL inputs.

```sh
julia --project=. comparison/run-phases.jl examples/missions/phases/config.toml examples/missions/phases/iniguess.toml examples/missions/phases/hddp.toml transfer --plot
julia --project=. comparison/run-phases.jl examples/missions/phases/config.toml transfer/iniguess.toml transfer/hddp-result.toml again
```

```julia
using HybridDifferentialDynamicProgramming
include("comparison/Comparison.jl")
using .Comparison
c = load_msjl_phases("examples/missions/phases/config.toml", "examples/missions/phases/iniguess.toml", "examples/missions/phases/hddp.toml")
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
