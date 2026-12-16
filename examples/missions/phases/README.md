# 比較用の多点シューティングで始点・接続点・終点を解く

このページは過去の比較計算です。現行の [多相 HDDP と順逆伝播](../../../docs/review/2026-12-15-theory/README.md) は `RecursiveHDDP` を使います。

太陽を中心とする二体問題です。出発側の20区間を順方向、到着側の20区間を逆方向に積分します。両側の位置・速度・質量が接続点の同じ値に一致するように、全区間の推力と10個の静的パラメーターを調整します。

```text
物理時刻          出発                  接続点                   到着
節点番号            1                     2                       3
積分方向            ● ──── 前進 ──────▶ ○ ◀────── 後退 ──────── ●
MSJL の基準点     phase 1                                     phase 2
飛行時間          T₁ を最適化                         T₂ = 15 067 728 s
```

[入力設定](config.toml)・[初期推定](iniguess.toml)・[HDDP補足](hddp.toml)を使います。プロジェクト直下で、新しい出力先を指定します。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no comparison/run-phases.jl examples/missions/phases/config.toml examples/missions/phases/iniguess.toml examples/missions/phases/hddp.toml transfer --plot
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no comparison/run-phases.jl examples/missions/phases/config.toml transfer/iniguess.toml transfer/hddp-result.toml again
```

初回は無推力から出発します。例の数値は [物理量と収束履歴](../../../docs/review/2026-12-12-phases/results/transfer/hddp-result.toml) と [検証用の集計](../../../docs/review/2026-12-12-phases/results/transfer.toml) にあります。

| 物理量 | 初期推定 | 解 |
| --- | ---: | ---: |
| 出発時刻 ET [s] | 800,100,000 | 800,000,000 |
| 最初の弧の飛行時間 T₁ [s] | 14,766,373.44 | 15,067,728 |
| 接続点の質量 [kg] | 738.201775 | 733.354972 |
| 到着時の質量 [kg] | 1,000 | 603.264131 |

出発と到着の指定時刻があるため、ここで求めた T₁ は時刻の等式で定まります。燃料・時間の重みで最適な飛行時間が変わる例は、後半の解析解と比較できます。

## 入力を組み立てる

| 場所 | HDDPが使う意味 |
| --- | --- |
| `config.toml` | 中心天体、座標系、推力上限、比推力、単位系など。MSJL用の `bound`、`constraint`、`objective` はHDDPの条件には変換しません。 |
| `iniguess.toml` の `[[phase]]` | 積分開始時の `state_node` と `et_node`、各方向の飛行時間、分割点、推力の初期推定。 |
| `hddp.toml` の `[[node]]` | 時刻順に並べた節点。前進なら弧の左端、後退なら右端の値をMSJLから読みます。どの弧の基準点でもない節点には `state` が必要です。 |
| `[[arc]]` | 節点 i と i+1 をつなぐ弧。`phase_index` は1始まり、`direction` は `"forward"` か `"backward"`。`optimize_controls = false` で指令を固定できます。 |
| `[parameter]` と `free` | 変数名、下限、上限、スケールを指定。`free` に列挙した成分を解き、残りを初期値に固定します。 |
| `epoch_s`、`epoch_parameter`、`[[epoch_target]]` | 先頭時刻、先頭時刻を動かす変数名、節点時刻の等式条件。各時刻は先頭時刻に正の飛行時間を累積して作ります。 |
| `[solver]` | `max_minor_iter`、`tol_feasible`、`tol_optimal`、`initial_weight`、`record_policy`、`is_silent`。 |

- 各節点の成分名は `x, y, z, vx, vy, vz, mass` です。順に km、km/s、kg を使います。`state` の配列順も同じです。MSJL側にある状態は補足に重複記載できません。
- 弧は時刻順です。`tau_fwd`・`tau_back` はどちらも0から1の等間隔です。`tof_fwd > 0`、`tof_back < 0` です。HDDP内部では飛行時間とその範囲は正で、後退時だけ積分刻みの符号を反転します。`duration_parameter` に変数名を設定すると飛行時間が動きます。
- 1つのMSJLフェーズの両側を使うときは、同じ `phase_index` の後退弧、前進弧の順に並べます。両方が共有する中央の節点をMSJL側の基準点にします。指定したフェーズで空でない側はすべて含めます。
- 推力の符号はどちらの向きでも同じです。MSJLの後退側では積分順に指令が並びます。受け渡し時に列の順序を反転し、HDDPの `traj.phases[i]` とCSVは常に物理時刻の昇順に保ちます。[単位と推力の表現](../README.md)も参照してください。
- `scale` は変数の無次元変化1に対応する物理量です。省略時は `max(1, abs(初期値))` で、再開ファイルに決定値を保存します。同名の変数は初期値、範囲、スケールが等しい場合に共有できます。質量と飛行時間の変数には正の下限を設定します。時刻の等式は `(計算時刻 - et_s) / scale_s` です。

### 初期質量や端点速度も動かす場合

同梱例は接続点7成分、到着質量、先頭時刻、最初の飛行時間を解きます。出発質量と出発時の x 方向速度も変数にするには、既存の `[parameter]` に2行を加え、最初の `[[node]]` に `free` を設定します。数値は指定方法の例です。

```toml
# [parameter] 内に追加
mass_initial = { lower = 950.0, upper = 1050.0, scale = 50.0 }
vx_initial = { lower = 9.7, upper = 9.9, scale = 0.1 }

# 最初の [[node]] 内に追加
free = { mass = "mass_initial", vx = "vx_initial" }
```

終端も同じ指定です。自由度を増やすほど、境界値が目的関数に有利な端に移動しやすくなります。目的に応じた物理的な範囲や追加条件を設定してください。変数・制約数や弧の順序を変更した場合、元の `lagrange_multiplier` は外すか、新しい制約の順序と本数に合わせます。

### 両端の速度・質量と両方の飛行時間を同時に動かす例

[別の補足設定](hddp-free.toml)を用意しました。`config.toml` と `iniguess.toml` は同じです。出発時刻の等式を残し、到着時刻を自由にしました。弧ごとの推力のほか、出発速度のx成分、出発質量、接続点の7成分、到着速度のy成分、到着質量、出発時刻、前後の飛行時間の計14個の静的変数を解きます。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no comparison/run-phases.jl examples/missions/phases/config.toml examples/missions/phases/iniguess.toml examples/missions/phases/hddp-free.toml free --plot
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no comparison/run-phases.jl examples/missions/phases/config.toml free/iniguess.toml free/hddp-result.toml free-again
```

| 変数 | 初期推定 | 設定範囲 | 解 |
| --- | ---: | ---: | ---: |
| 出発質量 [kg] | 1,000 | 950 ～ 1,050 | 950 |
| 出発速度のx成分 [km/s] | 9.774596 | 9.7 ～ 9.9 | 9.9 |
| 到着速度のy成分 [km/s] | −14.860506 | −14.9 ～ −14.8 | −14.8 |
| 第1弧の時間 [s] | 14,766,373.44 | 12,054,182.4 ～ 16,574,500.8 | 16,574,500.8 |
| 第2弧の時間 [s] | 15,067,728 | 13,000,000 ～ 16,500,000 | 16,500,000 |
| 接続点質量 [kg] | 738.201775 | 100 ～ 1,100 | 764.414005 |
| 到着質量 [kg] | 1,000 | 100 ～ 1,100 | 685.365204 |

目的関数は消費量に0.05を掛けた値です。質量の下限と速度・時間の上限が効き、消費量は264.634796 kgでした。最初の例と比べると、出発質量や到着条件が変わるため、同一ミッションでの燃料節約率とは解釈できません。到着時刻を自由にしても、この例の到着位置は固定です。動く天体へのランデブーを仮定していません。

[更新後の初期推定](../../../docs/review/2026-12-12-phases/results/free/iniguess.toml) ・ [全軌道と診断](../../../docs/review/2026-12-12-phases/results/free/hddp-result.toml) ・ [推力の大きさ](../../../docs/review/2026-12-12-phases/results/free/figures/thrust-magnitude.pdf) ・ [各成分](../../../docs/review/2026-12-12-phases/results/free/figures/thrust-components.pdf) ・ [境界条件7通りの比較](../../../docs/review/2026-12-12-phases/results/boundaries.toml)

### 初期・終端質量と飛行時間が解析的に解ける例

重力を切ったテストです。一定流量 0.5 kg/s、排気速度 1 km/s で、速度増分を log(4/3) km/s に固定します。したがって初期質量は 2T、終端質量は 1.5T です。燃料消費に時間と出発質量の二乗ペナルティを加えると、目的関数は `0.5T + (T−4)² + (T−5)²` です。順方向と逆方向の最小点はともに T = 4.375 s です。

```julia
using HybridDifferentialDynamicProgramming
include("comparison/Comparison.jl")
using .Comparison
m = TwoBodyProblem(μ = 0., lsf = 1., tsf = 1., msf = 1., g0 = 1., isp = 1.,
    max_thrust = 1., cmf = 1., control_formulation = :magnitude_relaxed_direction)
# T [s], mi, mf [kg], xf [km] — duration, endpoint masses and final x / 飛行時間、両端質量、終端位置
T = StaticParameter(:T, 4.; lower = 3., upper = 6., scale = 1.)
mi = StaticParameter(:mi, 8.5; lower = 6., upper = 11., scale = 2.)
mf = StaticParameter(:mf, 6.2; lower = 3., upper = 10., scale = 1.5)
xf = StaticParameter(:xf, 1.6; scale = .2)
a = ShootingPhase(m, repeat([.5, 1., 0., 0.], 1, 3); direction = :backward,
                  duration_s = T, optimize_controls = false)
nodes = [[1., 0., 0., 0., 0., 0., mi], [xf, 0., 0., log(4 / 3), 0., 0., mf]]
prob = MultiPhaseProblem([a], nodes;
    objective = b -> (b.p.T - 4.)^2 + ((b.p.mi - 10.) / 2.)^2)
status, trace, traj = solve_shooting(prob; is_silent = true)
@assert status == :solved
@show traj.parameters  # T ≈ 4.375, mi ≈ 8.75, mf ≈ 6.5625
```

Julia API の `objective` と `equalities` は、`b.states`、`b.epoch_s`、`b.durations_s`、`b.p` を受け取る微分可能な関数です。追加の独立変数は `parameters=[StaticParameter(...)]` で渡します。目的関数はスカラー、等式はベクトルを返します。二体問題では弧ごとの `cmf × (物理時刻順の始点質量 − 終点質量)` が自動で加わります。各質量は kg です。

## 出力の読み方

| 出力 | 確認する内容 |
| --- | --- |
| [`transfer/iniguess.toml`](../../../docs/review/2026-12-12-phases/results/transfer/iniguess.toml) | 確定した基準状態・時刻・飛行時間・指令。元のMSJLファイル名を保持します。 |
| [`transfer/hddp-result.toml`](../../../docs/review/2026-12-12-phases/results/transfer/hddp-result.toml) | 再開設定、パラメーター、最終乗数、診断、判定履歴、各弧の節点状態、相手側の節点に対する差。 |
| [`hddp-policy-1.toml`](../../../docs/review/2026-12-12-phases/results/transfer/hddp-policy-1.toml)・[`hddp-policy-2.toml`](../../../docs/review/2026-12-12-phases/results/transfer/hddp-policy-2.toml) | 各弧の α・β・γ と基準点。番号は弧の時刻順です。 |
| [`transfer/thrust.csv`](../../../docs/review/2026-12-12-phases/results/transfer/thrust.csv) | 出発からの経過秒、推力 [N] と質量収支 [kg]。`--plot` で [大きさ](../../../docs/review/2026-12-12-phases/results/transfer/figures/thrust-magnitude.pdf)・[各成分](../../../docs/review/2026-12-12-phases/results/transfer/figures/thrust-components.pdf) を図示します。 |

- `diagnostics.status = "solved"` のとき、無次元残差の最大絶対値と射影勾配の最大絶対値の両方が許容値以下です。`history.stationarity_gap` は判定時、`cost` と `phase_constraint` はその反復の更新後の値です。最後の判定が未収束なら `last_checked_gap` と返却解の評価時点が違うことがあります。未収束の場合のCLI終了コードは2です。
- `residual` と `lagrange_multiplier` は弧ごとに位置3、速度3、質量1、その後に時刻条件が定義順に入ります。`trajectory[i].match_error_physical` は積分終点から対応する節点を引いた物理単位の差です。前後の弧を直接引いた接続誤差とは区別します。
- 再開には共通設定、更新された推定、補足出力を使います。係数ファイルは解析用です。`method = "linearized"` は静的パラメーターを固定して最終解の周りで求めた局所制御則です。`coordinates = "cone"` なら増分の座標は (τ, τd) です。後退側の k 番目の制御には右端の状態 `x_ref[:,k+1]` を使います。[Juliaからの読込](../../../README.md#reusing-a-feedback-policy)を参照してください。

## 適用範囲

`MultiPhaseProblem` は一次感度を用いる射影型の多点シューティング法です。従来の単一弧のHDDPとは別の解法です。慣性系・中心天体が共通の二体問題で、境界の7成分を連続にします。時刻は数値例用で、天体暦による目標の移動、フライバイの状態変換、投棄による質量ジャンプには対応していません。Julia API では線形離散系も使えますが、その時間は固定ステップ数です。

[テスト](../../../test/comparison/msjl_phases.jl)・[独立した一階条件の検証](../../../docs/review/2026-12-12-phases/check-stationarity.jl)・[検証報告](../../../docs/review/2026-12-12-phases/README.md)も参照してください。
