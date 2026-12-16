# MSJLの初期推定をHDDPで更新する

入力はMSJLの設定・初期推定とHDDPの補足設定です。再計算では共通設定をそのまま使い、残りの2ファイルを前回の出力に差し替えます。MSJL本体やYAMLパッケージは不要です。

| ファイル | 役割 |
| --- | --- |
| [`config001.toml`](two_arc_rendezvous/config001.toml) | MSJL共通のモデル、中心天体、慣性系、推進系、単位設定。フェーズ別の設定を優先します。 |
| [`iniguess001.toml`](two_arc_rendezvous/iniguess001.toml) | MSJL共通の初期状態、基準時刻、飛行時間、分割点、推力履歴。 |
| [`hddp001.toml`](two_arc_rendezvous/hddp001.toml) | HDDP専用の対象フェーズ、重力定数、終端目標、初期乗数、重み、収束条件。 |
| [`result/iniguess001.toml`](../../docs/review/2026-12-12-phases/results/result/iniguess001.toml) | MSJLに戻せる更新済みの初期推定。入力と同じファイル名で別のフォルダーに保存します。 |
| [`result/hddp-result.toml`](../../docs/review/2026-12-12-phases/results/result/hddp-result.toml) | HDDP用の再開設定、対象区間の全節点状態、残差、反復履歴、静的パラメーター、最終乗数。 |

## 数値例を名前で選ぶ

[13例の一覧と検証結果](../../docs/review/2026-12-16-msjl-cases/README.md) から選べます。新しいフォルダーに共通設定、初期推定、HDDP補足を標準名でコピーし、計算結果をその下の `result/` に保存します。次の例は傾斜楕円軌道の惰行です。

```sh
julia --project=. scripts/run-msjl.jl --list
julia --project=. scripts/run-msjl.jl --example inclined_ellipse_coast_4 ellipse --plot
julia --project=. scripts/run-msjl.jl ellipse/config001.toml ellipse/result/iniguess001.toml ellipse/result/hddp-result.toml ellipse-restart
```

末尾の `_3` は直交推力3成分、`_4` は推力率と方向3成分です。`_step_` は1反復だけの検査です。未収束時も軌道が得られれば保存し、単独実行の終了コードは2です。

## 順逆2相の設定

[入力3ファイル](../../examples/missions/case001) から、順方向の出発側と逆方向の到着側を一緒に解きます。新しいディレクトリに出力してください。

```sh
julia --project=. scripts/run-msjl.jl examples/missions/case001/config001.toml examples/missions/case001/iniguess001.toml examples/missions/case001/hddp001.toml pair --plot
julia --project=. scripts/run-msjl.jl examples/missions/case001/config001.toml pair/iniguess001.toml pair/hddp-result.toml pair-restart
```

[補足設定](../../examples/missions/case001/hddp001.toml) の `[solver]` に `algorithm = "recursive_hddp"` を指定し、時系列に並べた `[[phase]]` と隣接相ごとの `[[link]]` を記述します。各相は等分割の片弧です。使わない方向の飛行時間をゼロ、分割点と指令を空にします。

| 項目 | 意味 |
| --- | --- |
| `direction` | `forward` は始端を基準に `tof_fwd > 0`、`backward` は終端を基準に `tof_back < 0`。逆弧の指令はMSJL入力では終端から、結果のCSVでは物理時刻順に並びます。 |
| `free_epoch`、`free_duration` | 基準時刻、正の飛行時間を独立に自由化します。境界は `epoch_bounds_s`、`duration_bounds_s` の上下限を秒で指定します。 |
| `free_initial_mass`、`free_terminal_mass` | 前者は順弧の始端、後者は逆弧の終端に指定します。質量範囲は `mass_bounds_kg` です。 |
| `free_anchor_state` | 基準点で自由にする `x,y,z,vx,vy,vz,mass` の部分集合。静的変数は時刻、飛行時間、状態の順に自由成分だけをモデル単位で並べ、必要な接続変数を末尾に追加します。 |
| `optimize_controls` | 既定は `true`。この例は既知の推力履歴を検証するため両相とも `false` に固定します。 |
| `continuity` | `from = i`、`to = i+1` で `position`、`velocity`、`mass`、`time` から選択。各残差を `position_km`、`velocity_km_s`、`mass_kg`、`time_s` で割ります。 |
| `match_state` | 次相が逆弧のとき、接続変数の初期推定を物理単位の7成分で指定できます。省略時は逆弧の伝播結果を使います。 |

目的関数は `cmf`（既定 0.05）× 消費質量 [kg] と、各相の任意の `target_duration_s`、`target_mass_kg` に対する偏差をそれぞれ時間、質量単位で割った値の二乗和です。目標は自由成分に限ります。補足設定がHDDPの自由度を指定します。MSJL共通ファイルの固定・自由フラグからは推定しません。

`[solver].storage` は `"store"`（区間微分を保持）または `"recompute"`（再計算）です。各相の `u_scale`、`w_scale`、`lambda_scale` は対応する変数の次元に合わせます。結果の `trajectory` に `w_names`、`w`、`lambda`、各節点の実時刻・状態を保存します。反復履歴の値と返却点の `diagnostics.returned_point` を区別してください。

追加出力は `states.csv`、`thrust.csv`、`convergence.csv`、制御則がある場合の `hddp-policy.toml` です。接続部の2行は両相のずれを検査するために残しています。推力の `start_s,end_s` は累積区間時間です。時刻の不連続は `et_start_s,et_end_s` で確認します。[検算・制限事項](../../docs/review/2026-12-16-framework/README.md)

## 単相の設定

3入力と4入力はともに [共通の再帰HDDP](../../src/hddp/solve.jl) を使用します。単相の補足設定には `algorithm` は不要です。出力の `diagnostics.method` は `recursive_hddp`、制御則の `method` は `hddp` です。4入力の実時間モデルには推力率と乗数のスケールの既定値があります。[既定値・同一条件での比較](../../docs/review/2026-12-16-unified/README.md)

### 伝播方式

補足ファイルの次の欄で指定します。MSJL の重力モデルと座標系は共通設定のままです。

```toml
[dynamics]
propagation = "continuous_thrust"
```

| 設定値 | 慣性系で一定の指令をどう使うか | 消費則 |
| --- | --- | --- |
| `continuous_thrust`（省略時） | 時間で二体運動と推力を積分 | 区間内の質量流量が一定 |
| `impulse_kepler` | 入口質量で速度増分を求め、区間先頭で加速して楕円 Kepler 伝播 | 入口質量を使った指数則 |
| `sundman` | 軌道角で連続推力を積分し、時計が指定時刻に達する角度幅を解く | 実時間での流量は連続推力と同じ |

方式は全区間共通です。共通設定や対象フェーズの `dynamics.propagation` と指定が異なる場合はエラーになります。上表の `sundman` は固定時間の場合です。

### 角度刻みを固定する単一前進区間

HDDP補足の `[dynamics]` に `propagation = "sundman"` を指定し、下記の表を追加します。`target_rv` との併記はできません。値は[円軌道の惰行](circular_orbit_coast/hddp001.toml)の例です。

```toml
[fixed_angle]
step_rad = 0.1
terminal = "equatorial_orbit"
radius_km = 398600.435
speed_km_s = 1.0
```

| 終端条件 | 必須項目と意味 | 残差の数 |
| --- | --- | --- |
| `equatorial_orbit`（`TwoBodySundman`） | 半径と速さ。赤道面上で動径速度をゼロにする | 5 |
| [`far_node`](inclined_ellipse_coast/hddp001.toml)（`DestinySpiral`） | 遠い側の交点半径 `node_radius_km`。区間費用の半径下限と幅に `minimum_radius_km`、`barrier_width_km` を使う | 1 |

`step_rad` は各区間の正の角度幅 [rad] です。終端条件に合わせて `cxf` と `lagrange_multiplier` の長さを決めます。省略時は各重みが1、各乗数が0、`cmf` が1です。残差の順は `diagnostics.residual_names`、値は `residual_scaled` で確認できます。

入力の `tof_fwd` [s] と `tau_fwd` は初期推定の物理時間と分割点です。HDDPは区間数と角度幅を固定し、状態とともに時刻を積分します。更新推定に積分後の飛行時間と時刻比を書き戻します。楕円軌道では時間間隔が変わるので、等分し直すと噴射時刻がずれます。MSJLに戻すときは返却時の時間格子を使い、接続先との時刻整合を改めて確認してください。

`hddp-result.toml` の `[dynamics]` を再開時にも読みます。`diagnostics.mass_update` と `thrust.interpretation` で消費則と推力の意味を確認できます。`impulse_kepler` の CSV と更新推定に入る N 値は、区間の力積を時間で割った等価推力です。連続推力に変更するときは更新推定を読み、補足側の方式を変更して状態を再計算してください。以前のゲインは別の写像に適用できません。

マスリークなしの検算には `config-native001.toml` と `hddp-native001.toml` を使います。[多周回例](../../docs/review/2026-12-16-propagation/README.md) は局所 RTN 指令を使うため、同じ数値をそのまま MSJL の慣性系成分として解釈できません。

### 信頼領域の採択規則

補足ファイルの `[trust_region]` か既存の `[solver.trust_region]` のどちらか一方に設定します。
4変数の付属例には後者があるため、その表を編集します。`epsilon_1`、`epsilon_2`、`kappa` と `"ϵ1"`、`"ϵ2"`、`"κ"` は同じ設定を表し、同時には指定できません。

```toml
[trust_region]
acceptance_rule = "symmetric"
epsilon_1 = 0.01
epsilon_2 = 0.1
kappa = 0.25
```

両側判定 `symmetric` が既定です。片側判定には `one_sided`、Part 2 の判定は `symmetric_filter` を選びます。4変数の既存例は外側の幅が0.5です。出力 `hddp-result.toml` の `diagnostics.acceptance_rule` と `history` に、実行した規則、比、採否の理由、判定前後の半径が残ります。[数式と数値比較](../../docs/review/2026-12-15-acceptance/README.md)

### 実行と対応範囲

単相形式では `scripts/run-msjl.jl` は選択したフェーズの前進区間をHDDPで解きます。[旧版の複数弧ファイル](phases/README.md) は比較用です。新しい順逆2相には上記の補足設定を使います。

## 動かし方

プロジェクト直下で実行します。出力先には親フォルダーが存在する新しい名前を指定します。Windowsの例ではJuliaのパッケージキャッシュを無効にしています。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp001.toml result
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config001.toml result/iniguess001.toml result/hddp-result.toml result-again
```

1回目は同梱の二体問題、2回目は保存した推力と乗数を初期値にした再最適化です。信頼領域半径や反復カウンターは初期化されます。3変数例は同じ初期推定を再伝播すると全状態が一致し、再最適化するとさらに16回の判定で終端精度が上がります。収束した場合の終了コードは0です。未収束でも有限で出力可能な結果なら保存し、終了コード2を返します。ファイルや設定のエラーは例外として通知します。

```julia
using HybridDifferentialDynamicProgramming
c = load_msjl_case("examples/missions/two_arc_rendezvous/config001.toml", "examples/missions/two_arc_rendezvous/iniguess001.toml", "examples/missions/two_arc_rendezvous/hddp001.toml")
status, trace, traj = solve(c.problem; c.options...)
files = save_msjl_result(c, status, trace, traj, "result-julia")
```

### 無推力時に質量を保つ4変数形式

プロジェクトの既定は3変数です。4変数の実行例は次のとおりです。最後の `--plot` を指定すると、プロジェクトのCairoMakieで推力履歴も描きます。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp-native001.toml native001 --plot
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml native001/iniguess001.toml native001/hddp-result.toml native002
```

[共通設定](two_arc_rendezvous/config-native001.toml)の `[auxdata]` に次の値を指定します。[補足設定](two_arc_rendezvous/hddp-native001.toml)の先頭に同じ `control_formulation` を書くとHDDP側の選択が優先されます。MSJL側で再伝播するときも共通設定をそろえてください。

```toml
nx = 7
nu = 4
control_formulation = "magnitude_relaxed_direction"
massflow_model = "native"
dm_eps = 0.0
```

| HDDPの指定 | `traj.u_all[:, k]` の意味 | 質量流量の計算 |
| --- | --- | --- |
| `cartesian` | 無次元の直交推力3成分 | 無次元推力の二乗和に正の `dm_eps` を加えて平方根を取る。推力ゼロでもわずかな消費が残る |
| `magnitude_relaxed_direction` | 無次元のスロットル τ と方向 d の3成分 | 実推力は `Tmax * τ * d`、燃料消費率は `Tmax * τ / (g0 * Isp)`。τ がゼロなら質量は変化しない |

- 範囲は `0 ≤ τ ≤ 1`、`norm(d) ≤ 1` です。方向の長さが1未満で τ が正なら、実推力の大きさよりも流量を決める力のほうが大きくなります。方向をゼロにしてもスロットルが正なら消費します。補足出力の `relaxation_gap_kg` でこの差を確認できます。
- 4変数形式では `dm_eps` の有効値を0に固定します。`massflow_model = "physical_norm"` との併用はエラーです。明示的な選択がない旧入力はHDDPの3変数形式のまま読み込みます。MSJLの7状態での暗黙の既定値と異なる場合があります。
- 各区間で推力を一定とします。MSJL用 `control_fwd` は常に物理推力 [N]、`native_control_fwd` は区間ごとに4成分を並べた平坦配列です。両者の一致と上限を確認します。物理推力しかない場合は、無推力区間に最も近い噴射方向を割り当てます。等距離なら前、全区間ゼロなら +x です。既存の4成分があれば無推力時の方向も引き継ぎます。
- 形式のタグは前進・後退に共通です。前進を4変数へ切り替える際は、後退の物理推力を変えずに `native_control_back` を補います。前進側を3変数・4変数のどちらで解く場合も、後退側の上限違反、実推力と4変数指令の不一致、必要な配列の欠落、非有限の飛行時間を拒否します。後退側の実推力と4変数指令が一致すれば、長さが1未満の方向ベクトルも維持します。他のフェーズは書き換えません。
- 単相CLIは3変数・4変数ともHDDPです。`throttle_step` は省略または `"hddp"` のみ有効です。旧設定で別手法を指定すると `solve` がエラーを返します。
- 4変数では `[solver.recursive]` に `u_scale`（推力率と方向の4成分）、`lambda_scale`（位置・速度の6乗数）、`sigma`、`k_sigma`、`tol_stationarity` を指定できます。例の値は1時間のランデブーに合わせたものです。全区間が無推力かつ方向もゼロの場合は一次感度が消えます。正の推力率を初期推定に与えた試験も [掲載](../../test/integration/msjl_thrust.jl) しています。
- 標準の停止判定では全相の等式の最大絶対値と、不等式・上下限の最大超過を別々に調べます。相平均の `f` はフィルターとペナルティ更新用です。履歴の `phase_constraint` は更新後の等式の最大絶対値、`stationarity` と `minimum_reduced_eigenvalue` は試行前の停留性と最小縮約曲率です。`ratio` は拡張目的の実変化と予測変化の比です。試行しない判定行には `NaN` が入ります。
- `thrust.csv` と補足TOMLの `[thrust]` に、時刻 [s]、実推力の各成分と大きさ [N]、質量流量に対応する力 [N]、状態差と指令値から別々に計算した燃料消費 [kg] が残ります。`figures/` には大きさ（`thrust-magnitude`）、各成分の単独図（`thrust-x`、`thrust-y`、`thrust-z`）、3成分を縦に並べた図（`thrust-components`）、大きさも含む4段図（`thrust-history`）をPDFとPNGの両方で保存します。後から描画する場合は `julia --project=. scripts/plot-thrust.jl native001/thrust.csv native001/figures` を実行します。

## 制御則と推力履歴の保存

- `hddp001.toml` のトップレベルに [停止条件の例](../../examples/paper/optimality.toml) と [品質判定の例](../../examples/paper/termination/quality.toml) を個別に指定できます。`[optimality]` は数値指定した全条件の成立で停止し、省略または `false` の項目は停止に使いません。表全体の省略時は標準の5条件と予測変化を確認し、再帰版は後退計算の停留性と曲率も確認します。`[quality]` は品質判定の許容値です。省略した項目には既定値が入り、無効化はできません。
- `hddp-result.toml` の `[diagnostics]` には `status`、`termination_reason`、`failure_reason`、`quality`、`second_order` を保存します。`[diagnostics.returned_point]` は返却点、`[diagnostics.last_test]` は最後に検査した試行前の点です。指標が得られなければ該当表はありません。[各指標の定義と判定例](../../docs/review/2026-12-16-termination/README.md)を確認してください。
- CLI の正常終了は `optimal` と `first_order_converged` です。他の終了ステータスでは、保存できる軌道を出力し、終了コード 2 を返します。
- 新規保存は `hddp-policy-v2` です。動的・静的・乗数の[10個の係数](../../docs/review/2026-12-15-papers/README.md#policy)を列優先で保存します。固定パラメータの単相例では静的変数の軸は空です。以下の既存例は旧形式も含みます。
- [`result/hddp-policy.toml`](../../docs/review/2026-12-12-phases/results/result/hddp-policy.toml) に α・β・γ、基準の状態・制御・乗数、乗数増分を保存します。再計算だけなら読み込む必要はありません。既定は保存ありで、`[solver]` に `record_policy = false` と書くと省略できます。有効な反復がない場合も出力されません。
- [`result/thrust.csv`](../../docs/review/2026-12-12-phases/results/result/thrust.csv) に各区間の両端時刻、実推力、大きさ、質量流量に対応する力、質量差と予測消費量を保存します。`--plot` で [大きさ](../../docs/review/2026-12-12-phases/results/result/figures/thrust-magnitude.pdf) と [3成分](../../docs/review/2026-12-12-phases/results/result/figures/thrust-components.pdf) などを生成します。
- 4変数も同じ分担です。[更新推定](../../docs/review/2026-12-15-theory/native/iniguess001.toml)には実推力と4変数指令の両方が入ります。[診断](../../docs/review/2026-12-15-theory/native/hddp-result.toml)から[制御則](../../docs/review/2026-12-15-theory/native/hddp-policy.toml)を参照できます。HDDPでは最後の収束判定時または採択時の更新前に計算した係数です。[評価方法](../../README.md#reusing-a-feedback-policy)を参照してください。

MSJLの `solver` ファイルはMSJL実行時に従来どおり使用します。HDDPで使う反復条件は補足の `[solver]` に指定します。MSJLの目的関数、変数境界、パッチ制約をHDDPの問題へ自動変換する機能はありません。以下は固定時間の単一前進区間です。初期状態・飛行時間を固定し、終端の位置と速度を一致させ、推力上限を課します。

### 補足入力の単位と規約

- `phase_index` は1始まりです。`center_id` と `target_frame` は対象の中心天体と慣性座標系の照合用です。`gm_km3_s2` はその天体の重力定数を指定します。
- `target_rv` は前進区間の末端、すなわち `et_node + tof_fwd` における位置3成分 [km] と速度3成分 [km/s] です。後続フェーズの節点とは時刻が異なることがあります。
- `lagrange_multiplier` は無次元の終端制約6本に対する初期値です。省略時はゼロです。`static_param` の既定値は空配列です。`cxf` は無次元の終端誤差の二乗に掛ける6係数、`cmf` は無次元の終端質量に対する係数です。既定値は順に `[10,10,10,100,100,100]` と `0.05` です。
- `[solver]` で `max_minor_iter`、`tol_feasible`、`tol_optimal`、`is_silent`、4変数用の `throttle_step` と `trust_region`、従来の単相版では `forward`、`backward` 各テーブルを指定できます。UnicodeキーはTOMLの規則に従い引用符で囲みます。
- `diagnostics.residual_inf_scaled` は無次元の最大絶対残差、`residual_rv` は物理単位での符号付き残差です。`trajectory.state_by_node` は節点順に [km, km, km, km/s, km/s, km/s, kg] で並びます。`history` は指標ごとに反復番号を持ちます。更新のない反復には `state_step` がなく、実測の減少量が定義されない場合は `dj_act` が `nan` になります。
- `tol_feasible` は無次元です。この例は `lsf = 1e8` km なので、位置の許容差を各軸1 mにするには `1e-11` が目安です。既定の3変数例は終了時の最大位置成分誤差が約40 mです。[精度比較](../../docs/review/2026-12-12-phases/results/single.toml)で、再開時と許容値を厳しくした場合の両方を確認できます。

### 単一前進区間の適用範囲

- 対象は7状態、正の飛行時間、直交3軸の推力 [N] です。`2bp` / `two_body` の直交推力、または中心天体だけを含む `nbp` が対象です。慣性座標系は `J2000` と `ECLIPJ2000` に対応し、`vinf_rsw`、多天体摂動はエラーにします。固定時間では等時間刻みが必要です。`[fixed_angle]` の場合は不等間隔の時刻比を受け取れます。
- 入力には成分順の一次元配列、成分ごとの3行、`physical_control_layout="column_major"` の時系列順を使用できます。4変数の保存解を3変数に変換する際は、正のスロットルで方向の長さが1未満なら拒否します。
- 選択したフェーズの出力では前進・後退の物理推力を一次元配列にし、`tau_fwd` と空でない `tau_back` は浮動小数点数で保存します。MSJL参照版 `f978752` では、JuliaのTOMLで読み込んだ入れ子の配列を1区間と誤認し、整数の格子を空配列と扱うためです。既定の成分順なら `[X₁,X₂,Y₁,Y₂,Z₁,Z₂]`、`column_major` なら `[X₁,Y₁,Z₁,X₂,Y₂,Z₂]` です。後退の格子は0から1までの狭義単調増加と区間数を検査し、不等間隔も保持します。詳細は[参照版との比較](../../docs/review/2026-12-12-thrust/check-msjl-reader.jl)にあります。
- 3変数形式のHDDPは質量流量に無次元の `sqrt(dot(u,u) + dm_eps)` を使います。微分のため正の `dm_eps` が必要です。MSJLのネイティブなスロットルによる質量流量とは、特に推力ゼロ付近で差が生じます。MSJL側での再伝播と全体の制約確認が必要です。
- 後退区間は物理推力と時刻を維持し、他のフェーズとメタデータは値を引き継ぎます。TOMLのコメント・空白・キー順は保存しません。オフセット付き日時は文字列として保存します。未選択の区間に元からある制約違反は修正しません。
- [4変数と推力履歴](../../docs/review/2026-12-12-thrust/README.md)、[3変数の検証スライド](../../docs/review/2026-12-12-msjl/hddp-msjl.pdf) と [テスト](../../test/integration/msjl.jl) に境界条件と数値比較を記載しています。
