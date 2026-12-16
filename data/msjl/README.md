# MSJLの初期推定をHDDPで更新する

MSJLの低推力軌道から、指定した1フェーズの前進区間を取り出してHDDPで計算します。既存のHDDP形式と `solve` は引き続き利用できます。MSJL本体やYAMLパッケージの追加は不要です。

## 動かし方

プロジェクト直下で実行します。出力先には親フォルダーが存在する新しい名前を指定します。Windowsの例ではJuliaのパッケージキャッシュを無効にしています。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl data/msjl/config001.toml data/msjl/iniguess001.toml data/msjl/hddp001.toml result001
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl data/msjl/config001.toml result001/iniguess001.toml result001/hddp-result.toml result002
```

1回目は同梱の二体問題、2回目は保存した推力と乗数を初期値にした再最適化です。信頼領域半径や反復カウンターは初期化されます。収束した場合の終了コードは0です。未収束でも有限で出力可能な結果なら保存し、終了コード2を返します。ファイルや設定のエラーは例外として通知します。

```julia
using HybridDifferentialDynamicProgramming
c = load_msjl_case("data/msjl/config001.toml", "data/msjl/iniguess001.toml", "data/msjl/hddp001.toml")
status, trace, z = solve(c.problem; c.options...)
files = save_msjl_result(c, status, trace, z, "result003")
```

### 無推力時に質量を保つ4変数形式

プロジェクトの既定は3変数です。4変数の実行例は次のとおりです。最後の `--plot` を指定すると、プロジェクトのCairoMakieで推力履歴も描きます。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl data/msjl/config-native001.toml data/msjl/iniguess001.toml data/msjl/hddp-native001.toml native001 --plot
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no scripts/run-msjl.jl data/msjl/config-native001.toml native001/iniguess001.toml native001/hddp-result.toml native002
```

[共通設定](config-native001.toml)の `[auxdata]` に次の値を指定します。[補足設定](hddp-native001.toml)の先頭に同じ `control_formulation` を書くとHDDP側の選択が優先されます。MSJL側で再伝播するときも共通設定をそろえてください。

```toml
nx = 7
nu = 4
control_formulation = "magnitude_relaxed_direction"
massflow_model = "native"
dm_eps = 0.0
```

| HDDPの指定 | `z.u_all[:,k]` の意味 | 質量流量の計算 |
| --- | --- | --- |
| `cartesian` | 無次元の直交推力3成分 | 無次元推力の二乗和に正の `dm_eps` を加えて平方根を取る。推力ゼロでもわずかな消費が残る |
| `magnitude_relaxed_direction` | 無次元のスロットル τ と方向 d の3成分 | 実推力は `Tmax * τ * d`、燃料消費率は `Tmax * τ / (g0 * Isp)`。τ がゼロなら質量は変化しない |

- 範囲は `0 ≤ τ ≤ 1`、`norm(d) ≤ 1` です。方向の長さが1未満で τ が正なら、実推力の大きさよりも流量を決める力のほうが大きくなります。方向をゼロにしてもスロットルが正なら消費します。補足出力の `relaxation_gap_kg` でこの差を確認できます。
- 4変数形式では `dm_eps` の有効値を0に固定します。`massflow_model = "physical_norm"` との併用はエラーです。明示的な選択がない旧入力はHDDPの3変数形式のまま読み込みます。MSJLの7状態での暗黙の既定値と異なる場合があります。
- 各区間で推力を一定とします。MSJL用 `control_fwd` は常に物理推力 [N]、`native_control_fwd` は区間ごとに4成分を並べた平坦配列です。両者の一致と上限を確認します。物理推力しかない場合は、無推力区間に最も近い噴射方向を割り当てます。等距離なら前、全区間ゼロなら +x です。既存の4成分があれば無推力時の方向も引き継ぎます。
- 形式のタグは前進・後退に共通です。前進を4変数へ切り替える際は、後退の物理推力を変えずに `native_control_back` を補います。前進側を3変数・4変数のどちらで解く場合も、後退側の上限違反、実推力と4変数指令の不一致、必要な配列の欠落、非有限の飛行時間を拒否します。後退側の実推力と4変数指令が一致すれば、長さが1未満の方向ベクトルも維持します。他のフェーズは書き換えません。
- 4変数では `[solver]` の `throttle_step = "projected"` が既定です。τ と `w = τ * d` の座標で、終端制約を線形化して `norm(w) ≤ τ ≤ 1` へ射影する一次法を使います。従来の二次近似とフィードバックによるHDDP更新は `throttle_step = "hddp"` で選べます。後者は τ がゼロの区間で方向感度もゼロになり、再噴射に失敗することがあります。3変数は従来のHDDP更新を使用します。
- 射影法は `tol_feasible` で終端残差と入力範囲、`tol_optimal` で制約内の一次最適性を確認します。各反復の `stationarity_gap` は更新を判定した時点、`cost` と `phase_constraint` は判定後の値です。最終の収束確認では更新を行いません。`step_fraction` は探索方向に沿って実際に進んだ割合です。射影法で使う信頼領域の設定は `Δ_ini`、`Δ_min`、`Δ_max` です。方向とスロットルの範囲は常に適用します。
- `thrust.csv` と補足TOMLの `[thrust]` に、時刻 [s]、実推力の各成分と大きさ [N]、質量流量に対応する力 [N]、状態差と指令値から別々に計算した燃料消費 [kg] が残ります。`figures/` には大きさ（`thrust-magnitude`）、各成分の単独図（`thrust-x`、`thrust-y`、`thrust-z`）、3成分を縦に並べた図（`thrust-components`）、大きさも含む4段図（`thrust-history`）をPDFとPNGの両方で保存します。後から描画する場合は `julia --project=. scripts/plot-thrust.jl native001/thrust.csv native001/figures` を実行します。

## ファイルの分担

| ファイル | 役割 |
| --- | --- |
| [config001.toml](config001.toml) | MSJLの共通設定。`auxdata` にフェーズごとの `phase.auxdata` を再帰的に重ね、単位スケール、推進系、座標系、中心天体を読みます。 |
| [iniguess001.toml](iniguess001.toml) | MSJLの `[[phase]]` から状態、時刻、飛行時間、推力、分割点を読みます。 |
| [hddp001.toml](hddp001.toml) | HDDP用の対象番号、終端目標、重力定数、初期乗数、モデル重み、反復条件を指定します。 |
| [3変数で出力したiniguess001.toml](../../docs/review/2026-12-12-thrust/results/msjl-cartesian/iniguess001.toml) | 新しいフォルダーに元の初期推定と同じ名前で書き出します。選択した前進推力と、存在すればそのネイティブ表現を更新します。 |
| [3変数のhddp-result.toml](../../docs/review/2026-12-12-thrust/results/msjl-cartesian/hddp-result.toml) | 補足設定に最終乗数、静的パラメーター、終了状態、残差、全節点の物理量、反復履歴を加えます。再計算時はこのファイルを3番目の引数に渡します。 |
| [4変数で出力したiniguess001.toml](../../docs/review/2026-12-12-thrust/results/msjl-native/iniguess001.toml) | `control_fwd` に実推力の3成分 [N]、`native_control_fwd` に無次元の4成分を保存します。 |
| [4変数のhddp-result.toml](../../docs/review/2026-12-12-thrust/results/msjl-native/hddp-result.toml) | 再計算に必要な補足情報、推力履歴、無推力時の質量変化と緩和による消費差を確認できます。 |
| [4変数のthrust.csv](../../docs/review/2026-12-12-thrust/results/msjl-native/thrust.csv) | 区間ごとの数値を[推力の大きさ](../../docs/review/2026-12-12-thrust/results/msjl-native/figures/thrust-magnitude.pdf)と[各軸の履歴](../../docs/review/2026-12-12-thrust/results/msjl-native/figures/thrust-components.pdf)で確認できます。 |

MSJLの `solver` ファイルはMSJL実行時に従来どおり使用します。HDDPで使う反復条件は補足の `[solver]` に指定します。MSJLの目的関数、変数境界、パッチ制約をHDDPの問題へ自動変換する機能はありません。初期状態・飛行時間は固定し、終端の位置と速度を一致させ、推力上限を課します。

### 補足入力の単位と規約

- `phase_index` は1始まりです。`center_id` と `target_frame` は対象の中心天体と慣性座標系の照合用です。`gm_km3_s2` はその天体の重力定数を指定します。
- `target_rv` は前進区間の末端、すなわち `et_node + tof_fwd` における位置3成分 [km] と速度3成分 [km/s] です。後続フェーズの節点とは時刻が異なることがあります。
- `lagrange_multiplier` は無次元の終端制約6本に対する初期値です。省略時はゼロです。`static_param` の既定値は空配列です。`cxf` は無次元の終端誤差の二乗に掛ける6係数、`cmf` は無次元の終端質量に対する係数です。既定値は順に `[10,10,10,100,100,100]` と `0.05` です。
- `[solver]` で `max_minor_iter`、`tol_feasible`、`tol_optimal`、`is_silent`、4変数用の `throttle_step` と、`solve` の `trust_region`、`forward`、`backward` 各テーブルを指定できます。UnicodeキーはTOMLの規則に従い引用符で囲みます。
- `diagnostics.residual_inf_scaled` は無次元の最大絶対残差、`residual_rv` は物理単位での符号付き残差です。`trajectory.state_by_node` は節点順に [km, km, km, km/s, km/s, km/s, kg] で並びます。`history` は指標ごとに反復番号を持ちます。更新のない反復には `state_step` がなく、実測の減少量が定義されない場合は `dj_act` が `nan` になります。

### 適用範囲

- 対象は7状態、等時間刻み、正の飛行時間、直交3軸の推力 [N] です。`2bp` / `two_body` の直交推力、または中心天体だけを含む `nbp` が対象です。慣性座標系は `J2000` と `ECLIPJ2000` に対応し、`vinf_rsw`、多天体摂動、非等間隔の格子はエラーにします。
- 入力には成分順の一次元配列、成分ごとの3行、`physical_control_layout="column_major"` の時系列順を使用できます。4変数の保存解を3変数に変換する際は、正のスロットルで方向の長さが1未満なら拒否します。
- 選択したフェーズの出力では前進・後退の物理推力を一次元配列にし、`tau_fwd` と空でない `tau_back` は浮動小数点数で保存します。MSJL参照版 `f978752` では、JuliaのTOMLで読み込んだ入れ子の配列を1区間と誤認し、整数の格子を空配列と扱うためです。既定の成分順なら `[X₁,X₂,Y₁,Y₂,Z₁,Z₂]`、`column_major` なら `[X₁,Y₁,Z₁,X₂,Y₂,Z₂]` です。後退の格子は0から1までの狭義単調増加と区間数を検査し、不等間隔も保持します。詳細は[参照版との比較](../../docs/review/2026-12-12-thrust/check-msjl-reader.jl)にあります。
- 3変数形式のHDDPは質量流量に無次元の `sqrt(dot(u,u) + dm_eps)` を使います。微分のため正の `dm_eps` が必要です。MSJLのネイティブなスロットルによる質量流量とは、特に推力ゼロ付近で差が生じます。MSJL側での再伝播と全体の制約確認が必要です。
- 後退区間は物理推力と時刻を維持し、他のフェーズとメタデータは値を引き継ぎます。TOMLのコメント・空白・キー順は保存しません。オフセット付き日時は文字列として保存します。未選択の区間に元からある制約違反は修正しません。
- [4変数と推力履歴](../../docs/review/2026-12-12-thrust/README.md)、[3変数の検証スライド](../../docs/review/2026-12-12-msjl/hddp-msjl.pdf) と [テスト](../../test/msjl.jl) に境界条件と数値比較を記載しています。
