# 4変数の低推力モデルと推力履歴

> このページは過去の比較実験です。4入力の射影法と多点シューティングは [比較専用](../../../comparison/README.md) に移しました。現行の [HDDP の計算結果](../2026-12-15-theory/README.md) を参照してください。

[推力履歴を操作する（HTML）](thrust-viewer.html)　[スライドを読む（全22枚、PDF）](hddp-thrust.pdf)　[Marp原稿](hddp-thrust.md)　[HTML](hddp-thrust.html)　[MSJLの設定手順](../../../examples/missions/README.md)

太陽中心の40区間の例で、全区間の初期推力をゼロにして最適化した。**飛行348.79日のうち17区間、合計148.23575日でスロットルがゼロになり、この間の質量減少は0 kgだった。** 終端質量は603.264131 kg。残りの23区間を含め、指令から計算した消費量と状態の質量差のずれは1区間当たり最大約1.74 × 10⁻¹³ kgだった。

[![太陽中心の40区間の推力。上から実推力の大きさ、X、Y、Z成分。横軸は出発からの日数](assets/thrust-history.png)](results/figures/thrust-history.pdf)

## 推力図と元データ

[推力履歴のHTML](thrust-viewer.html)をダウンロードしてブラウザで開くと、6例を切り替えられる。図をドラッグすると拡大し、クリックまたは左右キーで選んだ区間の推力と消費質量を表示する。たとえば太陽中心の4変数解で第33区間から第34区間へ進むと、推力が0から0.384426 Nに変わる。上部の集計は全期間が対象。`CSVを開く` で別の計算から保存した9列の `thrust.csv` も読み込める。通信は不要。

HTMLの「推力ゼロ」はCSVの `magnitude_N` が厳密にゼロの区間を指す。4変数のスロットル停止と区別するため、区間の質量流量を力に換算した値も表示する。たとえば方向がゼロでスロットルが正なら、実推力がゼロでも消費が生じる。

実推力の大きさは3成分の二乗和の平方根。各成分は符号付きで、3軸とも同じ目盛を使う。各区間で指令が一定なので、切り替え時刻で値が跳ぶ階段図にした。横軸は出発からの経過時間、縦軸はN。1時間の例は分、長い例は日で表示する。図はPDFと幅4,200画素のPNGで保存した。

| 計算例 | 大きさ | X・Y・Z | 4段図 | 推力表 | 再開用TOML |
| --- | --- | --- | --- | --- | --- |
| 太陽中心 40区間・4変数 | [PDF](results/figures/thrust-magnitude.pdf)・[PNG](results/figures/thrust-magnitude.png) | [PDF](results/figures/thrust-components.pdf)・[PNG](results/figures/thrust-components.png) | [PDF](results/figures/thrust-history.pdf)・[PNG](results/figures/thrust-history.png) | [CSV](results/transfer-native/thrust.csv) | [指令・乗数](results/transfer-native/restart.toml) |
| 太陽中心 40区間・3変数 | [PDF](results/transfer-cartesian/figures/thrust-magnitude.pdf)・[PNG](results/transfer-cartesian/figures/thrust-magnitude.png) | [PDF](results/transfer-cartesian/figures/thrust-components.pdf)・[PNG](results/transfer-cartesian/figures/thrust-components.png) | [PDF](results/transfer-cartesian/figures/thrust-history.pdf)・[PNG](results/transfer-cartesian/figures/thrust-history.png) | [CSV](results/transfer-cartesian/thrust.csv) | [指令・乗数](results/transfer-cartesian/restart.toml) |
| MSJL 2区間・4変数 | [PDF](results/msjl-native/figures/thrust-magnitude.pdf)・[PNG](results/msjl-native/figures/thrust-magnitude.png) | [PDF](results/msjl-native/figures/thrust-components.pdf)・[PNG](results/msjl-native/figures/thrust-components.png) | [PDF](results/msjl-native/figures/thrust-history.pdf)・[PNG](results/msjl-native/figures/thrust-history.png) | [CSV](results/msjl-native/thrust.csv) | [初期推定](results/msjl-native/iniguess001.toml)・[補足](results/msjl-native/hddp-result.toml) |
| MSJL 2区間・3変数 | [PDF](results/msjl-cartesian/figures/thrust-magnitude.pdf)・[PNG](results/msjl-cartesian/figures/thrust-magnitude.png) | [PDF](results/msjl-cartesian/figures/thrust-components.pdf)・[PNG](results/msjl-cartesian/figures/thrust-components.png) | [PDF](results/msjl-cartesian/figures/thrust-history.pdf)・[PNG](results/msjl-cartesian/figures/thrust-history.png) | [CSV](results/msjl-cartesian/thrust.csv) | [初期推定](results/msjl-cartesian/iniguess001.toml)・[補足](results/msjl-cartesian/hddp-result.toml) |
| Sundman 10,000区間・4変数 | [PDF](results/twobodysundman_traj_optimal103/figures/thrust-magnitude.pdf)・[PNG](results/twobodysundman_traj_optimal103/figures/thrust-magnitude.png) | [PDF](results/twobodysundman_traj_optimal103/figures/thrust-components.pdf)・[PNG](results/twobodysundman_traj_optimal103/figures/thrust-components.png) | [PDF](results/twobodysundman_traj_optimal103/figures/thrust-history.pdf)・[PNG](results/twobodysundman_traj_optimal103/figures/thrust-history.png) | [CSV](results/twobodysundman_traj_optimal103/thrust.csv) | [指令・乗数](results/twobodysundman_traj_optimal103/restart.toml) |
| スパイラル 12,000区間・4変数 | [PDF](results/destiny_spiral_optimal203/figures/thrust-magnitude.pdf)・[PNG](results/destiny_spiral_optimal203/figures/thrust-magnitude.png) | [PDF](results/destiny_spiral_optimal203/figures/thrust-components.pdf)・[PNG](results/destiny_spiral_optimal203/figures/thrust-components.png) | [PDF](results/destiny_spiral_optimal203/figures/thrust-history.pdf)・[PNG](results/destiny_spiral_optimal203/figures/thrust-history.png) | [CSV](results/destiny_spiral_optimal203/thrust.csv) | [指令・乗数](results/destiny_spiral_optimal203/restart.toml) |

- 長い軌道では、[Sundmanの先頭300区間](results/twobodysundman_traj_optimal103/figures/thrust-first-300.pdf) と [スパイラルの先頭300区間](results/destiny_spiral_optimal203/figures/thrust-first-300.pdf) で個々の切り替えを確認できる。全区間の図も間引いていない。
- 太陽中心の4変数解は [軌道図](results/figures/transfer.pdf)、[状態41点](results/transfer-native/states.csv)、[反復履歴](results/transfer-native/iterations.csv) に対応する。比較用の3変数解にも [状態](results/transfer-cartesian/states.csv) と [反復履歴](results/transfer-cartesian/iterations.csv) がある。
- `thrust.csv` は1区間1行。`start_s`、`end_s` は経過秒、`Fx_N`、`Fy_N`、`Fz_N` と `magnitude_N` は実推力、`flow_equivalent_N` は質量流量に比推力と標準重力加速度を掛けた力。`mass_used_kg` は状態の質量差、`predicted_mass_used_kg` は流量と区間長から求めた消費量。
- 図の作成には taichi-skills の `trajectory-plot` と `presentation-scientific-figures` を参照した。[描画コード](figures.jl)では太陽中心のXY投影を等縮尺で表示し、位置と速度から節点間を3次補間した。青実線は噴射、緑破線は惰性飛行、濃紺の山形は進行方向。赤矢印は区間中点の推力のXY成分で、1 N当たり図上の0.52 × 10⁸ kmに相当する。[入力](../../../data/twobody_traj_iniguess001.toml)に基準日時と座標面の指定がないため、暦日や座標系名を仮定していない。

### 各軸を単独で表示する

同じ計算例の3軸には同じ縦軸範囲を使った。値がゼロ付近で重なる例は、上の推力表で数値を確認できる。

| 計算例 | X成分 | Y成分 | Z成分 |
| --- | --- | --- | --- |
| 太陽中心 40区間・4変数 | [PDF](results/figures/thrust-x.pdf)・[PNG](results/figures/thrust-x.png) | [PDF](results/figures/thrust-y.pdf)・[PNG](results/figures/thrust-y.png) | [PDF](results/figures/thrust-z.pdf)・[PNG](results/figures/thrust-z.png) |
| 太陽中心 40区間・3変数 | [PDF](results/transfer-cartesian/figures/thrust-x.pdf)・[PNG](results/transfer-cartesian/figures/thrust-x.png) | [PDF](results/transfer-cartesian/figures/thrust-y.pdf)・[PNG](results/transfer-cartesian/figures/thrust-y.png) | [PDF](results/transfer-cartesian/figures/thrust-z.pdf)・[PNG](results/transfer-cartesian/figures/thrust-z.png) |
| MSJL 2区間・4変数 | [PDF](results/msjl-native/figures/thrust-x.pdf)・[PNG](results/msjl-native/figures/thrust-x.png) | [PDF](results/msjl-native/figures/thrust-y.pdf)・[PNG](results/msjl-native/figures/thrust-y.png) | [PDF](results/msjl-native/figures/thrust-z.pdf)・[PNG](results/msjl-native/figures/thrust-z.png) |
| MSJL 2区間・3変数 | [PDF](results/msjl-cartesian/figures/thrust-x.pdf)・[PNG](results/msjl-cartesian/figures/thrust-x.png) | [PDF](results/msjl-cartesian/figures/thrust-y.pdf)・[PNG](results/msjl-cartesian/figures/thrust-y.png) | [PDF](results/msjl-cartesian/figures/thrust-z.pdf)・[PNG](results/msjl-cartesian/figures/thrust-z.png) |
| Sundman 10,000区間・4変数 | [PDF](results/twobodysundman_traj_optimal103/figures/thrust-x.pdf)・[PNG](results/twobodysundman_traj_optimal103/figures/thrust-x.png) | [PDF](results/twobodysundman_traj_optimal103/figures/thrust-y.pdf)・[PNG](results/twobodysundman_traj_optimal103/figures/thrust-y.png) | [PDF](results/twobodysundman_traj_optimal103/figures/thrust-z.pdf)・[PNG](results/twobodysundman_traj_optimal103/figures/thrust-z.png) |
| スパイラル 12,000区間・4変数 | [PDF](results/destiny_spiral_optimal203/figures/thrust-x.pdf)・[PNG](results/destiny_spiral_optimal203/figures/thrust-x.png) | [PDF](results/destiny_spiral_optimal203/figures/thrust-y.pdf)・[PNG](results/destiny_spiral_optimal203/figures/thrust-y.png) | [PDF](results/destiny_spiral_optimal203/figures/thrust-z.pdf)・[PNG](results/destiny_spiral_optimal203/figures/thrust-z.png) |

## モデルを選ぶ

`TwoBodyProblem`、`TwoBodySundman`、`DestinySpiral` の既定は従来の3変数 `cartesian` で、平滑化付きの質量流量とHDDPの二次近似を使う。4変数に切り替える例を示す。

```julia
using HybridDifferentialDynamicProgramming
m = TwoBodyProblem(control_formulation=:magnitude_relaxed_direction)
initial = load_trjdata_from_toml("data/twobody_traj_iniguess001.toml")
opts = load_config_from_toml("data/twobody_config001.toml")
status, trace, z = solve(HDDP(m, initial); opts..., is_silent=true)
@assert status == :solved
save_thrust_history(m, z, "thrust.csv")
```

4変数は $q=(\tau,d_x,d_y,d_z)$ で、$0\leq\tau\leq 1$、$\|\mathbf d\|\leq1$。物理単位での力と質量変化は次の式で求める。

$$
\mathbf F=T_{\max}\tau\mathbf d,\qquad
\dot m=-\frac{T_{\max}\tau}{g_0 I_{\rm sp}} .
$$

**ゼロ消費の条件はスロットル $\tau=0$。** $\tau>0$ かつ $\|\mathbf d\|<1$ のとき、実推力の大きさを使った換算量よりも消費が多くなる。$\mathbf d=0$ の場合も同じ。MSJLの補足出力では `diagnostics.relaxation_gap_kg` がこの余分な消費に対応する。

- 4変数形式の既定は `throttle_step="projected"`。ゼロ推力で方向の感度が消えるため、探索時だけ $\mathbf w=\tau\mathbf d$ と置き、$\|\mathbf w\|\leq\tau\leq 1$ へ射影する一次法を使う。伝播と再開用データには元の4変数を使う。二次近似による従来の更新は `solve(problem; throttle_step="hddp")` で選べる。
- 無次元終端残差の最大絶対値、入力範囲、線形化した制約の残差と一次最適性を調べる。`stationarity_gap` は更新の判定前、目的値と残差は判定後。反復数には最後の収束確認を含む。収束は大域最適性を保証しない。
- MSJL用の共通設定は [config-native001.toml](../../../examples/missions/two_arc_rendezvous/config-native001.toml)、初期推定は [iniguess001.toml](../../../examples/missions/two_arc_rendezvous/iniguess001.toml)、HDDP専用の設定は [hddp-native001.toml](../../../examples/missions/two_arc_rendezvous/hddp-native001.toml) を使う。共通設定の `[auxdata]` で `nu = 4`、`control_formulation = "magnitude_relaxed_direction"`、`massflow_model = "native"` を指定する。HDDPでは補足の先頭に明示した `control_formulation` が優先される。
- MSJLの `control_fwd` は物理推力3成分 [N]、`native_control_fwd` はスロットルと方向の4成分。HDDP独自の `restart.toml` の `control_fwd` はモデル単位の制御列なので、再開時に同じモデルと上限を指定する。Sundman 103は `TwoBodySundman(control_formulation=:magnitude_relaxed_direction, max_thrust=0.07)` を使う。このモデルでは無次元の0.07が0.700 Nに相当する。

## 数値例と比較条件

| 入力と設定 | 反復 | 最大絶対残差 | 消費質量 [kg] | スロットルゼロの区間 |
| --- | ---: | ---: | ---: | ---: |
| 太陽中心、3変数 | 2,133 | 2.64 × 10⁻⁸ | 396.770480 | — |
| 太陽中心、4変数 | 33 | 2.93 × 10⁻¹⁴ | 396.735869 | 17 / 40 |
| MSJL、3変数 | 41 | 3.99 × 10⁻¹⁰ | 0.006136 | — |
| MSJL、4変数 | 5 | 2.17 × 10⁻¹⁹ | 0.002781 | 0 / 2 |
| Sundman、保存解から4変数で再最適化 | 15 | 1.80 × 10⁻⁹ | 77.669540 | 8,020 / 10,000 |
| スパイラル、保存解から4変数で再最適化 | 40 | 1.36 × 10⁻¹¹ | 13.948095 | 3,476 / 12,000 |

保存した4変数解では、噴射中の方向ベクトルの長さと1との差は4例を通じて最大約2.22 × 10⁻¹⁶だった。スロットルがゼロの時間はSundmanで39.03031日、スパイラルで323.83929日。惰性飛行中の消費はいずれも0 kgだった。

1. **質量流量だけの比較。** MSJLの同じ1時間を推力ゼロで伝播した。従来の平滑化では5.802344 g減り、4変数では0 kgだった。上表の最適化では更新方法も異なる。特にMSJLは終端許容値も3変数が10⁻⁷、4変数が10⁻¹²で異なるため、消費や反復数の差を流量モデルだけに帰せない。[伝播結果と失敗例](results/limits.toml)
2. **40区間の再現性。** 旧版 `46a4447` ではHDDPの信頼領域計算が特異行列で停止した。正定値の場合はCholesky因子で解き、数値的に特異な場合は固有値分解を使う修正後は3変数でも収束した。両形式とも同じ初期推力、終端許容値10⁻⁷を使った。4変数解を物理単位・固定刻みRK4で再積分したとき、41節点での位置の最大成分差は2.295 cm。これは終端目標からの位置の最大成分差2.931 mmとは異なる。[集計](results/checks.toml)・[二次近似での再開](results/methods.toml)
3. **角度刻みでの比較。** 保存解の推力を維持したまま流量モデルだけを切り替えると、終端残差はSundmanで9.26 × 10⁻³、スパイラルで5.51 × 10⁻³に増えた。再最適化後はどちらも許容値10⁻⁵を満たした。区間の角度を固定しており、飛行時間は64.21日、442.53日に変わった。[長区間の結果](results/long-checks.toml)
4. **時刻と推力の照合。** 初期状態から状態と時刻を連続して積分し、物理時間でCSVを再生した。各区間を256分割した補償加算付きRK4で、全節点の位置の最大成分差はSundmanで4.96 mmから1.19 mm、スパイラルで4.43 mから15.7 cmになった。初版 `ce4b41b` の区間ごとに保存状態へ戻す計算も同じ推力と再積分法で比較した。128分割と256分割の位置の最大成分差はそれぞれ2.28 mm、11.1 cm。値は計算手法間の比較であり、実際の軌道予測精度を示すものではない。[分割数と誤差](results/time-replay.toml)

### 同じ推力履歴を使って質量流量の影響だけを調べる

40区間の実推力と時刻を固定して2通りの質量流量で再伝播した。4変数ではスロットルを実推力の大きさから換算し、噴射中の方向を単位ベクトルとした。平滑化によって増える消費量は、実推力の大きさを $F_k$ [N]、平滑化定数を $e=10^{-8}$ [N²] とすると次の式で計算できる。

$$
\Delta m = \sum_k \frac{\Delta t_k}{g_0 I_{\rm sp}}
\frac{e}{\sqrt{F_k^2+e}+F_k}.
$$

| 固定した推力列 | 3変数の流量での消費 | 4変数の流量での消費 | 平滑化による増分 | 増分のうち無推力時 |
| --- | ---: | ---: | ---: | ---: |
| 4変数で最適化 | 396.801228 kg | 396.735869 kg | 65.359 g | 65.345 g |
| 3変数で最適化 | 396.770480 kg | 396.742206 kg | 28.274 g | 0 g |

4変数解の推力を3変数の流量で再生すると、終端位置の目標からの最大成分差は202.61 km。逆に3変数解の推力を4変数の流量で再生すると276.98 kmになった。どちらも終端許容値を超えた。各方式で再最適化した解の差34.611 gには指令の変化も含まれる。推力列を他のモデルで使うときは、再伝播して制約を確認する。[計算と検査](check-flow.jl)・[同じ推力の再伝播結果](fixed-commands.toml)

## 初期値の影響と適用範囲

- Sundman 103の元の初期推定は1,778区間が推力上限0.700 Nを超える。ライブラリは入力を拒否する。別の初期値での比較に限り、コピー上で各方向を保ちながら上限を適用すると17反復で収束した。スパイラル203は速度方向の初期推力を二分法で決めた。信頼領域の初期半径0.1で93反復、同梱設定の0.001で94反復だった。[別の初期推定](results/initial-checks.toml)・[同じ設定での比較](results/spiral-starts.toml)
- 同梱設定で全区間ゼロから始めたスパイラル203は19反復で `trust_region_failed`。40区間のSundman 001も `trust_region_failed`、スパイラル001は初期軌道の半径ペナルティが無限大となり `nonfinite_model` で停止した。これらを収束例には含めていない。スパイラルの半径に対するペナルティは連続時間での下限を保証しない。
- MSJL連携は等時間刻みの二体問題で、指定した1フェーズの前進区間を解く。参照版 `f978752` の読込・変換関数で同梱例と実例の第4フェーズを照合した。実例は50区間の無推力伝播と再読込まで。未選択フェーズに元から0.0192 Nをわずかに超える値があり、既定の全体読込は拒否された。未選択部分を直交推力にして選択区間を検査した。MSJL本体による全体最適化や多天体摂動は検証範囲外。[MSJLの検証条件](../2026-12-12-msjl/README.md)

## Windowsで再現する

リポジトリ直下のPowerShellで実行する。検証環境はJulia 1.12.6、4スレッド、DifferentialEquations 8.1.1、OrdinaryDiffEqVerner 2.4.2、OSQP 0.8.1、CairoMakie 0.15.14。一括検査ではBLASを1スレッドに固定した。パッケージのキャッシュを無効にするため、初回の読込には時間がかかる。OSのセキュリティ設定の変更は不要。依存パッケージの導入が済んでいれば `Pkg.instantiate` は省略できる。

```powershell
$j = @('--startup-file=no','--project=.','--compiled-modules=no','--pkgimages=no','--threads=4')
$d = 'docs/review/2026-12-12-thrust'
julia @j -e 'using Pkg; Pkg.instantiate(;allow_autoprecomp=false)'
julia @j scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp-native001.toml native001 --plot
julia @j scripts/plot-thrust.jl "$d/results/transfer-native/thrust.csv" figures-new
```

検査には次のコマンドを使う。最初の2本は保存済みの図や表を検査する。3本目は同じ推力を2通りの流量で再伝播する。4本目は標準ライブラリだけで4変数解の一次最適性を検算する。`run-checks.jl` は新しいフォルダーに6例を計算し直し、図も作成する。`native001` と `results-new` には未使用のフォルダー名を指定する。

```powershell
julia @j "$d/check-outputs.jl" "$d/results"
julia @j "$d/check-figures.jl" "$d/results"
julia @j "$d/check-flow.jl" "$d/results"
julia @j "$d/check-stationarity.jl" "$d/results"
julia @j scripts/test-windows.jl
julia @j docs/review/2026-12-12-fixes/compare.jl
julia @j "$d/run-checks.jl" results-new
```

| 検証 | 内容 |
| --- | --- |
| [パッケージのテスト](../../../test/runtests.jl) | 756件。スロットルゼロでの解析解、一次・二次感度、入力範囲、退化した更新、MSJL再開、異常系を含む |
| [元コードと解析解](../2026-12-12-fixes/compare.jl) | 35件。調査開始時点の `d4c3f39` と比較 |
| [数値例の一括実行](run-checks.jl) | 612件。[3変数の既存出力](check-cartesian.jl)、[独立な時間積分](check.jl)、[長区間](check-long.jl)、[初期値](check-starts.jl)、[更新方法](check-methods.jl)、[異常系](check-limits.jl)、[スパイラル](check-spiral.jl)、[切替時刻](check-time.jl)、下記の2検査を含む |
| [CSV・TOMLの検査](check-outputs.jl) | 171件。6例、計22,084区間の時刻、推力3成分と大きさ、質量収支、再開用の指令を照合 |
| [推力図の検査](check-figures.jl) | 119件。時刻列と単位、ノルム、符号、図39組の出力形式、不正なCSVの拒否を確認 |
| [推力を固定した再伝播](check-flow.jl) | 77件。一括検査とは別に太陽中心とMSJLの各2例で、消費質量の式と伝播結果を照合 |
| [一次最適性の独立検算](check-stationarity.jl) | 16件。2例の保存解を読み、刻み幅と複素ステップの大きさを変えて再計算。乗数の符号を逆にした場合も確認 |

[3変数の比較データ](cartesian-46a4447.toml) は4変数導入前の `46a4447` で保存した。3モデルの噴射中と無推力の計6例で、状態の最大絶対差は0、一次微分は6.94 × 10⁻¹⁸、二次微分は2.78 × 10⁻¹⁷だった。検査には共通項目があるため件数は合算しない。

[初回の修正記録](../2026-12-12-fixes/README.md)にある二重積分器の試行回数は、最終確認を除くと元の184回から195回へ増えた。今回の信頼領域の修正後は215回で、再開時は0回だった。目的値は17.71408084869576で、元の値との差は約5.28 × 10⁻¹¹。終端残差は6.84 × 10⁻¹⁶だった。制約付きLQRの入力最大値は元の0.894427から上限の0.8になり、入力列と目的値は解析解と一致した。

### 4変数解の一次最適性を検算する

[検算スクリプト](check-stationarity.jl)はHDDPの感度計算とODEライブラリを呼ばず、保存した4変数の指令と終端乗数から一次最適性の指標を求める。対象は同梱の太陽中心40区間とMSJLの2区間。両例の時間刻み、単位、上限、目的関数の係数はスクリプト内に指定した。

探索変数を $z_k=(\tau_k,\tau_k\mathbf d_k)$、ラグランジアンを $L=J+\lambda^\top\psi$ とする。1変数ずつ虚数方向に微小量を加えて固定刻みRK4で再伝播し、勾配を求める。虚部を保つため、位置の大きさは $\sqrt{x^2+y^2+z^2}$ として計算する。各区間の勾配を $g_k=(a_k,\mathbf b_k)$ とすると、許容入力内での一次近似の改善幅は次のようになる。

$$
\frac{\partial L}{\partial z_j}\simeq\frac{\operatorname{Im}L(z+i h e_j)}{h},
\qquad
G=\sum_k\bigl[g_k^\top z_k-\min(0,a_k-\|\mathbf b_k\|)\bigr].
$$

| 4変数解 | ソルバーの記録 $G$ | 複素ステップ法 | 乗数の符号を逆にした場合 |
| --- | ---: | ---: | ---: |
| 太陽中心 40区間 | 7.351 × 10⁻¹¹ | 7.245 × 10⁻¹¹ | 45.13 |
| MSJL 2区間 | 8.985 × 10⁻¹⁸ | 8.929 × 10⁻¹⁸ | 2.781 × 10⁻⁷ |

表は $h=10^{-20}$ で、各区間の分割数は太陽中心が256、MSJLが16。分割数を半分にしたときの勾配の最大成分差はそれぞれ約1.18 × 10⁻¹¹、2.96 × 10⁻²¹だった。$h=10^{-16}$ に変えた結果とも照合した。両例で元の乗数を使うと許容値10⁻¹⁰を下回り、符号を逆にすると上回る。これは一次の条件に対する検査であり、大域最適性を保証しない。

### 図とCSVの照合

別の実行で再作成したCSV 10本、TOML 15本、PNG 46枚、図のPDF 39枚を照合した。再開用TOMLの作成日時とテキストの改行は比較から外し、PDFはページ寸法と描画データを比較した。計110ファイルが一致した。

[PDFの検査](check-pdf.py)ではCSVから実推力の大きさを再計算し、PDFの折れ線と照合する。Juliaの描画処理は使わない。Python 3.11以上と `pypdf` がある環境で実行できる。検証には `pypdf` 6.21.4を使った。

```powershell
python "$d/check-pdf.py" "$d/results"
```

- 推力履歴38枚で延べ245,324点の区間中点を照合し、縦方向の最大差は0.00246 pt未満だった。段差が0.008 ptを超える延べ92,389か所は切り替え時刻でも照合した。
- 軌道図の全40区間で噴射の有無、位置と速度から求めた曲線、23本の推力矢印の始点と先端を照合した。位置の最大差は0.00304 pt未満だった。
- ptは紙面上の長さで1 ptは1/72インチ。検査は同梱したレイアウト、線幅、色とCairoの出力形式を前提とする。描画方法が異なる場合は、CSV・TOMLの検査を先に行う。

[操作用HTMLの生成](build-viewer.py)にはPython 3.11以上の標準ライブラリを使う。6例のCSVをそのまま内蔵する。全22,084区間について、SVGに描いた推力の大きさと各軸の値を計88,336点で照合した。一括計算後に新しいHTMLを作る場合は次を実行する。

```powershell
python "$d/build-viewer.py" results-new thrust-viewer-new.html
```

### MSJLとの任意の照合

手元にMSJL参照版 `f978752` がある場合のみ、[MSJL読込・微分の比較](check-msjl-reader.jl)も実行できる。次の `$msjl` に参照版のルートを指定する。

```powershell
julia @j "$d/check-msjl-reader.jl" $msjl
```

参照版では、3行の物理推力をTOMLから読み込むと `Vector{Any}` になり、2区間を1区間と誤認する場合がある。整数の格子 `[0,1]` も空として扱われる。選択したフェーズでは、前進・後退の物理推力を指定の配列順で一次元にし、格子を浮動小数点数に統一した。元のファイルには書き込まない。

前進側を3変数で解く場合、後退側の `control_back` と `native_control_back` の矛盾が見逃されていた。上限0.5 Nで物理推力が `[0.1,0,0]` Nでも、4変数指令が `[0.4,0,0.5,0]` だとMSJLはY方向に0.1 Nと読む。現在は前進側をどちらの形式で解く場合も、後退側の2表現を[読込時に照合](../../../src/io/msjl.jl)する。正しい `[0.4,0.5,0,0]` は方向の長さを変えずに保つ。[異常入力の試験](../../../test/integration/msjl_thrust.jl)・[参照版での再現](check-msjl-reader.jl)

MSJL参照版の読込・変換関数を使い、12条件、234件の照合に成功した。前進・後退、惰性飛行、長さ1未満の方向、2通りの軸順、時刻の型に加え、推力と流量の式および制御微分も確認した。実例の第4フェーズでの照合は別途12件が成功した。

比較用スクリプトは参照版の2ファイルのSHA-256を改行正規化後に照合し、`control_formulation.jl` と `trjopt_util.jl` の読込部分だけを使用する。検証には同梱の合成例とその変形を使う。実例のファイルと参照版のコードは配布していない。

### スライドの再生成

同梱版はMarp Core 4.4.0で組版した。Marp原稿は `assets/` と同じ場所で開き、HTMLとMathJaxを有効にする。スライドの図を再生成する場合は `results-new/assets/` を使う。Marp CLIでPDFを再生成するコマンドを示す。出力名は同梱版と分けている。

```powershell
marp --html --allow-local-files --pdf "$d/hddp-thrust.md" -o hddp-thrust-new.pdf
```

[最初の調査](../2026-12-12/hddp-code-review.pdf)と[14件の修正記録](../2026-12-12-fixes/hddp-fixes.pdf)には、修正前の行番号と再現例を掲載した。
