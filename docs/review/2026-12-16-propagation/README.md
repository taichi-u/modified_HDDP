# 離散力積から連続推力への再最適化

[Marp PDF 全15ページ](propagation.pdf) ・ [HTML](propagation.html) ・ [原稿](propagation.md) ・ [設定と実行コード](../../../examples/paper/propagation/) ・ [最終結果](results/solutions.csv) ・ [全試行](results/path.csv)

**多周回4例とも、RTN 指令を使った連続推力の再帰型 HDDP で一次収束した。** 例1、3は直接、例2、4は補助重みを段階的に減らしてから重みゼロで解いた。離散解の終端質量と連続推力で再最適化した終端質量の差は 0.008〜0.091 kg。同じ推力を再生するだけの場合の差は 0.410〜5.164 kg だった。

## モデルを選ぶ

[MSJL 補足](../../../examples/missions/two_arc_rendezvous/hddp-native001.toml) または [多周回の入力](../../../examples/paper/propagation/continuous_thrust.toml) に指定する。

```toml
[dynamics]
propagation = "continuous_thrust"
```

| 設定 | 推力の解釈 | 質量更新 |
| --- | --- | --- |
| [impulse_kepler](../../../examples/paper/propagation/impulse_kepler.toml) | 区間先頭の速度増分と楕円 Kepler 伝播。Part 2 多周回再現例の既定 | $m_k\exp(-A/m_k)$ |
| [continuous_thrust](../../../examples/paper/propagation/continuous_thrust.toml) | 区間内で連続噴射し、時間で積分。本体と MSJL の既定 | $m_k-A$ |
| [sundman](../../../examples/paper/propagation/sundman.toml) | 連続推力のまま独立変数を軌道角に変更。時間節点は維持 | $m_k-A$ |

$H=T_{\max}\tau$、$\mathbf F=H\mathbf d$、$A=H\Delta t/(g_0 I_{\rm sp})$。$\tau$ は推力率、$\|\mathbf d\|\le 1$。ここでは4変数、マスリークなし。推力を区間始端の $\Delta\mathbf v=\mathbf F\Delta t/m_k$ に換算する規約は、このリポジトリの再現上の仮定である。論文の全条件と一致することを意味しない。元の [離散解](../2026-12-15-four-control/results/) は更新していない。

- [Julia 本体](../../../src/model/model_twobody.jl#L24) では `TwoBodyProblem(; dynamics_settings(path)...)` や `TwoBodyProblem(; propagation = :sundman)` を使う。方式を選んでから `HDDP` または `TwoBodyMap` を作る。[MSJL](../../../examples/missions/README.md) は `hddp-result.toml` に方式と消費則を記録する。3成分モデルでは従来どおり消費に平滑化項が入る。
- [離散写像](../../../src/dynamics/impulse_kepler.jl#L50) は逆時間で先に Kepler 伝播を戻し、出口質量から入口質量を解いて力積を取り消す。[Sundman](../../../src/dynamics/sundman.jl#L2) では $dt/d\nu=r^2/\|\mathbf r\times\mathbf v\|$。各区間の指定時間に一致する角度幅を反復で求め、時計の補正も含めて[二階まで微分](../../../src/dynamics/two_body.jl#L50)する。角運動量ゼロでは角度変換できない。固定角度刻みで経過時間が未知の場合は既存の `TwoBodySundman` を使う。
- 本体・MSJL では慣性系 XYZ 成分、多周回の [4変数例](../../../examples/paper/four_control/model.jl#L22) では動径・横・軌道面法線（RTN）成分を区間内で固定する。RTN は運動に伴い回転する。離散モデルの N 値は力積を区間時間で割った等価推力を示す。

## 同一指令を再生した結果

[独立検算](../../../examples/paper/propagation/verify.py#L70) は元の CSV から慣性系ベクトルと RTN 指令を別々に読み、km、s、kg、N で計算した。離散モデルは二分法で Kepler 方程式を解いた。連続推力は7状態の RK4 で、RTN の基底も各段で更新した。符号付き誤差は $\Delta a=a_f-1.95\,{\rm au}$。右2列は最大刻み45分。

| 例 | 日数 | 区間 | 上限 N | 離散の Δa | 慣性系一定の Δa | RTN 一定の Δa |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1165.65 | 40 | 0.2 | +7.3 m | −4,040,376 km | +4,467,274 km |
| 2 | 2325.30 | 80 | 0.14 | −12.3 m | −12,516,365 km | +2,995,284 km |
| 3 | 4650.60 | 160 | 0.05 | +9.7 m | −82,444,819 km | +1,006,897 km |
| 4 | 8719.88 | 300 | 0.015 | −15.3 m | −114,218,478 km | +286,618 km |

[刻み別の再伝播](results/replay.csv) で例1の最大刻みを6時間から45分に変えたときの Δa の差は慣性系で約7.1 m、RTN で約2.5 m。質量則だけで軌道の差は説明できない。各例の1区間は約29日であり、4行の比較は同じ問題の格子細分化試験にはならない。

## 同じ時間節点での再最適化

[再計算コード](../../../examples/paper/propagation/run.jl#L16) は各離散解の極座標指令 $u=(\tau,\theta,\phi,\rho)$ と終端乗数 $\lambda$ だけを使う。状態は初期状態から新しく積分する。$\mathbf d=\rho\mathbf n(\theta,\phi)$、$0\le\tau,\rho\le1$。時間と区間数は固定し、噴射の有無も含めて全区間を更新した。

$$
J=1-\frac{m_f}{1000\,{\rm kg}}+\frac{\omega}{N}\sum_k(\tau_k-\tau_0)^2,
\qquad \psi=(a_f/a_\star-1,\ e_f\cos\nu_f,\ e_f\sin\nu_f)=0.
$$

[RTN の連続運動](../../../examples/paper/propagation/rtn.jl#L5) は $\dot R=v_r$、$\dot v_r=(v_t^2-\mu/R)/R+F_R/m$、$\dot v_t=-v_r v_t/R+F_T/m$。面外力は面の向きを変える。到着経度と軌道面は自由で、面の向きを消去できる問題に限る。位置と速度を指定する会合には7状態モデルを使う。時間積分は Vern9 を各区間4分割で使用した。

初期半径は例3で 0.003、ほかは 0.01。上限 0.1、両側判定の外側の幅 0.5、初期ペナルティ係数 1、固有値の打切り $10^{-12}$。停止基準は全段で予測改善量 $10^{-11}$、主制約違反 $10^{-10}$、KKT 残差 $10^{-7}$。最初は補助重み $\omega=0$。例2は `trust_region_failed / below_band`、例4は `numerical_failure / max_lambda` で停止した。両例とも元の指令・乗数から再出発し、円軌道スパイラルから得た基準推力率 $\tau_0$ に対する偏差の重みを 0.02 から半減した。例2は7段、例4は13段の後、重みをゼロにした。中間段の停止は [全試行](results/path.csv) に残し、有限な指令と乗数だけを次段の初期値に使った。

| 例 | 離散 kg | 再生 kg | 再最適化 kg | 最終段 / 全判定 | KKT 残差 | RK4 の Δa | 推力図・制御則 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 655.901 | 650.738 | 655.894 | 20 / 20 | 4.89e−11 | +10.91 m | [図](assets/case1-thrust.svg)・[TOML](results/case1-policy.toml) |
| 2 | 656.096 | 652.492 | 656.026 | 83 / 651 | 4.47e−9 | +13.76 m | [図](assets/case2-thrust.svg)・[TOML](results/case2-policy.toml) |
| 3 | 654.560 | 653.228 | 654.469 | 82 / 82 | 3.55e−10 | −12.00 m | [図](assets/case3-thrust.svg)・[TOML](results/case3-policy.toml) |
| 4 | 651.491 | 651.081 | 651.462 | 307 / 1184 | 6.41e−8 | +0.03 m | [図](assets/case4-thrust.svg)・[TOML](results/case4-policy.toml) |

全例 `first_order_converged`。最小曲率はゼロで二次条件は通っていない。惰行時は方向を変えても費用が変わらない。局所二次十分条件や大域最適性を保証しない。

![太陽中心の例1と区間中央の慣性推力](assets/orbit.svg)

## 別実装による検査

- [離散再現](results/impulse.csv) は4例とも判定1回、指令更新0回で元の解を再現した。
- [7状態での再積分](results/refit-check.csv) は4例、最大刻み90分と45分で全区間の長半径・離心率・質量を照合した。45分で Julia との差は最大 0.91 m、$6.70\times10^{-12}$、$5.49\times10^{-9}$ kg。例4の終端の +0.03 m は積分方式間の差より小さいため、cm 級の精度を主張できない。
- [角度積分](results/controls-check.csv) で連続解の4例を再伝播したとき、長半径差は最大 4.02 mm。例1はさらに離散解から [Sundman で再最適化](results/sundman.csv) し、20回の判定で 655.893599 kg を得た。[独立再伝播](results/sundman-check.csv) と [制御則](results/sundman1-policy.toml) も保存した。
- [随伴による指令検査](../../../examples/paper/propagation/check.jl) では $\tau\mathbf d$ と $\tau$ を独立に微分し、終端ラグランジアンの勾配をそれぞれ $g,b$ とした。惰行304区間は質量変化ゼロで $b-\|g\|>0$、最大推力259区間は $b-\|g\|<0$。中間推力17区間では絶対値が最大 $6.42\times10^{-8}$。噴射した276区間は全て $\|\mathbf d\|=1$ を確認した。

## 例1を慣性系一定でも解き直す

上の4例に対して、[例1だけを本体の7状態モデルで比較](../../../examples/paper/propagation/inertial.jl)した。元の離散解の各節点における RTN 基底を事前に保存し、その後は動かさない。推力を XYZ へ変換し、[元の慣性系の列](../2026-12-15-four-control/results/case1.csv) と各区間で一致することを確認してから、全40区間の指令を再最適化した。位置と速度の終端6等式を課す会合問題とは異なり、ここでも長半径と円軌道条件だけを指定した。

初期半径を変えた4試行は半径上限 0.1 で `max_lambda` に達した。初期半径と上限をともに 0.01 にすると、162回で極座標の一次判定を通過した。ただし、この点では終端質量 654.291624 kg、最小曲率 −0.816、惰行時の最小切替関数は −1.00e−4 だった。

惰行時は $\tau=0$ なので $\partial\mathbf F/\partial\mathbf d=0$。そこで [混合微分から全方向の勾配を復元](../../../examples/paper/propagation/inertial.jl#L32) し、$b-\lVert g\rVert < -10^{-7}$ の区間だけ、推力ゼロのまま初期方向を $-g/\lVert g\rVert$ に変更した。再開した HDDP では推力率・方向とも自由にした。この追加検査と再開は慣性系の比較スクリプトに限定している。

[全試行](results/inertial.csv) の最終行は `verified=true`。重みを加えず、同じ3つの停止基準で解いた。再開の途中で反復上限と信頼領域の縮小限界に達したため、有限な指令と乗数で反復を再開した。最終的に最小切替関数は +1.11e−4、KKT 残差は 4.84e−8、最小曲率はゼロである。最初の極座標の一次判定に比べて 18.6 g 多く質量を残せた。これは例1の一つの局所的な結果で、RTN 一定と慣性系一定の優劣を一般化できない。

| 例1の区間内の指令 | 再生時の Δa | 再最適化後の Δa（独立 RK4） | 終端質量 | 指令と制御則 |
| --- | ---: | ---: | ---: | --- |
| 慣性系 XYZ 成分一定 | −4,040,376 km | [−26.15 m](results/inertial-check.csv) | 654.310209 kg | [推力図](assets/inertial1-thrust.svg)・[CSV](results/inertial1.csv)・[TOML](results/inertial1-policy.toml) |
| 局所 RTN 成分一定 | +4,467,274 km | [+10.91 m](results/refit-check.csv) | 655.893599 kg | [推力図](assets/case1-thrust.svg)・[CSV](results/case1.csv)・[TOML](results/case1-policy.toml) |

慣性系の制御則では `basis_by_interval` に区間ごとの固定基底を列優先で保存した。角度だけを現在の状態の RTN 基底に掛けると異なる指令になる。再生だけを行う場合は CSV の XYZ 成分を使う。

## MSJL の1時間例

[三方式の比較](results/msjl.csv) は多周回とは別の、慣性系2区間の会合問題である。同じ初期推定、同じ推力上限で、終端6成分の許容誤差 $10^{-12}$、停留条件 $10^{-10}$ を維持した。既定の初期半径 0.2、ペナルティ係数 $10^5$、乗数尺度（位置 $10^4$、速度 10）では連続推力が44回で一次収束した。離散力積と Sundman はそれぞれ134回、132回で信頼領域の縮小限界に達した。

| 調整例 | 初期半径 | 初期ペナルティ | 位置・速度の乗数尺度 | 判定回数 | 無次元終端残差の最大値 |
| --- | ---: | ---: | ---: | ---: | ---: |
| [離散力積](results/impulse_kepler-tuned.toml) | 0.05 | 10000 | 1000、1 | 44 | 8.17e−13 |
| [Sundman](results/sundman-tuned.toml) | 0.1 | 10000 | 10000、10 | 50 | 6.42e−13 |

調整例は予備試験で選んだ。この1時間例に限る設定で、既定値には反映していない。[比較コード](../../../examples/paper/propagation/msjl.jl) は標準3通りと調整2通りを別々に保存し、再開時の方式と状態履歴を照合する。

## 再実行

リポジトリ直下から、新しい出力先を指定する。使用環境は Julia 1.12.6、BLAS 1スレッド。Windows でキャッシュの読み込みが制限される場合は `julia` の直後に `--startup-file=no --compiled-modules=no --pkgimages=no` を付ける。

```sh
julia --project=. --threads=4 scripts/test-windows.jl
julia --project=. examples/paper/propagation/run.jl examples/paper/propagation/impulse_kepler.toml paper-check
julia --project=. examples/paper/propagation/run.jl examples/paper/propagation/continuous_thrust.toml continuous
julia --project=. examples/paper/propagation/run.jl examples/paper/propagation/sundman.toml angular 1
julia --project=. examples/paper/propagation/inertial.jl inertial
julia --project=. examples/paper/propagation/check.jl continuous
python -B examples/paper/propagation/verify.py continuous
python -B examples/paper/propagation/verify.py continuous continuous
python -B examples/paper/propagation/verify.py angular angular
python -B examples/paper/propagation/verify.py inertial inertial inertial
node examples/paper/propagation/figures.mjs continuous figures inertial
julia --project=. examples/paper/propagation/msjl.jl msjl-check
```

[Julia 全2,511件が合格](results/test-summary.txt)。設定の競合、逆伝播、消費質量、時間変数を含む一次・二次微分、MSJL 再開、例1の RTN 再最適化は [伝播テスト](../../../test/physics/propagation.jl) に含めた。慣性系の比較と7状態の独立検算は別途実行した。

`run.jl` の末尾で例番号を省略すると4例を実行する。`verify.py` は出力先だけなら元の離散解を検算し、第2引数がある場合はそのフォルダーの再最適化結果を検算する。保存版では `paper-check/solutions.csv` を `impulse.csv`、角度積分の結果を `sundman*.csv`、`sundman1-policy.toml` に整理した。慣性系の例1のファイルは `inertial` で始まる。推力履歴の `Fr_N, Ft_N, Fn_N` は RTN 成分、`orbit.csv` の `Fx_N, Fy_N, Fz_N` は独立積分で得た各時刻の慣性系成分である。
