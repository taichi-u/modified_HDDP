---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: 離散力積と連続推力の比較
style: |
  section td mjx-container {font-size:94%!important}
  section p:has(>img) {text-align:center}
  section h6 {margin:0 0 6px!important}
  section h1 {line-height:1.26;margin:0 0 13px!important}
  section h1+p {margin:0 0 13px!important}
  section pre {margin:0 0 14px!important;padding:9px 20px!important;line-height:1.3!important}
  section pre code {line-height:1.3!important}
  section th,section td {padding:6px 14px!important}
  section {padding-top:42px!important;display:flex!important;justify-content:flex-start!important}
  section h6:first-child {margin-top:0!important}
  section h1+p {margin-top:0!important}
  section {background:white;color:#17334b;font:24px/1.45 "Yu Gothic","Meiryo",sans-serif;padding:50px 65px;justify-content:flex-start}
  h1 {color:#102e4a;font-size:41px;margin:0 0 14px}
  h6 {color:#006f70;font-size:20px;letter-spacing:.03em;margin:0 0 8px}
  p {margin:0 0 18px}
  code {font:22px/1.45 Consolas,"Yu Gothic",monospace;color:#143b53;background:#eef4f7}
  pre {font-size:22px;line-height:1.45;color:#143b53;background:#eef4f7;border:0;padding:15px 22px;margin:6px 0 22px}
  pre code {font-size:22px;padding:0}
  table {display:table;width:100%;font-size:22px;margin:2px 0 14px}
  th {color:white;background:#14344e}
  th,td {padding:10px 15px;border:0;border-bottom:1px solid #d6e0e6}
  tr,tr:nth-child(2n){background:white;border:0}
  strong {color:#006e6b}
  blockquote {position:absolute;bottom:68px;left:65px;right:65px;padding:12px 0 0;border:0;border-top:2px solid #b9d3d6;font-size:22px;color:#17334b}
  blockquote p {margin:0}
  .refs {position:absolute;bottom:22px;left:65px;font-size:17px;color:#476880}
  a {color:#1d6474;text-decoration:underline}
  section::after{right:54px;bottom:22px;font-size:17px;color:#456073}
---


###### 01　／　HDDP　　多周回軌道のモデル比較
# 離散解を初期値に、連続推力で4例が一次収束

目標は長半径 1.95 au の円軌道。飛行時間、区間数、推力上限は各例のまま固定した。

| 例 | 区間 | 離散解の質量 | 同じ指令で連続伝播 | 連続推力で再最適化 | 検算した長半径誤差 |
|:--:|--:|--:|--:|--:|--:|
| 1 | 40 | 655.901 kg | 650.738 kg | **655.894 kg** | +10.91 m |
| 2 | 80 | 656.096 kg | 652.492 kg | **656.026 kg** | +13.76 m |
| 3 | 160 | 654.560 kg | 653.228 kg | **654.469 kg** | −12.00 m |
| 4 | 300 | 651.491 kg | 651.081 kg | **651.462 kg** | +0.03 m |

質量は終端値。連続推力では局所 RTN 成分を区間ごとに固定した。右端は独立した7状態 RK4 による再伝播（最大刻み45分）。

> 例1・3は直接収束。例2・4は補助項を段階的に外し、最後に同じ目的関数で解いた。

<div class="refs">Lantoine &amp; Russell, Part 2 §6　／　results/solutions.csv　・　results/refit-check.csv</div>

---

###### 02　／　質量の更新
# 同じ力積でも、消費する質量が変わる

流量に対応する力を $H=T_{\max}\tau$、排気速度を $v_e=g_0I_{\rm sp}$、質量換算した力積を $A=H\Delta t/v_e$ とする。

| 伝播方式 | 区間での推力の扱い | 次の節点の質量 |
|:--|:--|:--|
| `impulse_kepler` | 入口で $\Delta\mathbf v=H\mathbf d\,\Delta t/m_k$ を加算し惰行 | $m_k\exp(-A/m_k)$ |
| `continuous_thrust` | 変化する質量で加速度を計算、$\dot m=-H/v_e$ | $m_k-A$ |
| `sundman` | 連続推力を角度で積分し、実時間を合わせる | $m_k-A$ |

$$
m_{\rm imp}-m_{\rm cont}
=m_k\left(e^{-A/m_k}-1+A/m_k\right)
=\frac{A^2}{2m_k}+O\left(\frac{A^3}{m_k^2}\right)
$$

> 入口質量が同じなら、正の力積で離散モデルの残存質量が大きい。例1の累積差は 5.164 kg。

<div class="refs">src/dynamics/propagation.jl　89–100 行　・　src/dynamics/TwoBodyPropagator.jl　79–103 行　・　results/replay.csv</div>

---

###### 03　／　保存した離散解をそのまま再伝播
# 区間中にどの座標系で推力を固定するか

同じ離散解から慣性系の推力列と局所 RTN 指令列を取り出した。表は目標長半径に対する符号付き誤差。

| 例 | 離散モデルを再現 | 慣性系の成分を一定 | RTN の成分を一定 | 離散と連続の質量差 |
|:--:|--:|--:|--:|--:|
| 1 | +7.3 m | −4,040,376 km | +4,467,274 km | 5.164 kg |
| 2 | −12.3 m | −12,516,365 km | +2,995,284 km | 3.603 kg |
| 3 | +9.7 m | −82,444,819 km | +1,006,897 km | 1.332 kg |
| 4 | −15.3 m | −114,218,478 km | +286,618 km | 0.410 kg |

RTN は動径・横・軌道面法線の3軸。RK4 の各段で基底を更新する。慣性系では保存した XYZ 成分を区間末まで変えない。

> 例1で刻みを6時間から45分へ縮めても、長半径誤差の変化は両方式とも8 m 未満だった。

<div class="refs">examples/part2/propagation/verify.py　17–102 行　・　results/replay.csv　／　各例で飛行時間と推力上限は異なる</div>

---

###### 04　／　入力設定
# 伝播方式を実行前に明示する

MSJL の HDDP 補足ファイルと多周回例の設定で、同じキーを使う。

```toml
[dynamics]
propagation = "continuous_thrust"
```

| 設定値 | 使い分け | 独立変数 |
|:--|:--|:--|
| `impulse_kepler` | Part 2 の離散モデルを再現 | 区間先頭の力積と Kepler 伝播時間 |
| `continuous_thrust` | 低推力の物理時間積分 | 時間 $t$ |
| `sundman` | 同じ推力と時間節点で角度積分を検算 | 軌道角 $\nu$、$dt/d\nu=r^2/\lVert\mathbf r\times\mathbf v\rVert$ |

> 既定は MSJL と本体が連続推力、従来の多周回再現例が離散力積。保存結果にも方式を記録する。

<div class="refs">src/dynamics/propagation.jl　6–29、102–139 行　・　src/util/msjl.jl　170–179、304–344 行</div>

---

###### 05　／　再帰型 HDDP の初期化
# 離散解から指令と終端乗数を引き継ぐ

最初に全節点の状態を再計算する。推力率 $\tau$ と方向 $\mathbf d=\rho\,\mathbf n(\theta,\phi)$ の4変数を全区間で更新する。

$$
\min J = 1-\frac{m_f}{1000\,{\rm kg}}
+\frac{\omega}{N}\sum_k(\tau_k-\tau_0)^2,\qquad
\boldsymbol\psi=(a_f/a_\star-1,\ e_f\cos\nu_f,\ e_f\sin\nu_f)=\mathbf 0
$$

| 例 | 直接試行（$\omega=0$） | 補助項ありの段数 | 最終段の判定回数 | 全試行の判定回数 |
|:--:|:--|--:|--:|--:|
| 1 | 一次収束 | 0 | 20 | 20 |
| 2 | 信頼領域の縮小限界 | 7 | 83 | 651 |
| 3 | 一次収束 | 0 | 82 | 82 |
| 4 | 数値計算停止（`max_lambda`） | 13 | 307 | 1,184 |

> 例2・4は元の離散解から再出発した。基準推力率からの偏差に掛ける重みを 0.02 から半減し、最後はゼロにした。

<div class="refs">examples/part2/propagation/run.jl　16–50 行　・　results/path.csv　／　途中で停止した段も全試行に含む</div>

---

###### 06　／　返却点の検査
# 4例とも一次条件を満たし、二次条件は未達

停止基準は予測改善量 $10^{-11}$、主制約違反 $10^{-10}$、KKT 残差 $10^{-7}$。数値は無次元量。

| 例 | 予測改善量 | 最大主制約違反 | KKT 残差 | 最小曲率 |
|:--:|--:|--:|--:|--:|
| 1 | 2.22 × 10⁻²⁰ | 4.89 × 10⁻¹¹ | 4.89 × 10⁻¹¹ | 0 |
| 2 | 2.65 × 10⁻¹⁷ | 5.80 × 10⁻¹¹ | 4.47 × 10⁻⁹ | 0 |
| 3 | 1.10 × 10⁻¹⁷ | 4.62 × 10⁻¹¹ | 3.55 × 10⁻¹⁰ | 0 |
| 4 | 6.01 × 10⁻¹³ | 3.98 × 10⁻¹¹ | 6.41 × 10⁻⁸ | 0 |

惰行時には推力の方向を変えても状態と費用は変わらない。別途、全方向への微小噴射を調べたところ、惰行した304区間すべてで切替関数 $b-\lVert g\rVert$ は正だった。

> 判定は `first_order_converged`。二次十分条件と大域最適性の保証は得られていない。

<div class="refs">results/solutions.csv　・　results/controls-check.csv　／　g は推力ベクトル、b は流量に対する終端ラグランジアンの勾配</div>

---

###### 07　／　独立した七状態の再伝播
# 例1では3回の噴射で目標の円軌道に到達

![w:945](assets/orbit.svg)

> 終端では長半径と円軌道条件を指定した。到着経度と軌道面は自由で、特定天体との会合条件は課していない。

<div class="refs">results/orbit.csv　・　examples/part2/propagation/verify.py　105–168 行　／　XY 等縮尺、時間刻みは最大45分</div>

---

###### 08　／　連続推力の指令履歴　　1,165.65 日　・　推力上限 200 mN
# 例1　40区間のうち15区間で噴射

![w:1070](assets/case1-thrust.svg)

> 最大推力 12 区間、中間推力 3 区間、惰行 25 区間。終端質量は 655.894 kg。

<div class="refs">results/case1.csv　／　R は動径、T は横、N は面法線。各成分を同一の縦軸で表示。灰色は推力率ゼロの区間。</div>

---

###### 09　／　連続推力の指令履歴　　2,325.30 日　・　推力上限 140 mN
# 例2　80区間のうち21区間で噴射

![w:1070](assets/case2-thrust.svg)

> 最大推力 16 区間、中間推力 5 区間、惰行 59 区間。終端質量は 656.026 kg。

<div class="refs">results/case2.csv　／　R は動径、T は横、N は面法線。各成分を同一の縦軸で表示。灰色は推力率ゼロの区間。</div>

---

###### 10　／　連続推力の指令履歴　　4,650.60 日　・　推力上限 50 mN
# 例3　160区間のうち58区間で噴射

![w:1070](assets/case3-thrust.svg)

> 最大推力 53 区間、中間推力 5 区間、惰行 102 区間。終端質量は 654.469 kg。

<div class="refs">results/case3.csv　／　R は動径、T は横、N は面法線。各成分を同一の縦軸で表示。灰色は推力率ゼロの区間。</div>

---

###### 11　／　連続推力の指令履歴　　8,719.88 日　・　推力上限 15 mN
# 例4　300区間のうち182区間で噴射

![w:1070](assets/case4-thrust.svg)

> 最大推力 178 区間、中間推力 4 区間、惰行 118 区間。終端質量は 651.462 kg。

<div class="refs">results/case4.csv　／　R は動径、T は横、N は面法線。各成分を同一の縦軸で表示。灰色は推力率ゼロの区間。</div>

---

###### 12　／　再利用と検算
# 保存した解を別の伝播方式で確認する

Sundman で4例を再伝播。例1は再最適化でも20回の判定で 655.893599 kg を得た。

| 比較対象 | 連続推力の解との差 | 比較した範囲 |
|:--|--:|:--|
| Sundman の長半径 | 最大 4.02 mm | 4例の終端 |
| 独立 RK4 の長半径 | 最大 0.91 m | 4例の全節点、最大刻み45分 |
| 独立 RK4 の質量 | 最大 5.49 × 10⁻⁹ kg | 同上 |

`case1-policy.toml` には方式、RTN 指令、基準状態、終端乗数と制御則を保存した。方式を変更する際は指令から状態を伝播し直し、制御則も新しい軌道で再計算する。

> MSJL では慣性系の推力を使う。RTN 成分をそのまま XYZ の列へコピーすると、別の軌道になる。

<div class="refs">results/sundman.csv　・　results/controls-check.csv　・　results/refit-check.csv　・　data/msjl/README.md</div>

---

###### 13　／　MSJL　　慣性系の1時間例
# 許容誤差を保ち、三方式で一次収束を確認

全方式で同じ初期推定を使用。終端6成分の許容誤差は $10^{-12}$、停留条件は $10^{-10}$。

| 方式 | 既定の判定 | 初期半径 | 初期ペナルティ | 乗数尺度（位置／速度） | 収束時の判定回数 |
|:--|:--|--:|--:|--:|--:|
| 連続推力 | 一次収束 | 0.20 | 10⁵ | 10⁴ ／ 10 | 44 |
| 離散力積 | 縮小限界 | 0.05 | 10⁴ | 10³ ／ 1 | 44 |
| Sundman | 縮小限界 | 0.10 | 10⁴ | 10⁴ ／ 10 | 50 |

既定の初期半径・ペナルティ・乗数尺度は1行目の値。下2行はその例で収束した設定を示す。連続推力と Sundman の消費質量は約 2.78 g、離散力積は約 4.41 g だった。

> この例は慣性系で2区間の会合問題。多周回例とは時間、終端条件、指令の座標系が異なる。

<div class="refs">examples/part2/propagation/msjl.jl　・　results/msjl.csv　／　入力と補足ファイルを読み直し、再開時の一致も確認</div>

---

###### 14　／　補足実験　　例1を慣性系の7状態で解く
# 惰行中の方向を見直し、燃料を18.6 g 節約

推力率ゼロでは方向だけを変えても推力は変わらない。微小噴射の方向を全方向から選び直す。

$$
\min_{\lVert d\rVert\le 1}\left.\frac{d\mathcal L}{d\tau}\right|_{\tau=0^+}
=\min_{\lVert d\rVert\le 1}(b+g^\mathsf{T}d)=b-\lVert g\rVert
$$

| 検査した点 | 終端質量 | 惰行中の最小切替関数 | 最小曲率 |
|:--|--:|--:|--:|
| 最初の一次収束 | 654.291624 kg | −1.00 × 10⁻⁴ | −0.816 |
| 方向の再設定後 | 654.310147 kg | −1.16 × 10⁻⁵ | 0 |
| 最終結果 | **654.310209 kg** | **+1.11 × 10⁻⁴** | 0 |

> 負の区間で推力率をゼロに保ったまま初期方向を変え、推力率と方向を HDDP で再最適化した。

<div class="refs">examples/part2/propagation/inertial.jl　32–67 行　・　results/inertial.csv　／　初期半径と拡大上限はともに 0.01</div>

---

###### 15　／　補足実験　　慣性系一定の再最適化
# 例1　慣性系と局所系で終端質量に1.58 kg の差

![w:1070](assets/inertial1-thrust.svg)

> 慣性系一定で 654.310 kg、RTN 一定で 655.894 kg。慣性系の独立再伝播で長半径誤差は −26.15 m。

<div class="refs">results/inertial1.csv　・　results/inertial-check.csv　／　同じ離散解から開始。両方とも一次収束で、二次十分条件は未達。</div>
