---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: 多周回HDDPの終端条件とスケーリング
style: |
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

###### 01　/　多周回軌道遷移　　Lantoine & Russell（2012）Part 2, §6

# 元の推力上限で、多周回4例が一次収束した

目標は半径 1.95 au の円軌道。終端の経度と軌道面は自由とし、消費質量を最小化した。

| ケース | 周回数の目安 | 上限 N | 終端質量 kg | 長半径誤差 m | 離心率 | KKT 残差 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 0.200 | 655.901 | −6.42 | 4.75×10⁻¹¹ | 2.16×10⁻⁹ |
| 2 | 5 | 0.140 | 656.078 | +1.04 | 1.06×10⁻¹⁰ | 8.06×10⁻¹⁰ |
| 3 | 9 | 0.050 | 654.677 | −0.35 | 9.29×10⁻¹¹ | 1.42×10⁻¹⁰ |
| 4 | 17 | 0.015 | 651.738 | −0.42 | 6.01×10⁻¹¹ | 5.47×10⁻¹⁰ |

元の7状態で推力を再伝播して質量と軌道要素を検算した。KKT 残差は縮約した HDDP の値。

> **長半径と離心率の表現を改め、平滑化を段階的に外した。** 最終計算のマスリークは全例ゼロ。

<div class="refs">Part 2, pp.18–20, Table 4 ｜ results/solutions.csv ｜ examples/part2/scaling/run.jl</div>

---

###### 02　/　終端条件　　式 (21)・(22)

# 円軌道では離心率の二乗の勾配が消える

横軸は長半径を目標に固定した楕円の離心率。条件数は小さいほど各方向の感度が均等になる。

![w:1060](assets/conditioning.svg)

> $e=10^{-3}$ で条件数は **5,846 → 6.35**。円軌道で元の2行の階数は1、新しい3行は3。

<div class="refs">位置を目標半径、速度を円軌道速度で正規化。両軸は対数目盛 ｜ terms.jl 3–30行 ｜ results/jacobian.csv</div>

---

###### 03　/　同じ目標を表す3条件

# 長半径と、符号を持つ離心率の2成分を指定する

$r=\|\mathbf r\|$、$h=\|\mathbf r\times\mathbf v\|$、$v_r=\mathbf r^\top\mathbf v/r$、$v_t=h/r$ とする。

$$
\psi = \begin{bmatrix} a/a_* - 1 \\ c \\ b \end{bmatrix},\qquad
c = \frac{h v_t}{\mu}-1,\qquad b=\frac{h v_r}{\mu},\qquad e^2=c^2+b^2
$$

| 項目 | 指定する内容 | 正規化・単位 |
|---|---|---|
| 長半径 | $a_* = 1.95$ au | $a_*$ で割った相対誤差 |
| 離心率 | $c=b=0$ で円軌道 | 両方とも無次元 |
| 質量 | 終端は自由。消費量を最小化 | $m/M$、$M=1{,}000$ kg |
| 推力 | 局所の径・接線・法線方向を使用 | 推力率 $0\le\tau\le1$ と2角（rad） |

> $c=b=0$ なら $v_r=0$ かつ $v_t=\sqrt{\mu/r}$。終端の位置角や軌道面を新たに固定しない。

<div class="refs">円軌道に近い楕円で h &gt; 0 を仮定 ｜ model.jl 11–37、60–84行 ｜ 元の条件は orbits.jl 53–58行</div>

---

###### 04　/　拡張ラグランジアン　　初期値での比較

# 元の初期値では離心率のペナルティが極端に小さい

ケース1の同じ微小推力で比較。乗数はすべてゼロ、元の長半径の単位は $10^8$ km。

$$
\mathcal L = w_m(1-m_f/M) + \lambda^\top W\psi + \sigma\|W\psi\|_2^2
$$

| 設定 | 消費質量の項 | 長半径の罰則 | 離心率の罰則 |
|---|---:|---:|---:|
| 元の式、σ = 0.001 | 1.03×10⁻⁵ | 2.02×10⁻³ | 7.77×10⁻¹¹ |
| 3条件、σ = 1 | 1.03×10⁻⁵ | 2.37×10⁻¹ | 2.79×10⁻⁴ |

$e=10^{-3}$、$\sigma=1$ の例では、元の罰則は $e^4=10^{-12}$、2成分の罰則は $c^2+b^2=10^{-6}$。

> **重みは全項1を採用。** 数値の大小に加え、制約勾配・実誤差・停留性を別々に確認した。

<div class="refs">係数 1/2 は付かない。区間費用はゼロ。推力上限は上下限制約 ｜ expansion.jl 83–88行 ｜ results/terms.csv</div>

---

###### 05　/　条件と座標の切り分け

# 終端だけを変えると1例、状態も変えると4例が通った

同じ初期軌道、ε = 0.01、最大100判定。数値は初段の判定回数、× は共通基準を満たさない試行。

| 状態 | 推力の方向 | 終端条件 | 1 | 2 | 3 | 4 |
|---|---|---|---:|---:|---:|---:|
| 慣性系7状態 | 慣性系 | 元の式 (21) | × | × | × | × |
| 慣性系7状態 | 慣性系 | 長半径だけ正規化 | × | × | × | × |
| 慣性系7状態 | 慣性系 | 符号付き3条件 | 92 | × | × | × |
| 慣性系7状態 | 局所系 | 符号付き3条件 | 100 | × | × | × |
| **軌道要素4状態** | **局所系** | **符号付き3条件** | **21** | **20** | **20** | **27** |

> 目標が回転に依存しないため、各区間で回転した代表状態を使える。位置指定の会合には適用できない。

<div class="refs">共通基準は初段の停止条件、重みを外した軌道誤差 ≤ 2×10⁻⁸、質量重みで戻した停留性等 ≤ 10⁻⁷ ｜ comparison.csv</div>

---

###### 06　/　重みと信頼領域の感度　　4例 × 21設定

# 質量の重みを10倍にすると、初段で全例が未収束

基準は重み・初期ペナルティ・各増分の尺度をすべて1。1項だけを変えた初段の通過数を示す。

| 変更した項目 | 0.1倍 | 基準 | 10倍 |
|---|---:|---:|---:|
| 長半径の重み | 0 / 4 | 4 / 4 | 3 / 4 |
| 離心率2成分の重み | 0 / 4 | 4 / 4 | 3 / 4 |
| 消費質量の重み | 3 / 4 | 4 / 4 | 0 / 4 |
| 初期ペナルティ σ | 1 / 4 | 4 / 4 | 4 / 4 |
| 推力率の増分尺度 | 3 / 4 | 4 / 4 | 4 / 4 |
| 方向角の増分尺度 | 4 / 4 | 4 / 4 | 3 / 4 |
| 乗数の増分尺度 | 3 / 4 | 4 / 4 | 3 / 4 |

> $W$ は残差に掛かり、罰則には二乗で効く。増分尺度は信頼領域で許す変化量を調整する。

<div class="refs">初段の比較。最終段の成功率を表す値ではない ｜ compare.jl 35行以降 ｜ results/comparison.csv</div>

---

###### 07　/　平滑化の外し方

# 平滑化を段階的に外すと、長い3例も収束した

初期推力率は円軌道間の速度差から概算。順に 0.341、0.244、0.342、0.608 で接線方向に噴射。

$$
\frac{m_{k+1}}{m_k}=\exp\left(-\frac{T_{\max}\,\Delta t}{m_k g_0 I_{\rm sp}}\sqrt{\tau_k^2+\varepsilon}\right)
$$

| 手順 | ケース1 | ケース2 | ケース3 | ケース4 |
|---|---:|---:|---:|---:|
| 最初から ε = 0 | 収束 | 未収束 | 未収束 | 未収束 |
| 0.01 から直ちに 0 | 未収束 | 未収束 | 未収束 | 未収束 |
| 0.01 から毎回 0.7倍、最後に 0 | **収束** | **収束** | **収束** | **収束** |
| 段階的に下げたときの全判定回数 | 593 | 1,063 | 1,148 | 1,114 |

> 44の中間段のうち未収束は順に 0、14、20、5 段。有限の返却点を次の初期値として引き継いだ。

<div class="refs">式の物理量は SI 単位。初期半径 0.01、上限 0.1、σ 初期値 1 ｜ solve.jl 24行以降 ｜ direct.csv、jump.csv、path.csv</div>

---

###### 08　/　独立した最適性チェック

# 惰行時の噴射と、噴射中の微小変化を別々に調べた

惰行中の最小片側微分は正。推力上限と終端等式に沿う方向でも負の曲率は検出されなかった。

| ケース | 惰行区間数 | 最小片側微分 | 接空間の次元 | 最小固有値 | 中心差分 |
|---|---:|---:|---:|---:|---:|
| 1 | 24 / 40 | 1.15×10⁻⁴ | 33 | 3.7367×10⁻⁴ | 3.7367×10⁻⁴ |
| 2 | 58 / 80 | 2.41×10⁻⁵ | 45 | 1.6677×10⁻⁴ | 1.6677×10⁻⁴ |
| 3 | 104 / 160 | 3.15×10⁻⁶ | 113 | 4.9355×10⁻⁵ | 4.9355×10⁻⁵ |
| 4 | 117 / 300 | 5.05×10⁻⁷ | 366 | 5.9994×10⁻⁵ | 5.9995×10⁻⁵ |

惰行中の角度は推力を変えないため、HDDP が報告する最小縮約固有値は全例ゼロ。

> **独立検算は局所的な結果。** 大域最適性や論文と同じ惰行パターンは保証しない。

<div class="refs">3次元推力の随伴計算は replay.jl 51行以降。接空間の検算は curvature.jl ｜ results/solutions.csv、case*-slopes.csv</div>

---

###### 09　/　推力履歴　　ケース1　｜　1,165.65 日・40 区間

# 上限 200 mN で 24 区間を惰行した

太陽中心慣性系の区間等価推力。灰色は惰行。下段だけ単位は μN。終端質量は論文比 +0.251 kg。

![w:937](assets/case1.svg)

> 平滑化なしで開始した試行に比べ、段階的に外した解の終端質量が約1.00 kg 大きい。

<div class="refs">連続する惰行を1回と数える。今回 4 回、Part 2 表4 は 4 回 ｜ results/case1.csv、case1-policy.toml</div>

---

###### 10　/　推力履歴　　ケース2　｜　2,325.30 日・80 区間

# 上限 140 mN で 58 区間を惰行した

太陽中心慣性系の区間等価推力。灰色は惰行。下段だけ単位は μN。終端質量は論文比 +0.428 kg。

![w:937](assets/case2.svg)

> 惰行は5回。論文の7回と異なるため、同じ局所解を再現したとは言えない。

<div class="refs">連続する惰行を1回と数える。今回 5 回、Part 2 表4 は 7 回 ｜ results/case2.csv、case2-policy.toml</div>

---

###### 11　/　推力履歴　　ケース3　｜　4,650.60 日・160 区間

# 上限 50 mN で 104 区間を惰行した

太陽中心慣性系の区間等価推力。灰色は惰行。下段だけ単位は μN。終端質量は論文比 −0.073 kg。

![w:937](assets/case3.svg)

> 平滑化途中の20段が未収束。最終段は39回の判定で一次条件を満たした。

<div class="refs">連続する惰行を1回と数える。今回 9 回、Part 2 表4 は 10 回 ｜ results/case3.csv、case3-policy.toml</div>

---

###### 12　/　推力履歴　　ケース4　｜　8,719.88 日・300 区間

# 上限 15 mN で 117 区間を惰行した

太陽中心慣性系の区間等価推力。灰色は惰行。下段だけ単位は μN。終端質量は論文比 +0.038 kg。

![w:937](assets/case4.svg)

> 元の上限15 mNで、15回の惰行を含む解に到達。長半径誤差は −0.42 m。

<div class="refs">連続する惰行を1回と数える。今回 15 回、Part 2 表4 は 15 回 ｜ results/case4.csv、case4-policy.toml</div>
