---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの収束判定とマスリーク
style: |
  .pair {display:grid;grid-template-columns:1fr 1fr;gap:20px;margin:12px 0 5px}
  .pair p {font-size:22px;margin:0 0 12px}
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

###### 01　/　HDDP 数値検証　　Part 2 §5 ・ MSJL

# 地球から火星へ、ゼロ推力から 598.641559 kg に到達

既存解を流用せず、探索中だけ質量消費を平滑化した。最後は全40区間を再最適化した。

| 348.79 日、上限 0.5 N | 終端残差 $f$ | 終端質量 | 判定 |
|---|---:|---:|---|
| 元の変数と設定 | $5.26\times10^{-2}$ | 783.161 kg | 未収束 |
| 判定を緩め、初期半径を10倍に拡大 | $5.21\times10^{-2}$ | 779.619 kg | 未収束 |
| 推力3成分で平滑化を段階的に縮小 | $4.92\times10^{-15}$ | 598.641541 kg | 平滑化あり |
| **元の質量則で仕上げ** | **$1.05\times10^{-10}$** | **598.641559 kg** | **一次条件を満たす** |

論文の表2は 598.66 kg。今回の終端質量は表の表示値より 18.44 g 小さい。

> 設定だけを緩めた試行は未収束。制御の表現と初期ペナルティも変更した効果を含む。

<div class="refs">Lantoine & Russell, Part 2, §5 ・ direct.csv ・ cartesian.csv ・ physical.csv　　残差は無次元の2ノルム</div>

---

###### 02　/　設定の切り分け

# 平滑化した解を初期値に使い、最後に判定を厳しくする

$q=F/F_{\max}$ と置き、質量計算だけで $\|q\|$ を $\sqrt{q^\mathsf{T}q+\varepsilon}$ に置き換えた。

| 段階 | $\varepsilon$ | 初期半径 | 予測減少量 | 主実行可能性 | KKT 残差 | 判定回数 |
|---|---:|---:|---:|---:|---:|---:|
| 探索、8段階 | $10^{-4}$ → $10^{-14}$ | 0.10 → 0.05 | $10^{-5}$ | $10^{-4}$ | $10^{-3}$ | 312 |
| 精度を上げる | $10^{-14}$ | 0.05 | $10^{-11}$ | $10^{-10}$ | $10^{-7}$ | 346 |
| 推力率と方向に戻す | 0 | 0.05 | $10^{-11}$ | $10^{-10}$ | $10^{-7}$ | 20 |

初期ペナルティ $\sigma_0$ は 0.001 から 100 に上げた。0.001、1、10 では初段で未収束。

最後の 20 回を含め、全体で **678 回判定、354 回採択** した。

> 最初の緩い判定を通った時点では、リークなしで再伝播すると残差が $1.14\times10^{-4}$ 残った。

<div class="refs">examples/part2/relaxation/orbits.jl ・ cartesian.csv　　各しきい値は無次元、採択幅は 0.5</div>

---

###### 03　/　地球・火星　　最終解の推力履歴

# 40区間を自由にすると、18区間で推力がゼロになった

灰色は計算で得た惰行区間。各区間の始点に与えた力積を区間長で割り、等価推力に換算した。

![w:980](assets/mars.svg)

> 推力3成分から再伝播した終端誤差は、位置 5.85 m、速度 $8.73\times10^{-6}$ m/s。

<div class="refs">mars-free.csv ・ physical.csv　　区間長 8.71975 日、総速度増分 10.063432 km/s</div>

---

###### 04　/　ゼロ推力の検算

# 惰行中にどの方向へ噴射しても、一次の改善は見られない

推力率の微小増分に対する最小の傾きは $\min_{\|d\|=1}(b+g^\mathsf{T}d)=b-\|g\|$。18区間すべてで正だった。

![w:1030](assets/coasts.svg)

> ゼロ推力では方向を変えても軌道が変わらず、全自由解の最小曲率は 0。二次十分条件は未確認。

<div class="refs">check_coasts.jl ・ coasts.csv　　b は推力率、g は推力3成分に関する偏微分。片側差分との最大差は 2.53 × 10⁻¹⁰</div>

---

###### 05　/　MSJL　　1時間のランデブー、3変数推力

# 平滑化を強めると判定回数が減り、質量消費が増えた

初期半径を 0.1 から 0.3、採択幅を 0.1 から 0.5 に広げ、最適性と実行可能性の判定を緩めた。

![w:1040](assets/msjl.svg)

> 基準の $10^{-7}$ で 41 回・4.14 g。緩和した $10^{-6}$ で 4 回・16.24 g。消費量の差は再伝播で測った。

<div class="refs">msjl.csv　　青は元の判定と半径、橙は緩和後。右図は同じ実推力から得たリークなしの質量との差</div>

---

###### 06　/　MSJL　　1時間のランデブー、4変数推力

# リークなしでは初期半径 0.4 で 29 回、0.5 で未収束

推力率と方向3成分を使い、マスリークは常にゼロ。採択幅 0.5 のまま、初期半径の影響を比較した。

| 初期半径 | 判定 | 判定回数 | 採択回数 | 終端位置誤差 | 結果 |
|---:|---|---:|---:|---:|---|
| 0.20 | 基準 | 44 | 30 | 0.0453 mm | 収束 |
| 0.20 | 緩和 | 36 | 26 | 1.13 mm | 収束 |
| 0.25 | 緩和 | 33 | 23 | 3.91 mm | 収束 |
| 0.30 | 緩和 | 62 | 50 | 26.39 m | 内部反復上限 |
| **0.40** | **緩和** | **29** | **21** | **1.69 mm** | **収束** |
| 0.50 | 緩和 | 150 | 101 | 17.99 m | 反復上限 |

> 半径と収束性は単調に対応しない。0.4 はこの初期推定での候補とし、既定値は維持した。

<div class="refs">msjl.csv　　最適性の許容値を 10⁻¹⁰ → 10⁻⁸、実行可能性を 10⁻¹² → 10⁻⁹ に変更</div>

---

###### 07　/　多周回　　Part 2 §6、表4

# 多周回は平滑化を外すと、終端誤差が再び大きくなる

各ケースを直交推力ゼロから開始。表は同じ設定 $\varepsilon=0.01$、初期半径 0.03 での比較。

| ケース | 区間数 | 推力上限 | 平滑化した残差 | リークなしの残差 | 平滑化時の停止理由 |
|---:|---:|---:|---:|---:|---|
| 1 | 40 | 0.20 N | $9.79\times10^{-5}$ | $3.19\times10^{-2}$ | 緩い条件を満たす |
| 2 | 80 | 0.14 N | 0.0124 | 0.0750 | 反復上限 |
| 3 | 160 | 0.05 N | 1.4212 | 1.4212 | シフト上限 |
| 4 | 300 | 0.015 N | 1.2723 | 1.2744 | 反復上限 |

ケース1の終端質量は平滑化時 637.875 kg、再伝播で 655.076 kg。差は 17.20 kg。

> 制御を変えずにリークだけを外すと、ケース1の残差は約326倍。平滑化した解には再検証が必要。

<div class="refs">cartesian.csv ・ strong　　制約は長半径のずれと離心率の二乗。判定回数の上限は 500 回</div>

---

###### 08　/　多周回　　ケース1、1,165.65 日

# リークなしで再判定すると、長半径のずれは 207 km 残る

長半径の目標は 1.95 AU。制約に使う $e^2$ が小さくても、離心率 $e$ にはその平方根の誤差が残る。

| 同じ初期推定からの段階 | リークなしの $f$ | 長半径のずれ | 離心率 | 終端質量 |
|---|---:|---:|---:|---:|
| 強い平滑化の直後 | 0.0319 | −3,188,734 km | 0.00704 | 655.076 kg |
| 平滑化を縮小後、リークなしで判定 | $9.60\times10^{-5}$ | −6,159 km | 0.00858 | 655.476 kg |
| 追加計算後、リークなしで判定 | $2.32\times10^{-6}$ | −207 km | 0.00103 | 655.433 kg |

最後の行は、緩い条件で2回判定し、採択は0回。KKT 残差は $2.48\times10^{-3}$。許容値を $10^{-4}$ に厳しくした試行では、信頼領域が下限に達した。

> 多周回4例のうち、緩い判定を通ったのはケース1のみ。厳しい条件での再現は4例とも未達。

<div class="refs">multirev.csv ・ Lantoine & Russell, Part 2, 表4　　ケース1の論文値は 655.65 kg</div>

---

###### 09　/　MSJL　　元の許容値で再判定

# 3変数の二段階計算は 21 回で収束、4変数は未収束

緩和解から推力と乗数を引き継ぎ、元の設定で再開した。位置誤差はリークを外して再伝播した値。

| 推力 | 初期推定と条件 | 判定回数 | 位置誤差 | 最終判定 |
|---|---|---:|---:|---|
| 3変数 | 元の設定 | 41 | 44.12 m | 収束 |
| 3変数 | 緩和 → 元の設定 | **4 + 17** | **0.0986 mm** | **収束** |
| 4変数 | 元の設定 | **44** | **0.0453 mm** | **収束** |
| 4変数 | 緩和 → 元の設定 | 29 + 103 | 0.211 mm | 半径下限 |
| 4変数 | 緩和 → 半径 0.4 で厳格判定 | 29 + 97 | 0.390 mm | 半径下限 |

3変数はリークなしでの消費量が基準より 0.786 g 増えた。4変数は、厳格判定で初期半径 0.2 を使い、元の初期推定から解いた場合に収束した。

> 3変数は初期推定づくりに緩和を使える。4変数は必要な終端精度に合わせて初期半径を選ぶ。

<div class="refs">msjl-recheck.csv　　3変数では dm_eps を 10⁻⁶ から 10⁻⁷ に戻し、4変数では 0 のまま維持</div>

---

###### 10　/　推力履歴　　多周回ケース1

# ケース1の候補では推力上限 0.2 N に複数回達する

追加計算後にリークを外し、緩い判定を通った候補を示す。各区間は約 29.14 日。

![w:980](assets/rev1-recheck.svg)

> この候補の終端質量は 655.433 kg。厳格な判定では未収束のため、最適推力履歴とは断定できない。

<div class="refs">rev1-recheck-thrust.csv ・ rev1-recheck-policy.toml　　等価推力を慣性系の3成分で表示</div>

---

###### 11　/　推力履歴　　MSJL、1時間のランデブー

# 3変数の仕上げ後と4変数の基準解は、ほぼ同じ推力を使う

各区間は30分。両図の横軸と縦軸をそろえ、推力を mN で表示した。

<div class="pair">
<div>

**3変数　緩和後に元設定で再計算**

![w:552](assets/msjl3-original.svg)

</div>
<div>

**4変数　元設定で計算**

![w:552](assets/msjl4-baseline.svg)

</div>
</div>

リークなしで再伝播した終端質量は両方とも 999.997219 kg。位置誤差は左が 0.0986 mm、右が 0.0453 mm だった。

> 3変数の質量モデルには平滑化に伴う 3.813 g の追加消費が残る。実推力と質量収支を分けて比較した。

<div class="refs">msjl3-original-thrust.csv ・ msjl4-baseline-thrust.csv ・ msjl-recheck.csv</div>
