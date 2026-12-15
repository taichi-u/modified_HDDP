---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPで推力上限を上げた効果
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

###### 01　/　HDDP　　地球・火星のランデブー

# 上限を 1.0 N にすると、終端質量が 33.66 kg 増えた

飛行時間 348.79 日、40区間、初期質量 1,000 kg。各行をゼロ推力から開始し、最後はリークを外した。

| 推力上限 | 終端質量 | 終端位置誤差 | 惰行区間 | 最終判定 |
|---:|---:|---:|---:|---|
| 0.500 N | 598.641559 kg | 5.852 m | 18 | 収束 |
| 0.550 N | 606.198802 kg | 4.476 m | 19 | 収束 |
| 0.625 N | 614.564882 kg | 3.786 m | 23 | 収束 |
| 0.750 N | — | 4,767 km | — | 未収束 |
| **1.000 N** | **632.306006 kg** | **0.354 m** | **28** | **収束** |

1.0 N の平滑化段階は上限違反を残して停止した。初期推力を上限内に戻し、元の質量則で25回判定、18回更新して一次条件を満たした。

> 33.66 kg の差は推進系の上限を変えた場合の結果。元の 0.5 N に戻すとこの差は消えた。

<div class="refs">Lantoine & Russell, Part 2, §5 ・ mars-ramp.csv ・ mars-check.csv　　全区間可変、二次十分条件は未確認</div>

---

###### 02　/　地球・火星　　基準の上限 0.5 N

# 基準解では 40 区間中 19 区間が上限に達した

灰色は計算後の惰行区間。推力は区間先頭の力積を区間長で割った等価推力で、次ページと同じ目盛り。

![w:980](assets/mars-100.svg)

> 18区間で推力ゼロ、3区間で中間推力。総速度増分は 10.0634 km/s。

<div class="refs">mars-100.csv ・ mars-100-policy.toml　　終端質量 598.641559 kg</div>

---

###### 03　/　地球・火星　　上限 1.0 N

# 推力を使う区間は 22 から 12 に減った

全区間に同じ上限を設定。推力ゼロの区間も最適化の対象とし、解から各区間の推力を取り出した。

![w:980](assets/mars-200.svg)

> 総速度増分は 8.9904 km/s。惰行28区間で、どの方向にも推力を増やす一次の改善は見られなかった。

<div class="refs">mars-200.csv ・ mars-200-slopes.csv　　最小の片側微分は 3.40 × 10⁻⁵、KKT 残差は 2.77 × 10⁻¹⁰</div>

---

###### 04　/　地球・火星　　上限を一度上げてから戻す

# 0.75 N は 1.0 N の解を引き継ぐと収束した

ゼロ推力と 0.625 N の解からは未収束。1.0 N の解からは終端質量 623.287524 kg を得た。

![w:980](assets/mars-200-to150.svg)

> リークなしの最終計算で 34 回判定し、18 回更新。終端位置誤差は 2.91 m、KKT 残差は $7.86\times10^{-9}$。

<div class="refs">mars-200-to150.csv ・ mars-check.csv　　平滑化の最終段階は上限違反で停止。実行可能な初期推力から再計算した</div>

---

###### 05　/　地球・火星　　元の上限に戻して確認

# 0.5 N に戻すと全例が 598.641559 kg に収束した

高い上限での平滑化終点から分岐し、推力と乗数を引き継いで 0.5 N で再計算した。

| 最初の上限 | 高い上限での探索 | 0.5 N での探索・仕上げ | 合計判定 | 最終位置誤差 |
|---:|---:|---:|---:|---:|
| 0.500 N | — | 658 + 20 | **678** | 5.85 m |
| 0.550 N | 727 | 557 + 20 | 1,304 | 5.30 m |
| 0.625 N | 863 | 543 + 24 | 1,430 | 3.40 m |
| 0.750 N | 112 | 583 + 22 | 717 | 2.43 m |
| 1.000 N | 1,269 | 586 + 20 | 1,875 | 8.04 m |

0.75 N と 1.0 N の探索は途中停止。停止点から上限を戻した場合も、0.5 N の問題は収束した。

> 高い上限の解が手元にない場合、この例では最初から 0.5 N で解くのが最少の判定回数だった。

<div class="refs">mars-ramp.csv ・ mars-check.csv　　途中で分岐した高推力側のリークなしの仕上げは合計に含めない</div>

---

###### 06　/　多周回4例　　推力率と方向、リークなし

# 推力上限の効果と、推力を測る単位の効果を分ける

上限だけを変えた場合と、推力率 1 が新しい上限に対応するよう単位も変えた場合を比較した。

![w:1000](assets/directions.svg)

> ケース1は上限だけを2倍にすると残差が 0.619 から 0.952 に増えた。単位も変えると 0.139 に下がった。

<div class="refs">directions.csv　　小さいほど目標に近い。4ケースとも未収束。緑は青の停止点から元の条件に戻した結果</div>

---

###### 07　/　多周回4例　　直交推力、質量平滑化あり

# 直交推力での初期探索は、上限だけを上げても変わらない

元の上限を $T_0$ とし、推力単位を $T_0$ に固定。制約 $\|q\|\le a$ の倍率 $a$ を 1、1.5、2 と変えた。

| ケース | 元の上限 | 基準試行の最大推力 | 元の上限に対する割合 | 3設定共通の再伝播残差 |
|---|---:|---:|---:|---:|
| 1 | 0.200 N | 0.17361 N | 86.8% | 0.03189 |
| 2 | 0.140 N | 0.09400 N | 67.1% | 0.07503 |
| 3 | 0.050 N | 0 N | 0% | 1.42117 |
| 4 | 0.015 N | 0.00374 N | 25.0% | 1.27435 |

ケース3は初回の後退計算で停止した。ケース1では平滑化中に緩い判定を通ったが、リークを外すと残差が約326倍になった。

> 今回の多周回では、元の条件に戻して新たに収束した例はなかった。

<div class="refs">limits.csv ・ warm.csv　　初期探索は ε = 0.01、σ₀ = 1、Δ₀ = 0.03。再伝播は同じ指令で ε = 0</div>
