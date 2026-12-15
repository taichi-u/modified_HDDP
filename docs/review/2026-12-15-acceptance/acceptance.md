---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの採択規則と信頼領域
style: |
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

###### 01　/　多周回4例　　方向を3成分で与えた直接計算

# 前回と同じ条件では、上限超過による棄却は0回

推力率と方向3成分を使い、前回と同じ $\epsilon_2=0.5$ で両側判定を再実行した。

| ケース | 判定回数 | 採択 | 下限未満で棄却 | 上限超過で棄却 | 比の最大値 |
|:--|--:|--:|--:|--:|--:|
| 1 | 245 | 192 | 53 | 0 | 1.0203 |
| 2 | 300 | 214 | 86 | 0 | 1.0254 |
| 3 | 214 | 173 | 41 | 0 | 1.0263 |
| 4 | 300 | 275 | 25 | 0 | 1.2127 |
| **合計** | **1,059** | **854** | **205** | **0** | **1.2127** |

採択範囲は $0.5\le\rho\le1.5$。上限側の棄却で改善を逃したという仮説は、この4例には当てはまらない。

> 同じ初期推定で片側判定に変えても0/4。最初の差は採択後の信頼領域半径に現れた。

<div class="refs">Lantoine &amp; Russell, Part 2, §6・表4の4例　　results/summary.csv と iterations.csv　　全段でマスリークと補助費用はゼロ。</div>

---

###### 02　/　三つの採択規則　　信頼領域半径の更新

# 比が1を上回ると、採否と半径の両方が変わり得る

$\rho=(J_{\rm new}-\bar J)/ER$ は符号付きの実変化と予測変化の比。ここでは $\epsilon_1=0.01,\ \epsilon_2=0.1$。

| 比 $\rho$ | 両側判定 | 両側判定＋Filter | 片側判定 |
|--:|:--|:--|:--|
| 0.50 | 棄却・縮小 | 棄却・縮小 | 棄却・縮小 |
| 0.95 | 採択・維持 | Filter で判定 | 採択・維持 |
| 1.00 | 採択・拡大 | 採択・拡大 | 採択・拡大 |
| 1.05 | 採択・維持 | Filter で判定 | 採択・拡大 |
| 1.10 | 採択・維持 | Filter で判定 | 採択・拡大 |
| 1.20 | 棄却・縮小 | 棄却・縮小 | 採択・拡大 |

Filter は各既存点より費用 $h$ か残差 $f$ が小さければ採択・維持し、他は棄却・縮小する。

> どの規則も拡大は1.25倍、縮小は0.75倍。内側の境界を含め、上下限は数値で直接比較する。

<div class="refs">Part 1 式 (55)–(56) と Step 5　　Part 2 §3.4 式 (13)　　Ozaki 版 d4c3f39 の298–306行　　src/acceptance.jl 78–103行</div>

---

###### 03　/　最初に異なる反復　　ケース1・方向3成分・外側の幅0.5

# 第4回は両方とも採択し、片側判定だけが半径を広げた

同じ試行の $\rho=1.0144$ に対し、次の半径は両側で0.01953、片側で0.02441になった。

![w:959](assets/radius.svg)

> 第5回以降は異なる試行点を評価している。後続の比の差には、それまでの半径の違いも影響する。

<div class="refs">results/iterations.csv　　最初の14回を表示。比と半径は無次元。両側判定は 0.99 ≤ ρ ≤ 1.01、片側判定は ρ ≥ 0.99 で拡大。</div>

---

###### 04　/　採択規則の比較　　4例 × 2通りの座標 × 2通りの幅 × 3規則

# 角度と長さで方向を表すと、ケース1が直接収束した

各欄は一次収束したケース数。全48試行に同じ推力上限、飛行時間、初期推定と最終判定基準を使った。

| 推力率以外の3変数 | $\epsilon_2$ | 両側 | 両側＋Filter | 片側 |
|:--|--:|--:|--:|--:|
| 方向の3成分 | 0.5 | 0 / 4 | 0 / 4 | 0 / 4 |
| 方向の3成分 | 0.1 | 0 / 4 | 0 / 4 | 0 / 4 |
| 方向角2つと長さ | 0.5 | 0 / 4 | **1 / 4** | **1 / 4** |
| 方向角2つと長さ | 0.1 | 0 / 4 | 0 / 4 | **1 / 4** |

角度と長さでも $0\le\lVert d\rVert\le1$ を維持した。収束した3試行はいずれもケース1で、他の3例は未収束。

> 片側判定では53回と85回、Filter 付きでは57回。前回の段階計算では4例とも収束していた。

<div class="refs">examples/part2/acceptance/run.jl　　上限300回、初期半径0.01、最大半径0.1。一次判定は期待改善量・主実行可能性・KKT 残差の3条件。</div>

---

###### 05　/　上限側の棄却　　実変化と予測変化の符号

# 比が大きくても、評価関数が増えた試行がある

再帰版の評価関数 $J$ には費用、乗数項、等式残差の二乗に対するペナルティが入る。

| 両側判定で棄却した試行 | $ER$ | 実変化 $\Delta J$ | $\rho$ |
|:--|--:|--:|--:|
| 方向3成分・例4・幅0.1・第12回 | −1.313×10⁻⁴ | −1.592×10⁻⁴ | **1.213** |
| 角度と長さ・例1・幅0.5・第14回 | +2.420×10⁻⁴ | +6.005×10⁻⁴ | **2.481** |

1行目では予測より大きく減少した。一方、2行目の評価関数は予測以上に増加した。

幅0.5で角度と長さを使った4例では、上限超過による棄却は2回。どちらも予測と実変化が正だった。

> 予測を上回る減少を数える条件は ΔJ < ER < 0。ρ だけでは変化の向きを判定できない。

<div class="refs">results/iterations.csv　　どちらも両側判定の履歴。乗数も一緒に動かすため、拡張目的の増減と終端質量の増減は区別する。</div>

---

###### 06　/　反復上限を300回から1,500回に変更　　方向3成分・片側判定・外側の幅0.5

# 4例とも制約を満たしたが、停留性の基準に届かなかった

全例の最大制約違反は $10^{-12}$ 未満。停留性の残差は $1.28\times10^{-4}$ から $7.91\times10^{-4}$ まで残った。

![w:1015](assets/optimality.svg)

> 671〜926回で最小半径に到達。反復上限を延ばしても、4例ともKKT条件を満たさなかった。

<div class="refs">results/extended-iterations.csv　　縦軸は対数目盛。初めの300回は元の計算と一致。最小半径は 10⁻¹²、KKT 許容値は 10⁻⁷。</div>

---

###### 07　/　ケース1の解の比較　　終端質量の最大化

# 直接計算で得た解は、前回の段階計算より燃料を使った

全試行で地球出発時の質量は1,000 kg、比推力は2,000 s、目標は長半径1.95 auの円軌道。

| 計算方法 | 判定回数 | 終端質量 | 前回との差 | KKT 残差 |
|:--|--:|--:|--:|--:|
| 前回の段階計算・両側 | 565 | 655.901 kg | 基準 | 2.49×10⁻¹¹ |
| 直接・両側＋Filter・幅0.5 | 57 | 655.285 kg | −0.616 kg | 1.29×10⁻¹⁰ |
| 直接・片側・幅0.5 | 53 | 655.055 kg | −0.846 kg | 2.17×10⁻¹⁰ |
| 直接・片側・幅0.1 | 85 | 655.055 kg | −0.846 kg | 9.70×10⁻¹¹ |

3試行とも方向3成分で再評価して一次条件を満たし、慣性系の再伝播と活動制約面の曲率検査にも通った。

> 反復数を抑えたいときはケース1で直接計算も候補になる。4例共通の基準解には段階計算を残す。

<div class="refs">results 内の各 solutions.csv と前回の four-control/results　　段階計算の回数は準備段を含む。異なる局所解の比較であり、大域最適性は未確認。</div>

---

###### 08　/　Julia・MSJL 共通の設定　　実行前に指定

# 両側判定を既定にし、従来の片側判定も選べる

HDDP 補足 TOML の設定例。既存の `[solver.trust_region]` を使う場合は同じ表にまとめる。

```toml
[trust_region]
acceptance_rule = "symmetric"
epsilon_1 = 0.01
epsilon_2 = 0.1
kappa = 0.25
```

| 設定値 | 採択規則 | MSJL・3変数の判定回数 | MSJL・4変数の判定回数 |
|:--|:--|--:|--:|
| `symmetric` | Part 1 | 42 | 44 |
| `symmetric_filter` | Part 2 §3.4 | 42 | 44 |
| `one_sided` | Ozaki 版 | 41 | 65 |

> 変更前の実行を再現する設定は3変数で one_sided、4変数で symmetric。6試行とも収束した。

<div class="refs">MSJL の既存2例では各例の幅を維持し、3変数で0.1、4変数で0.5。設定例の幅は0.1。　test/acceptance.jl</div>
