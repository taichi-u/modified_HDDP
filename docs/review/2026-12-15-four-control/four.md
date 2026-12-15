---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: 4変数推力と最大原理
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

###### 01　/　多周回軌道の燃料最小化　　HDDP・マスリークなし

# 噴射した279区間で、方向ベクトルの長さはすべて1

4例の計580区間を調べると、推力率が中間値をとる区間も16個あった。

| ケース | 推力上限 | 惰行 | 中間推力 | 最大推力 | 終端質量 | KKT 残差 |
|:--|--:|--:|--:|--:|--:|--:|
| 1 | 200 mN | 24 | 4 | 12 | 655.901 kg | 2.49×10⁻¹¹ |
| 2 | 140 mN | 58 | 4 | 18 | 656.096 kg | 4.30×10⁻¹⁰ |
| 3 | 50 mN | 103 | 5 | 52 | 654.560 kg | 9.45×10⁻¹⁰ |
| 4 | 15 mN | 116 | 3 | 181 | 651.491 kg | 1.05×10⁻⁸ |
| **合計** | | **301** | **16** | **263** | | |

噴射時の $\big|\lVert d\rVert-1\big|$ は最大 $1.11\times10^{-16}$。惰行時の質量変化は全区間で厳密にゼロ。

> 初期推定から一度で解くと0例、補助費用を段階的に外すと4例が一次収束した。

<div class="refs">Lantoine &amp; Russell, Part 2, §6・表4 と同じ飛行時間と推力上限　　今回の計算値は results/solutions.csv</div>

---

###### 02　/　連続時間の最大原理　　最小化の符号規約

# 推力率と方向を分けると、何が1になるか分かる

推力は $F=T_{\max}\tau d$、質量流量は $\dot m=-T_{\max}\tau/(g_0 I_{\rm sp})$。方向への追加費用はない。

$$
0\le\tau\le1,\qquad \lVert d\rVert\le1,\qquad
H_u=\tau(b+g^\top d)\ \ge\ \tau(b-\lVert g\rVert).
$$

| 条件 | 方向 $d$ の最適性 | 理由 |
|:--|:--|:--|
| $\tau>0,\ g\ne0$ | $d^*=-g/\lVert g\rVert$ | 内積が最小になる単位ベクトル |
| $\tau=0$ | 単位球の中で任意 | 推力も消費もゼロ |
| $g=0$ | 一次条件では決まらない | 方向を変えても内積はゼロ |

係数 $S=b-\lVert g\rVert$ が正なら惰行、負なら最大推力。ゼロではこの式だけで決まらない。

> 惰行中の d をゼロで表示することはできる。最適性からゼロに決まるわけではない。

<div class="refs">g は無次元推力 τd の係数、b は消費側の係数。切替条件は Liberzon, p.113 参照。　src/dynamics/TwoBodyPropagator.jl 79–103行</div>

---

###### 03　/　離散インパルス近似　　ケース1・40区間

# 中間推力の4区間では、推力率に対する傾きがほぼゼロ

離散随伴で計算した $S=b-\lVert g\rVert$ と推力率を、同じ区間番号で比較する。

![w:1020](assets/switching.svg)

> 第28区間は τ = 0.230219、‖d‖ = 1、S = −1.39×10⁻¹²。上限200 mNに対して46.04 mNを使う。

<div class="refs">results/case1-direction.csv　　区間ごとの速度増分と指数質量則を使用。連続時間の特異弧かどうかは、この図からは判定できない。</div>

---

###### 04　/　初期推定と収束　　全段で RecursiveHDDP を使用

# 方向の座標を変え、推力率の補助費用を段階的に外す

初期値は全区間で接線方向。円軌道間の移行に必要な力積から一定の推力率 $\tau_0$ を概算した。

$$
d=\rho\,(\sin\theta\cos\phi,\ \cos\theta\cos\phi,\ \sin\phi),\qquad
J_w=1-\frac{m_f}{M}+\frac{w}{N}\sum_{k=1}^N(\tau_k-\tau_0)^2.
$$

| 初期化と座標 | 収束数 | 推力率と方向の扱い |
|:--|--:|:--|
| 直交成分で直接計算 | 0 / 4 | $\tau,d_R,d_T,d_N$ を最初から元の目的関数で最適化 |
| 角度と長さで直接計算 | 0 / 4 | $\tau,\theta,\phi,\rho$ を最適化。$0\le\rho\le1$ |
| 角度と長さで段階計算 | **4 / 4** | $w=1,1/2,\ldots$ と下げ、最後に $w=0$ で解く |
| 直交成分で再評価 | 4 / 4 | 同じ解のまま、全例で更新なしに一次条件を満たす |

> 全段でマスリークはゼロ。最終段の目的は終端質量の最大化。方向の長さは全段で最適化した。

<div class="refs">examples/part2/four_control/model.jl　　初期信頼領域半径は予備試験から順に 0.01、0.01、0.003、0.008 を選択。直接計算は全例 0.01。</div>

---

###### 05　/　最適性の独立検算　　局所座標と慣性座標

# 惰行中は、最も有利な向きへの微小噴射を試す

推力率がゼロの点では方向が不定になる。保存した方向だけを使うと、改善できる方向を見落としうる。

$$
q=\tau d,\qquad g=\partial_q\mathcal L,\qquad b=\partial_\tau\mathcal L\big|_q,\qquad
\min_{\lVert d\rVert\le1}\left.\frac{d\mathcal L(\tau d,\tau)}{d\tau}\right|_{0^+}=b-\lVert g\rVert.
$$

| 検査対象 | 確認したこと | 全4例の結果 |
|:--|:--|--:|
| 惰行301区間 | 最小の片側微分も正か | 最小 +1.18×10⁻⁷ |
| 最大推力263区間 | 推力率の傾きは負か | 最大 −1.04×10⁻⁷ |
| 中間推力16区間 | 傾きはゼロに近いか | 絶対値の最大 8.68×10⁻⁹ |
| 噴射279区間 | $d$ と $-g/\lVert g\rVert$ の距離 | 最大 5.63×10⁻⁷ |

> 慣性系で惰行中の片側微分を差分検算した。活動制約を固定した接空間でも全4例の最小曲率は正だった。

<div class="refs">four_control/verify.jl　　scaling/replay.jl・curvature.jl　　表は局所座標での値。一次収束と接空間での検査は大域最適性を保証しない。</div>

---

###### 06　/　多周回ケース1　　太陽中心慣性系の等価推力

# 上限200 mNで4回惰行し、終端質量は655.901 kg

飛行時間は1,165.65日、全40区間。灰色は惰行を示し、連続する惰行区間は1回と数えた。

![w:942](assets/case1.svg)

> 第12・28・34・39区間は中間推力。推力率は順に 0.020、0.230、0.391、0.963 だった。

<div class="refs">results/case1.csv　　上段は推力の大きさ、中段は x 成分と y 成分、下段の z 成分のみ単位は μN。区間先頭のインパルスを等価推力で表示。</div>

---

###### 07　/　多周回ケース2　　太陽中心慣性系の等価推力

# 上限140 mNで6回惰行し、終端質量は656.096 kg

飛行時間は2,325.30日、全80区間。灰色は惰行を示し、連続する惰行区間は1回と数えた。

![w:942](assets/case2.svg)

> 80区間のうち58区間で惰行した。前回の3変数解より終端質量は約18 g大きい。

<div class="refs">results/case2.csv　　上段は推力の大きさ、中段は x 成分と y 成分、下段の z 成分のみ単位は μN。区間先頭のインパルスを等価推力で表示。</div>

---

###### 08　/　多周回ケース3　　太陽中心慣性系の等価推力

# 上限50 mNで11回惰行し、終端質量は654.560 kg

飛行時間は4,650.60日、全160区間。灰色は惰行を示し、連続する惰行区間は1回と数えた。

![w:942](assets/case3.svg)

> 離心率は 8.32×10⁻¹¹、長半径の誤差は +9.69 m。前回の3変数解より終端質量は約117 g小さい。

<div class="refs">results/case3.csv　　上段は推力の大きさ、中段は x 成分と y 成分、下段の z 成分のみ単位は μN。区間先頭のインパルスを等価推力で表示。</div>

---

###### 09　/　多周回ケース4　　太陽中心慣性系の等価推力

# 上限15 mNで17回惰行し、終端質量は651.491 kg

飛行時間は8,719.88日、全300区間。灰色は惰行を示し、連続する惰行区間は1回と数えた。

![w:942](assets/case4.svg)

> 184区間で噴射し、うち181区間が最大推力。前回の3変数解より終端質量は約247 g小さい。

<div class="refs">results/case4.csv　　上段は推力の大きさ、中段は x 成分と y 成分、下段の z 成分のみ単位は μN。区間先頭のインパルスを等価推力で表示。</div>
