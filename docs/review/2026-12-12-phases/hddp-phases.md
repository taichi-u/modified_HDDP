---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: 低推力軌道の接続と検証
description: 状態差と収束判定の修正、質量・時間を含む多点シューティング、MSJL形式での再計算とメモリ計測
style: |
  section:not(.cover){display:block!important; align-content:start!important; padding-top:39px!important}
  section:not(.cover) h6{margin:0 0 6px!important}
  section:not(.cover) h1{margin:0 0 9px!important}
  section:not(.cover) h1+p{margin:0 0 21px!important}
  section:not(.cover) .pair{min-height:365px;align-items:center}
  section.overview th,section.overview td{padding:8px 14px!important}
  section.overview th:first-child,section.overview td:nth-child(2){white-space:nowrap}
  section:not(.cover) blockquote{bottom:71px;font-size:22px}
  section:not(.cover) blockquote p{margin:0!important}
  section:not(.cover) .refs{font-size:16px}
  section.compact .pair p{font-size:22px}
  section.compact h1+p{font-size:23px}
  section.compact .pair table{font-size:21px}
  section.compact .pair td,section.compact .pair th{padding:10px 10px}
  section.compact pre{font-size:20px}
  section:not(.cover) .refs a{white-space:nowrap}
  section:not(.cover) .pair>div>p:has(img){margin:0!important}
  section:not(.cover) .pair>div>*:first-child{margin-top:0!important}
  section:not(.cover) .pair>div>*:last-child{margin-bottom:0!important}
  section:not(.cover) .pair>div p{line-height:1.45}
  section {background:#fff; color:#17334b; font-family:'Yu Gothic','Meiryo',sans-serif; font-weight:500; font-size:24px; line-height:1.49; padding:40px 62px 60px; justify-content:flex-start; letter-spacing:0; }
  h1,h2,h3,h6,p,ul,pre,table,blockquote{margin:0}
  h6{font-size:19px;color:#006f70;font-weight:700;letter-spacing:.035em;margin:0 0 7px}
  h1{font-size:40px;letter-spacing:-.025em;color:#102e4a;line-height:1.32;margin:0 0 11px;font-weight:700}
  h1+p{font-size:24px;color:#36546b;line-height:1.44;margin:0 0 22px}
  h2{font-size:25px;color:#153550;font-weight:700;line-height:1.45;margin:0 0 8px}
  strong{color:#006e6b;font-weight:700}
  em{font-style:normal;font-weight:700;color:#b53828}
  .pair{display:grid;grid-template-columns:minmax(0,1.1fr) minmax(0,1fr);column-gap:50px;align-items:center;min-height:334px}
  .pair>div{min-width:0}
  .pair p{margin:9px 0 13px}
  .pair p:last-child{margin-bottom:0}
  .pair p:first-child{margin-top:0}
  .pair img{display:block;width:100%;height:351px;object-fit:contain}
  .pair p:has(img){margin:0}
  .pair h2:not(:first-child){margin-top:20px}
  pre{white-space:pre-wrap;overflow:visible;font-size:21px;line-height:1.45;border:0;border-radius:0;background:#eef4f7;color:#143b53;padding:15px 17px;margin:12px 0 19px}
  code{font-size:.89em;background:#eef4f7;color:#19425b;padding:.05em .19em;font-family:Consolas,'Yu Gothic',sans-serif}
  pre code{font-size:1em;background:transparent;padding:0;white-space:pre-wrap}
  mjx-container[display="true"]{font-size:102%!important;margin:15px 0!important}
  table{width:100%;display:table;font-size:23px;margin:7px 0 12px;border-collapse:collapse;line-height:1.45}
  tr, tr:nth-child(2n){background:#fff;border:0}
  table th,table td{padding:12px 14px;border:0;border-bottom:1px solid #d6e0e6;text-align:left}
  th{background:#14344e;color:white;font-size:21px;font-weight:700}
  table td:first-child{font-weight:700}
  .pair table{font-size:22px}
  .pair th{font-size:20px}
  .pair td,.pair th{padding:13px 12px}
  blockquote{position:absolute;bottom:74px;left:62px;right:62px;padding:14px 0 0;border:0;border-top:2px solid #b9d3d6;font-size:23px;line-height:1.4;color:#17334b}
  blockquote p{margin:0}
  .refs{position:absolute;bottom:24px;left:62px;right:100px;line-height:1.4;font-size:15px;letter-spacing:0;color:#4c6576}
  a{color:#1d6474;text-decoration:underline;text-underline-offset:3px}
  section::after{right:47px;bottom:23px;font-size:16px;color:#456073;font-weight:600}
  section.cover{background:#102e4a;color:#f0f8f9;justify-content:center;padding:65px 86px}
  section.cover h1{font-size:55px;line-height:1.27;color:white;letter-spacing:-.025em;margin:0 0 22px}
  section.cover h6{font-size:27px;color:#8edbd5;margin:0 0 24px}
  section.cover h1+p{font-size:30px;line-height:1.55;color:#e5f3f6;margin:0 0 68px}
  section.cover em{font-size:21px;font-weight:500;font-style:italic;color:#a8c9d6}
  section.overview td,.overview th{padding:10px 15px}
  section.overview table{font-size:22px}
  section.wider .pair{grid-template-columns:minmax(0,1.35fr) minmax(0,1fr);column-gap:36px}
  section.even .pair{grid-template-columns:minmax(0,1fr) minmax(0,1fr)}
  section.codewide pre{font-size:18px}
  section.onlytable table{margin-top:18px}
  section.onlytable td{padding:12px 16px}
  section.onlytable th{padding:13px 16px}
  section.onlytable table+p{font-size:22px;color:#36546b;margin-top:20px}
  section:not(.cover).chart > p:has(img){margin:0!important;text-align:center}
  section.chart > p > img{display:block;object-fit:contain;width:1122px;height:393px;margin:0 auto}
  section.chart.mag > p > img{height:202px}
  section.chart.mag table{margin:13px 0 0;font-size:21px}
  section.chart.mag td, section.chart.mag th{padding:6px 12px}
  section:not(.cover).chart h1+p{margin-bottom:14px!important}
  section.orbit .pair{grid-template-columns:435px minmax(0,1fr);column-gap:42px}
  section.orbit .pair img{height:388px}
  section:not(.cover).orbit h1+p{margin-bottom:7px!important}
  section.split .pair{grid-template-columns:720px minmax(0,1fr);column-gap:35px}
  section.split .pair img{height:390px}
  section.split .pair p{font-size:22px}
  section.split .pair h2{font-size:24px}
  section.pairplots .pair{grid-template-columns:minmax(0,1fr) minmax(0,1fr);column-gap:24px}
  section.pairplots .pair img{height:306px}
  section.pairplots .pair h2{text-align:center;font-size:23px}
  section.pairplots .pair p{margin:8px 0;text-align:center;font-size:20px}
  section:not(.cover).pairplots h1+p{margin-bottom:7px!important}
  section.pairplots .pair h2+p{margin-top:5px}
  section.verif table{font-size:21px}
  section.verif td,section.verif th{padding:9px 13px}
  section.verif td:first-child, section.verif th:first-child{white-space:nowrap}
  section.verif table+p{font-size:21px;color:#36546b;margin-top:15px}
  section:not(.cover) .refs{font-size:16px}
  section .pair mjx-container[display="true"]{font-size:101%!important}
  section.tight .pair mjx-container[display="true"]{font-size:92%!important}
  section ul{padding-left:1.15em}
  section li{margin:10px 0}
  section.kicker h6{font-size:24px}
  section:not(.cover).kicker h1+p{margin-bottom:2px!important}
  section.kicker .pair{grid-template-columns:minmax(0,1fr) 725px;column-gap:30px}
  section.kicker .pair img{height:401px}
  section.kicker .pair table{font-size:21px}
  section.kicker .pair th, section.kicker .pair td{padding:12px 9px}
  section.cover h1{font-size:53px}
  section.cover h1+p{font-size:28px}
  section.subfigure .pair{grid-template-columns:655px minmax(0,1fr);column-gap:34px}
  section.subfigure .pair img{height:363px}
  section.subfigure .pair p{font-size:22px}
  section.subfigure .pair table{font-size:20px}
  section.subfigure .pair td,section.subfigure .pair th{padding:10px 9px}
  section.subfigure .pair h2{font-size:24px}
  section.kicker .pair td,section.kicker .pair th{padding:10px 9px}
  section.tight .pair table{font-size:20px}
  section.tight .pair td,section.tight .pair th{padding:9px 9px}
  section.compact .pair pre{font-size:20px;line-height:1.4}
  section.widecode .pair{grid-template-columns:minmax(0,1fr) 600px;column-gap:32px}
  section.flow .timeline{display:flex;align-items:center;justify-content:space-between;margin:25px 10px 18px}
  section.flow .timeline div{text-align:center;font-size:20px;line-height:1.5;color:#395b70}
  section.flow .timeline b{color:#123552;font-size:25px}
  section.flow .leg{width:30%;position:relative}
  section.flow .leg b{font-size:23px;display:block;padding-bottom:9px;border-bottom:3px solid #057471;margin:0 0 7px;color:#006f70}
  section.flow .leg span{display:block;font-size:19px}
  section.flow .leg b:after{content:"";position:absolute;right:-3px;top:34px;border-style:solid;border-width:10px 0 10px 20px;border-color:transparent transparent transparent #057471}
  section.flow .leg.rev b{border-color:#a13f23;color:#a13f23}
  section.flow .leg.rev b:after{right:auto;left:-3px;border-width:10px 20px 10px 0;border-color:transparent #a13f23 transparent transparent}
  section.flow table{margin-top:23px;font-size:22px}
  section.flow td,section.flow th{padding:10px 13px}
  section.keyrow table{font-size:22px}
  section.keyrow td,section.keyrow th{padding:9px 13px}
  section.keyrow table+p{font-size:21px;margin-top:17px}
  section.step .pair{grid-template-columns:minmax(0,1fr) 524px;column-gap:36px}
  section.tight .pair p{font-size:22px}
  section.smalltext .pair p{font-size:21px}
  section:not(.cover).tight .pair h2{font-size:24px}
  section:not(.cover) .refs{letter-spacing:-.01em}
  section:not(.cover) .refs a{color:#24617b}
  section .pair code{font-size:.87em}
  section .pair pre code{font-size:1em}
  section .pair > div > p:last-child{margin-bottom:0}
  section:not(.cover).compact .pair {min-height:353px}
---
<!-- _class: cover -->
<!-- _paginate: false -->

###### modified_HDDP　／　二体問題の数値検証

# 出発と到着から低推力軌道をつなぐ

接続点の状態・質量・時刻を決め、保存した推力で軌道を再現する

*2026年12月12日　　Julia 1.12.6　　MSJL 互換入出力と制御則の保存*

---

<!-- _class: kicker -->

###### 01　検証結果

# 348.79日の軌道で、接続位置の最大成分差は6.72 mm

太陽を中心とする二体問題を40区間に分け、初期推力を全区間でゼロとして解いた。

<div class="pair"><div>

| 物理量 | 結果 |
|:--|--:|
| 初期質量 | 1,000 kg |
| 接続点の質量 | 733.355 kg |
| 終端質量 | **603.264 kg** |
| 推力上限 | 0.500 N |
| 惰性飛行 | 17 / 40 区間 |
| 惰性飛行中の消費 | **0 kg** |

</div><div>

![出発後の経過日数に対する推力の大きさと3軸成分。中盤の長い惰性飛行では全成分がゼロ](assets/thrust-history.png)

</div></div>

> 6.72 mmは前後の積分結果を比較した値で、実機の航法精度を示すものではない。

<div class="refs">入力　data/msjl/phases　　出力　results/transfer.toml　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L254-L294">check-phases.jl 254–294行</a></div>

---

<!-- _class: compact even -->

###### 02　不具合の確認

# 状態を上書きすると、次の反復で使う変化量が消える

採択した候補と更新前の基準軌道の差が、フィードバックの大きさを制限する。

<div class="pair"><div>

## 元の代入順序

```julia
traj.x_all .= traj_new.x_all
Δx_all .= traj_new.x_all .- traj.x_all
```

両方の配列が新しい値になる。たとえば状態が 2 から 5 へ動いても、差は $5-5=0$ になる。

</div><div>

## 修正後の代入順序

```julia
delta .= candidate .- reference
reference .= candidate
```

先に $5-2=3$ を残す。次の後退計算では $\|\beta_k\,\Delta x_k\|$ を上限と比較し、超えたときだけ $\beta_k$ を縮める。

</div></div>

> 39区間の線形二次問題で、状態変化のノルムは 39.827676。配列からの独立計算と一致した。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L322-L323">原版 322–323行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/HybridDifferentialDynamicProgramming.jl#L113-L117">修正 113–117行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/backward_sweep.jl#L184-L190">backward_sweep.jl 184–190行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/regressions.jl#L9-L23">regressions.jl 9–23行</a></div>

---

<!-- _class: compact even tight -->

###### 03　不具合の確認

# 正負の制約違反が打ち消し合うと、収束を誤判定する

原因はHDDP本体の272行にある。各モデルが返す残差の集計方法を修正した。

<div class="pair"><div>

## 符号付きの和が見落とす例

許容値を $10^{-6}$ とする。

| 残差 $\psi$ | 和 | 最大絶対値 |
|:--|--:|--:|
| $(+2,-2)$ | *0* | 2 |
| $(-1,0)$ | *−1* | 1 |
| $(0,0)$ | 0 | 0 |

和を許容値と比べると全行が通過する。

</div><div>

## 修正後のHDDP判定

$$r_{\mathrm{feas}}=\|\psi\|_\infty
=\max_i|\psi_i|$$

すべての残差が有限で許容値未満であることを確認する。加えて、後退計算の成功、予測費用変化、制御範囲を調べる。

履歴にも同じ $r_{\mathrm{feas}}$ を記録する。

</div></div>

> 正・負・相殺の3条件で、返却した終端残差の最大絶対値と履歴が一致した。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L270-L278">原版 270–278行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/HybridDifferentialDynamicProgramming.jl#L289-L304">修正 289–304行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/regressions.jl#L25-L36">regressions.jl 25–36行</a></div>

---

<!-- _class: compact tight even -->

###### 04　物理モデル

# N個の指令に対し、評価する区間費用はN個

状態は終点を含めて N+1 列ある。列数を区間数と混同すると、伝播と費用の対応が崩れる。

<div class="pair"><div>

## 複数列の伝播

旧版は行列を渡しても先頭の状態と推力だけを使った。今は各列を独立な1区間として評価する。

$$Y_{:,k}=\Phi(x_k,u_k),\quad k=1,\ldots,N$$

1列の行列なら $7\times1$、ベクトルなら長さ7のベクトルを返す。

</div><div>

## 螺旋軌道の近点制約

旧版の一括計算は、終点にも半径のペナルティを加えた。区間の始点だけを使うと、

$$J_{\rm path}=\sum_{k=1}^{N}
b\exp\!\left(-\frac{\|r_k\|-r_{\min}}{b}\right).$$

終点だけを動かしても区間費用は変わらず、勾配とヘッセ行列も自動微分値に一致した。

</div></div>

> 終点だけを動かす試験と、複数列を1区間ずつ独立に伝播する試験の両方が通った。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/model/low_thrust.jl#L119-L124">旧 low_thrust.jl 119–124行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/model/model_destiny_spiral.jl#L72-L75">旧 spiral.jl 72–75行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/low_thrust.jl#L123-L147">low_thrust.jl 123–147行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/model_destiny_spiral.jl#L89-L92">spiral.jl 89–92行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/physics.jl#L4-L46">physics.jl 4–46行</a></div>

---

<!-- _class: compact even tight -->

###### 05　質量収支

# スロットルがゼロなら、4変数モデルの質量は変わらない

無推力で1時間飛行させた。3変数で残る微小な消費は、推力ノルムを滑らかにした影響である。

<div class="pair"><div>

## 3変数の直交推力

無次元推力を $u$、力の基準値を $F_s$ とすると、質量流量に使う力は

$$H=F_s\sqrt{u^\mathsf{T}u+\varepsilon}.$$

$F_s=100$ N、$\varepsilon=10^{-7}$ では、$u=0$ でも $H=0.03162$ N。1時間で **5.802 g** を消費した。

</div><div>

## 4変数のスロットルと方向

$$F=T_{\max}\tau d,\quad H=T_{\max}\tau$$
$$0\le\tau\le1,\quad \|d\|\le1,\quad
\dot m=-\frac{H}{g_0 I_{\rm sp}}$$

$\tau=0$ なら消費は **0 g**。一方、$\tau>0$ で $\|d\|<1$ なら、実推力の大きさよりも流量に対応する力が大きくなる。

</div></div>

> 方向の緩和による消費差は relaxation_gap_kg、惰性飛行中の消費は coast_mass_loss_kg に残す。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/dynamics/TwoBodyPropagator.jl#L79-L101">TwoBodyPropagator.jl 79–101行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/msjl_thrust.jl#L15-L31">msjl_thrust.jl 15–31行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/msjl_phases.jl#L271-L288">msjl_phases.jl 271–288行</a></div>

---

<!-- _class: compact even tight -->

###### 06　物理モデル

# 途中で質量を使い切る候補は、積分前に除外する

一定推力の区間では質量流量が一定になる。質量がゼロに近づくと、加速度の計算でゼロ除算が起きる。

<div class="pair"><div>

## 残りの質量を先に計算する

$$\dot v=-\frac{\mu r}{\|r\|^3}+\frac{F}{m}$$

$$m_{\rm end}=m_{\rm start}
-\Delta t\frac{H}{g_0 I_{\rm sp}}$$

物理時間の区間では $m_{\rm end}\le0$ を検出して候補を棄却する。後退積分には負の $\Delta t$ を用いる。

</div><div>

## 初期質量 1 kg、流量 0.5 kg/s の試験

| 積分刻み | 計算上の終点質量 | 判定 |
|--:|--:|:--|
| +2 s | 0 kg | *棄却* |
| +3 s | −0.5 kg | *棄却* |
| −2 s | 2 kg | **正常** |

3変数と4変数の両方で、状態のみの計算と感度を含む計算に同じ条件を適用した。

</div></div>

> 後退積分では過去の質量を復元する。出力を物理時刻の昇順で見ると、質量は噴射中に減少する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/dynamics/TwoBodyPropagator.jl#L187-L198">TwoBodyPropagator.jl 187–198行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/guards.jl#L42-L54">guards.jl 42–54行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L183-L191">optimizer.jl 183–191行</a></div>

---

<!-- _class: subfigure -->

###### 07　メモリの管理

# 長い軌道の再伝播で、累積割り当て量を約3分の1に削減

各段階で次の計算に必要な終点だけを保存し、再伝播だけなら試行用の配列を作らない。

<div class="pair"><div>

![前版を100%とした累積割り当て量。螺旋軌道が33.4%、Sundmanが34.3%、2反復が56.9%、射影が5.5%](assets/allocation.png)

</div><div>

## 計算1回あたりの割り当て量

| 処理 | 修正前 | 修正後 |
|:--|--:|--:|
| 螺旋 12,000 区間 | 573.2 | **191.5** |
| Sundman 10,000 区間 | 461.7 | **158.3** |
| 二体 40 区間・2反復 | 8.57 | **4.88** |
| 射影 12,000 区間 | 21.01 | **1.15** |

単位は MB。初回を除く3回の中央値を比較し、全11条件で数値の比較項目が一致した。

</div></div>

> ■ は修正前、● は修正後。累積割り当て量からは、ピーク時に必要なメモリ量は分からない。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/model/low_thrust.jl#L119-L134">旧 low_thrust.jl 119–134行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/low_thrust.jl#L132-L162">low_thrust.jl 132–162行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/HybridDifferentialDynamicProgramming.jl#L234-L244">HDDP本体 234–244行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/throttle_sweep.jl#L42-L58">throttle_sweep.jl 42–58行</a>　　計測　bench.jl</div>

---

<!-- _class: compact even tight codewide -->

###### 08　メモリの管理

# OSQPの作業領域は、成功・失敗のどちらでも解放する

39区間の線形二次問題で後退計算を640回実行し、二次計画24,960回の前後を比較した。

<div class="pair"><div>

## 同じオブジェクトを再設定した場合

旧版の `setup!` は作業領域への参照を置き換える。以前の領域を解放する機会が失われ、Julia側でGCをかけてもプロセスの使用量が増え続けた。

| Windows の Private Bytes 増分 | 実測値 |
|:--|--:|
| 修正前 | 71,417,856 B |
| 修正後 | **98,304 B** |

</div><div>

## 必要な判定結果だけを受け取る

```julia
model = OSQP.Model()
try
    OSQP.setup!(model; P, q, A, u=ub, verbose)
    result = OSQP.solve!(model)
    return result.info.status, result.y .> 0
finally
    finalize(model)
end
```

有効制約の判定をコピーしてから、各回のネイティブ領域を解放する。

</div></div>

> 係数集計値は両版で −2.74237636。プロセス全体の増分にはOSの変動も含まれる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/HybridDifferentialDynamicProgramming.jl#L267-L275">旧 初期化 267–275行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/backward_sweep.jl#L130-L139">旧 後退計算 130–139行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/backward_sweep.jl#L37-L49">backward_sweep.jl 37–49行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/native-memory.jl#L22-L64">native-memory.jl 22–64行</a></div>

---

<!-- _class: compact even tight smalltext -->

###### 09　重複処理の整理

# 終端費用を共通化し、制御則の計算で行列を再利用する

Sundmanと螺旋軌道では終端制約が異なる。重み付き二乗和の微分は同じ式から計算できる。

<div class="pair"><div>

## 制約の曲率も含めて評価する

$$\phi=-c_m m_f+\psi^\mathsf{T}W\psi$$
$$\nabla^2\phi=2D^\mathsf{T}WD+
2\sum_i(W\psi)_i\nabla^2\psi_i$$

$D=\partial\psi/\partial x$ とし、制約とその微分の定義を各モデルに残した。線形二次系では行列の複製も省いた。

</div><div>

## α・β・γに同じ行列分解を使う

局所制御則の各段で係数行列を1回だけ分解する。値関数の勾配・曲率・乗数感度は隣接する2段分の領域を使い回す。

| 12,000区間の模擬感度 | 累積割り当て量 |
|:--|--:|
| 修正前 | 100.13 MB |
| 作業領域を再利用 | **6.44 MB** |

保存する係数と基準点はどちらも 6.43 MB。

</div></div>

> 制御則を使わない場合は、record_policy = false で係数と基準点の保存を省ける。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/model/model_twobody_sundman.jl#L91-L100">旧 Sundman 91–100行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/low_thrust.jl#L171-L195">low_thrust.jl 171–195行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/model_lqr.jl#L169-L179">model_lqr.jl 169–179行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/policy.jl#L42-L79">policy.jl 42–79行</a></div>

---

<!-- _class: flow -->

###### 10　境界条件

# 出発と到着から積分し、接続点の7成分をそろえる

位置3成分・速度3成分・質量を一つの接続点で共有する。図の矢印は積分方向を示す。

<div class="timeline">
<div><b>出発点</b><br>0 日</div>
<div class="leg"><b>順方向に20区間</b><span>飛行時間を調整</span></div>
<div><b>接続点</b><br>174.395 日</div>
<div class="leg rev"><b>逆方向に20区間</b><span>飛行時間を固定</span></div>
<div><b>到着点</b><br>348.790 日</div>
</div>

| 設定 | 固定した量 | 最適化した量 |
|:--|:--|:--|
| 出発・到着 | 両端の位置と速度、初期質量 | 終端質量、出発時刻 |
| 接続点 | 両側で同じ状態を使う条件 | 位置・速度・質量の7変数 |
| 伝播 | 後半の飛行時間、各弧の区間数 | 前半の飛行時間、40区間の推力指令 |
| 時刻 | 出発と到着の目標時刻 | 指定時刻に等しくなるよう初期推定を調整 |

> 前半の長さは指定した時刻と後半の長さで決まる。時間の費用最小化は別の例で調べた。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/data/msjl/phases/hddp.toml#L19-L61">hddp.toml 19–61行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/problem.jl#L101-L147">problem.jl 101–147行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/rollout.jl#L42-L68">rollout.jl 42–68行</a></div>

---

<!-- _class: compact even tight -->

###### 11　静的パラメーター

# 初期・終端・接続点の各成分を、個別に変数にできる

数値は固定する。StaticParameter を指定した成分だけを上下限の範囲で動かす。

<div class="pair"><div>

## 変数は物理単位で設定する

```julia
mi = StaticParameter(:mi, 8.5;
    lower=6., upper=11., scale=2.)
T = StaticParameter(:T, 4.;
    lower=3., upper=6., scale=1.)
```

内部では $p=p_0+s\,y$ として尺度 $s$ を使う。同じ名前の変数を共有するときは値と範囲も一致させる。

</div><div>

## 境界速度を解く例

$$\min v_0^2+(v_f-2)^2+u_1^2+u_2^2$$
$$v_f=v_0+u_1+u_2$$

| 制約 | $v_0$ | $v_f$ | $u_1=u_2$ |
|:--|--:|--:|--:|
| $v_0\le1$ | 0.5 | 1.5 | 0.5 |
| $v_0\le0.2$ | **0.2** | 1.4 | 0.6 |

上限に達すると、最適な終端速度と制御も変わる。

</div></div>

> 2ケースとも位置は固定。速度の初期推定をゼロから動かし、解析解との一致と上下限を確認した。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/problem.jl#L10-L26">problem.jl 10–26行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/problem.jl#L165-L182">単位変換 165–182行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/static_parameters.jl#L1-L23">static_parameters.jl 1–23行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L70-L90">check-phases.jl 70–90行</a></div>

---

<!-- _class: subfigure tight -->

###### 12　質量と時間の解析解

# 質量と時間を同時に動かすと、最小点は4.375秒になる

無重力、質量流量0.5 kg/s、排気速度1 km/sで、速度増分を log(4/3) km/s に固定した。

<div class="pair"><div>

![飛行時間Tに対する目的関数。制約なしの最小点は4.375秒。4.1秒の上限を設定すると最小点は境界に移動する](assets/duration.png)

</div><div>

## 速度条件から質量が決まる

$m_f=3m_i/4$、$m_i-m_f=T/2$ なので、$m_i=2T$、$m_f=1.5T$。

燃料と二乗ペナルティを合わせると、

$$J=\tfrac12T+(T-4)^2+(T-5)^2.$$

| 上限 | $T$ [s] | $m_i$ [kg] | $m_f$ [kg] |
|--:|--:|--:|--:|
| 6.0 s | **4.375** | 8.75 | 6.5625 |
| 4.1 s | **4.100** | 8.20 | 6.1500 |

</div></div>

> 順・逆の4ケースで、飛行時間は解析値から 10⁻⁸ s 以内、両端の質量は 10⁻⁸ kg 以内だった。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/reverse_time.jl#L55-L85">reverse_time.jl 55–85行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L103-L127">check-phases.jl 103–127行</a>　　集計　results/analytic.toml</div>

---

<!-- _class: compact even tight -->

###### 13　逆時間の最適化

# 逆転させるのは積分刻みと参照順で、推力の符号は保つ

飛行時間 T は正の秒数で持つ。後退側では区間の右端から左端へ進み、出力は時刻順に並べる。

<div class="pair"><div>

## 線形離散系

$$x_{k+1}=Ax_k+Bu_k$$

$$x_k=A^{-1}(x_{k+1}-Bu_k)$$

後退計算では $A$ の可逆性を確かめ、方程式を解く。制御の感度は $-A^{-1}B$ になる。

</div><div>

## 物理時間の二体問題

時刻の尺度を $t_s$、積分方向を $\sigma=\pm1$ とする。自律系の1区間の感度は

$$h=\frac{\sigma T}{N t_s},\quad
\frac{\partial\Phi_h}{\partial T}
=\frac{\sigma f(x_{\rm end},u_k)}{N t_s}.$$

燃料費はどちらの向きでも、物理時刻順での質量差 $c_m(m_i-m_f)$ から求める。

</div></div>

> 順・逆と3・4変数を組み合わせた4条件で、勾配とヤコビ行列の中心差分との差は 2 × 10⁻⁸ 未満。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/rollout.jl#L3-L40">rollout.jl 3–40行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/rollout.jl#L71-L97">時間感度 71–97行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/rollout.jl#L145-L166">燃料勾配 145–166行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/shooting_derivatives.jl#L1-L37">shooting_derivatives.jl 1–37行</a></div>

---

<!-- _class: compact even tight -->

###### 14　多点シューティング法

# 170個の変数に対し、16本の等式制約を課す

各弧を積分し、終点と共有節点の差を縮める。推力と静的パラメーターを同じ反復で更新する。

<div class="pair"><div>

## 変数と制約

| 内訳 | 本数 |
|:--|--:|
| 推力 $(\tau,\tau d)$ を40区間 | 160 |
| 接続点7成分、終端質量、時刻、時間 | 10 |
| 各弧の状態の一致条件 | 14 |
| 出発・到着の時刻条件 | 2 |

制御は $\|w\|\le\tau\le1$、$w=\tau d$ に射影する。停止中も再噴射する方向を選べる。

</div><div>

## 解の判定に使う量

$G=\partial r/\partial y$ とし、許容集合を $C$ とする。等式のずれと射影後の変化量を評価する。

$$\ell=\nabla J+G^\mathsf{T}\lambda$$

$$\|r\|_\infty\le10^{-9}$$
$$\|y-\Pi_C(y-\ell)\|_\infty\le10^{-8}$$

</div></div>

> MultiPhaseProblem は一次感度を使う。従来の単一弧には引き続き solve(::HDDP) を使える。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/problem.jl#L201-L219">problem.jl 201–219行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L108-L154">optimizer.jl 108–154行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L265-L295">採択と終了判定 265–295行</a></div>

---

<!-- _class: compact even tight smalltext -->

###### 15　逆時間計算の修正

# 感度がゼロに近づくと、積分誤差が過大に評価される

楕円の遠地点から近地点へ戻る例で、位置と速度はほぼ一致しても探索が止まった。

<div class="pair"><div>

## 行ごとの重みに上限を設ける

$G_i$ は残差 $r_i$ のヤコビ行列の第 $i$ 行。修正前は逆伝播で速度成分に対応する行のノルムが $1.37\times10^{-10}$ まで下がった。

$$w_i=\frac{1}{\max(\|G_i\|_2,\sqrt[3]{\epsilon_{64}})}$$

倍精度の機械イプシロンを使うと、重みの上限は約 $1.65\times10^5$。射影と採択判定で同じ重みを用いる。

</div><div>

## 逆方向の半周飛行

| 指標 | 修正前 | 修正後 |
|:--|--:|--:|
| 制約残差 | $2.27\times10^{-10}$ | $3.13\times10^{-12}$ |
| 最適性残差 | 2.06 | $3.25\times10^{-13}$ |
| 判定回数 | 28 | 20 |
| 終了状態 | *進展なし* | **収束** |

停止条件は変えていない。制約残差の許容値は $10^{-10}$、最適性は $10^{-9}$。

</div></div>

> 重みは探索に使う。終了判定では全成分の重み付け前の残差を調べ、矛盾した制約を検出する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/ba9f306f996a752d1da1449d75780e9f87b52ea0/src/shooting/optimizer.jl#L255-L267">旧 optimizer.jl 255–267行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/ba9f306f996a752d1da1449d75780e9f87b52ea0/src/throttle_sweep.jl#L60-L66">旧射影 60–66行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L253-L271">修正 253–271行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/static_parameters.jl#L37-L55">static_parameters.jl 37–55行</a></div>

---

<!-- _class: subfigure tight -->

###### 16　ケプラー方程式による検証

# 8変数を同時に解き、半周の全41点で位置差は0.077 mm以内

両端の位置と速度から各1成分、両端質量、出発時刻、所要時間を変数にした。推力はゼロに固定。

<div class="pair"><div>

![解析解との位置差。順方向の最大値は0.0265 mm、逆方向は0.0769 mm。横軸は出発からの秒数](assets/orbit.png)

</div><div>

## 楕円の基準軌道

長半径 $a=10{,}000$ km、離心率 $e=0.2$。離心近点角 $E$ は、出発からの経過時刻 $t$ ごとに独立に求めた。

$$E-e\sin E=t\sqrt{\mu/a^3}$$

| 半周の比較 | 順方向 | 逆方向 |
|:--|--:|--:|
| 時間差 [s] | $5.48\times10^{-10}$ | $3.47\times10^{-8}$ |
| 質量変化 [kg] | 0 | 0 |

</div></div>

> 1周の検証では実時間・Sundman・螺旋の3モデルを40区間と120区間で解き、時刻と保存量も照合した。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-orbit.jl#L21-L57">check-orbit.jl 21–57行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-orbit.jl#L93-L130">8変数の設定 93–130行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/figures.jl#L112-L126">figures.jl 112–126行</a>　　集計　results/orbit.toml</div>

---

<!-- _class: compact even tight -->

###### 17　解析解との比較

# 3フェーズでは、重みの小さい区間ほど大きく加速する

1区間ずつの線形系を順・逆・順に接続する。速度を0から1に変えるための最小費用を解析的に求めた。

<div class="pair"><div>

## 制御の配分

$$\min\ u_1^2+2u_2^2+4u_3^2$$

$$u_1+u_2+u_3=1$$

ラグランジュ乗数を消去すると $u_1=2u_2=4u_3$ となる。よって

$$u^\star=\tfrac17(4,2,1),\quad J^\star=4/7.$$

</div><div>

## 接続点を自由にした数値解

| 物理時刻順 | 制御 | 区間後の速度 |
|:--|--:|--:|
| 1　順方向 | 0.571429 | 0.571429 |
| 2　逆方向 | 0.285714 | 0.857143 |
| 3　順方向 | 0.142857 | 1.000000 |

10回の判定で $J=0.571428571429$。最大残差は $9.20\times10^{-14}$ だった。

</div></div>

> 中間の速度を隣り合う弧で共有した。積分方向が変わっても2つの接続点で連続性が保たれた。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/multiphase.jl#L57-L69">multiphase.jl 57–69行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L89-L102">check-phases.jl 89–102行</a>　　集計　results/analytic.toml</div>

---

<!-- _class: keyrow -->

###### 18　従来法との照合

# 同じ境界精度で比べると、線形二次問題の制御は一致する

同梱の39区間の例では、終端位置と速度を原点に合わせ、制御の二乗和を最小化する。

| 解法と条件 | 費用 $J$ | 無次元の最大残差 | 制御の最大成分差 |
|:--|--:|--:|--:|
| HDDP・同梱設定 | 14.3930717625 | $4.10\times10^{-4}$ | 比較対象外 |
| HDDP・高精度 | 14.3949617634 | $1.56\times10^{-15}$ | 基準 |
| 順方向 | 14.3949617634 | $1.55\times10^{-13}$ | $9.41\times10^{-13}$ |
| 逆方向 | 14.3949617634 | $2.27\times10^{-13}$ | $9.43\times10^{-13}$ |
| 順方向20区間＋逆方向19区間 | 14.3949617634 | $2.66\times10^{-15}$ | $1.13\times10^{-12}$ |

厳密な境界を満たす最小ノルム解では $u_k\propto20-k$。この解析解を基準のHDDP解とも照合した。

> 同梱設定で費用がわずかに低いのは、終端のずれを許容しているため。費用比較には残差も併記する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/multiphase.jl#L4-L25">multiphase.jl 4–25行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L128-L171">check-phases.jl 128–171行</a>　　集計　results/analytic.toml</div>

---

<!-- _class: compact even tight smalltext -->

###### 19　二重積分器の改善

# 滑らかな燃料費を局所問題で解くと、6回の判定で収束した

原点近くで曲率が急増すると、終端位置が合っても最適性の誤差が残る場合がある。

<div class="pair"><div>

## 区間ごとに解く単調方程式

$$L(u)=c_u\sqrt{u^2+\varepsilon}$$

正則化係数を $\rho$、暫定値を $s$ とすると、内部解には次の関係がある。

$$u+\frac{c_u}{\rho}\frac{u}{\sqrt{u^2+\varepsilon}}=s$$

上限を確認後、根を挟む区間を保ちながらNewton法で解く。

</div><div>

## 39区間の比較

| 解法 | 判定回数 | 費用 |
|:--|--:|--:|
| 従来のHDDP | 216 | 17.714080848696 |
| 順方向 | 6 | 17.714080848615 |
| 逆方向 | 6 | 17.714080848615 |
| 順・逆を接続 | 6 | 17.714080848615 |

対称性を使った別の二分法でも制御を検証した。従来法との制御の最大差は $1.55\times10^{-6}$ 未満。

</div></div>

> 新しい3ケースの最適性残差はすべて 1.15 × 10⁻⁹ 以下。判定回数だけで計算速度は比較できない。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L32-L62">optimizer.jl 32–62行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/smooth_controls.jl#L1-L56">smooth_controls.jl 1–56行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L172-L194">check-phases.jl 172–194行</a></div>

---

<!-- _class: orbit tight -->

###### 20　太陽中心の二体問題

# 前後の軌道は174.395日目に接続する

投影面は ECLIPJ2000 の XY 平面。太陽を原点とし、推力ベクトルを軌道に重ねた。

<div class="pair"><div>

![太陽を中心としたXY投影。軌道上の色で推力のオンとオフを区別し、紫のひし形が174.395日目の接続位置を示す](assets/transfer.png)

</div><div>

## 接続点での両側の差

| 量 | 初期推定 | 最適化後 |
|:--|--:|--:|
| 位置 [km] | $1.52\times10^8$ | **6.72 × 10⁻⁶** |
| 速度 [km/s] | 14.29 | **8.46 × 10⁻¹³** |
| 質量 [kg] | 0 | **9.33 × 10⁻¹¹** |

位置と速度は3軸の最大絶対差。伝播した2本の弧を直接比較した。初期推定の質量差がゼロなのは、両端を同じ質量で無推力から始めたため。

</div></div>

> 両側から伝播した状態を別々に保存するため、接続点のずれを後から検査できる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L254-L282">check-phases.jl 254–282行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/figures.jl#L22-L35">figures.jl 22–35行</a>　　出力　results/transfer/states.csv、hddp-result.toml</div>

---

<!-- _class: chart mag -->

###### 21　推力履歴　／　大きさ

# 40区間の内訳は、上限推力19、部分推力4、惰性飛行17

各区間の指令を一定とし、切り替えの瞬間を垂直線で示した。区間の長さは約8.72日。

![約52日から61日と約148日から288日までの推力の大きさがゼロ。最初と最後は上限0.5 Nで噴射](assets/thrust-magnitude.png)

| 惰性飛行 | 区間番号 | 出発からの経過日数 | 継続時間 | 質量減少 |
|:--|--:|--:|--:|--:|
| 1回目 | 7 | 52.3185 ～ 61.0383 | 8.7198 日 | 0 kg |
| 2回目 | 18 ～ 33 | 148.2358 ～ 287.7518 | 139.5160 日 | 0 kg |

> 最大値は 0.5000000000000001 N。上限との差は浮動小数点の丸めの範囲に収まった。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/scripts/plot-thrust.jl#L55-L66">plot-thrust.jl 55–66行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/thrust_history.jl#L49-L62">thrust_history.jl 49–62行</a>　　入力　results/transfer/thrust.csv</div>

---

<!-- _class: chart -->

###### 22　推力履歴　／　各軸

# 再噴射後は、X・Y成分の両方が負になる

横軸は出発からの経過日数。後半も物理時刻順で示している。各縦軸の単位は N。

![上からX、Y、Zの符号付き推力。長い惰性飛行後、X・Yは負、Zは正から負に転じる](assets/thrust-components.png)

> 各成分の範囲 [N]　　X　−0.144 ～ 0.369　　　Y　−0.498 ～ 0.456　　　Z　−0.179 ～ 0.115

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/msjl_phases.jl#L150-L163">msjl_phases.jl 150–163行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/scripts/plot-thrust.jl#L72-L89">plot-thrust.jl 72–89行</a>　　出力　thrust-x、thrust-y、thrust-z、thrust-components</div>

---

<!-- _class: subfigure tight -->

###### 23　質量収支

# 質量から求めた消費量と推力積分の差は 7.08 × 10⁻¹⁴ kg

どちらの積分方向でも、噴射中は質量が減り、惰性飛行中は一定となる。H は流量に対応する力。

<div class="pair"><div>

![出発の1000 kgから接続点の733.355 kgを経て到着時603.264 kgとなる。長い惰性飛行中は質量が一定](assets/mass.png)

</div><div>

## 区間ごとの収支

$$\Delta m_k=m_k-m_{k+1},\quad
\widehat{\Delta m}_k=\frac{H_k\Delta t_k}{g_0 I_{\rm sp}}$$

| 対象 | 消費量 [kg] |
|:--|--:|
| 前半20区間 | 266.645028 |
| 後半20区間 | 130.090842 |
| 合計 | **396.735869** |

$g_0=9.8$ m/s²、$I_{\rm sp}=2{,}000$ s。

</div></div>

> 各区間の収支差を合計した。出発と到着の質量を直接引く場合は、接続点のずれも含まれる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/thrust_history.jl#L43-L63">thrust_history.jl 43–63行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/msjl_phases.jl#L249-L259">msjl_phases.jl 249–259行</a>　　出力　results/transfer.toml</div>

---

<!-- _class: subfigure tight -->

###### 24　収束判定

# 制約残差は24回目、最適性は30回目に基準を満たした

制約のずれが十分小さくなっても、許容範囲で燃料費を下げられる余地が残る場合がある。

<div class="pair"><div>

![緑の制約残差は24回目に10のマイナス9乗を下回る。橙の最適性残差は30回目に10のマイナス8乗を下回る](assets/convergence.png)

</div><div>

## 29回の更新と最後の判定

| 指標 | 最終値 | 許容値 |
|:--|--:|--:|
| 制約残差 | $6.88\times10^{-11}$ | $10^{-9}$ |
| 最適性 | $2.46\times10^{-9}$ | $10^{-8}$ |

緑は更新後の制約残差。橙は更新判定時の射影勾配の最大絶対値。破線はそれぞれの許容値を示す。

30回目は更新を行わず、両方を同じ軌道で確認した。

</div></div>

> 再開時は最終乗数16個も読み込む。最初の判定で両方の基準を満たし、状態履歴の最大差は0だった。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L268-L275">optimizer.jl 268–275行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L305-L326">履歴と終了 305–326行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/restart.jl#L7-L26">restart.jl 7–26行</a></div>

---

<!-- _class: subfigure tight -->

###### 25　独立検証　／　軌道

# CSVから別の積分器で再計算すると、終端位置の差は17.3 mm

出発状態と保存した指令から、固定刻みの4次Runge–Kutta法で全区間を順方向に再計算した。

<div class="pair"><div>

![1推力区間あたりの固定ステップ数と終端位置差の両対数図。分割数を1から256に増やすと差が減る](assets/rk4.png)

</div><div>

| 1区間内の分割数 | 終端位置差のノルム |
|--:|--:|
| 1 | 36,515 km |
| 4 | 112.17 km |
| 16 | 407.3 m |
| 64 | 1.538 m |
| 256 | **17.29 mm** |

速度差は256分割で 1.76 × 10⁻¹² km/s。

</div></div>

> 終端位置差は再積分で到達した点と保存した終点との距離。接続点では最大成分差を用いた。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L296-L315">check-phases.jl 296–315行</a>　　積分器　2026-12-12-thrust/check-time.jl　　集計　results/transfer.toml</div>

---

<!-- _class: compact even tight -->

###### 26　独立検証　／　最適性

# 170変数を別に微分しても、最適性残差は許容値を下回る

ソルバーの感度計算を使わず、保存した推定と最終乗数から複素ステップ法で勾配を計算した。

<div class="pair"><div>

## 目的関数と制約を同時に微分

$$D_{:,j}\simeq
\frac{\operatorname{Im}([J;r]\bigl(y+i h e_j\bigr))}{h}$$

$$\nabla\mathcal L=D^\mathsf{T}[1;\lambda]$$

1区間256分割、$h=10^{-20}$ で評価。128分割からの勾配変化は最大 $2.01\times10^{-12}$ だった。

</div><div>

## 射影後の最大絶対値

| 検証条件 | 最適性残差 |
|:--|--:|
| 保存値 | $2.463775\times10^{-9}$ |
| 独立に再計算 | $2.463785\times10^{-9}$ |
| うち静的変数 | $1.663114\times10^{-12}$ |
| 乗数の符号を反転 | *1.769643* |

符号を故意に反転した対照試験で、誤った乗数を検出できた。

</div></div>

> 保存値との差は約 1.03 × 10⁻¹⁴。離散化した問題の一次条件を独立に確かめた。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-stationarity.jl#L44-L90">check-stationarity.jl 44–90行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-stationarity.jl#L92-L136">微分と検査 92–136行</a>　　集計　results/stationarity.toml</div>

---

<!-- _class: keyrow -->

###### 27　積分方向と初期推定

# 12ケースすべてで、基準解と終端質量が一致した

4変数の単一弧を基準に、方向と推定を変えた。表は二つの弧を接続した8ケースの結果。

| 前半 / 後半 | 推力ゼロからの判定回数 | 保存推定からの判定回数 | 質量差の最大値 [kg] |
|:--|--:|--:|--:|
| 順 / 順 | 28 | 63 | $1.26\times10^{-9}$ |
| 順 / 逆 | 27 | 25 | $4.35\times10^{-11}$ |
| 逆 / 順 | 43 | 44 | $4.05\times10^{-11}$ |
| 逆 / 逆 | 69 | 29 | $2.59\times10^{-9}$ |

残り4ケースでは単一弧の終端質量の初期推定を700 kgと1,000 kgに変え、順方向と逆方向で解いた。全12ケースで基準解との推力の最大成分差は $1.71\times10^{-7}$ N 未満だった。

> 時間は固定した。保存推定で始めると、順・順の組み合わせでは判定回数が28回から63回に増えた。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L197-L252">check-phases.jl 197–252行</a>　　集計　results/directions.toml　　基準　TwoBodyProblem・4変数・40区間</div>

---

<!-- _class: keyrow -->

###### 28　自由境界の数値例

# 燃料だけを最小にすると、出発質量は下限、時間は上限に達した

MSJLの入力2つは固定し、HDDPの補足設定で7通りの境界条件を試した。表は基準と代表的な3例。

| 変更した条件 | 出発質量 [kg] | 飛行日数 | 消費 [kg] | 到着質量 [kg] |
|:--|--:|--:|--:|--:|
| 基準の40区間 | 1,000 | 348.790 | 396.736 | 603.264 |
| 出発質量と出発速度のX成分を自由に | 950 | 348.790 | 370.842 | 579.158 |
| 両弧の時間だけを自由にし、到着時刻を外す | 1,000 | 382.807 | 284.171 | 715.829 |
| 両端の速度各1成分・出発質量・両弧の時間を自由に | 950 | 382.807 | **264.635** | 685.365 |

最下段は出発速度のX成分が9.9 km/s、到着速度のY成分が−14.8 km/s。どちらも指定した上限だった。

> 出発質量や到着条件が異なる。消費量の差から同一ミッションでの燃料節約率は求められない。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/data/msjl/phases/hddp-free.toml#L23-L62">hddp-free.toml 23–62行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-boundaries.jl#L49-L91">check-boundaries.jl 49–91行</a>　　集計　results/boundaries.toml</div>

---

<!-- _class: compact even tight smalltext -->

###### 29　自由境界の独立検証

# 上下限に達した5変数では、勾配の向きも確認する

174変数、15等式の例で、推力を含む全変数を別の積分器で微分した。各値は無次元変数に対する勾配。

<div class="pair"><div>

## 境界における最適性

$g=\nabla J+G^\mathsf{T}\lambda$ とする。下限では変数を増やす方向、上限では減らす方向へ動ける。

$$\begin{aligned}
y_i=l_i &\ \Longrightarrow\ g_i\ge0\\
l_i<y_i<u_i &\ \Longrightarrow\ g_i=0\\
y_i=u_i &\ \Longrightarrow\ g_i\le0
\end{aligned}$$

全成分の射影後の最大残差は $3.67\times10^{-9}$。許容値 $10^{-8}$ 以内だった。

</div><div>

## 等式の乗数を含めた勾配

| 変数 | 到達点 | $g_i$ |
|:--|:--|--:|
| 出発質量 | 下限 | +0.72281 |
| 出発速度 X | 上限 | −0.08177 |
| 到着速度 Y | 上限 | −0.22118 |
| 第1弧の時間 | 上限 | −1.35144 |
| 第2弧の時間 | 上限 | −1.34702 |

</div></div>

> 7通りとも再開後の更新は0回。自由にする条件を変えると、乗数の数や係数 γ の形状も変わる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-stationarity.jl#L44-L90">check-stationarity.jl 44–90行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-stationarity.jl#L106-L136">符号の検査 106–136行</a>　　集計　results/stationarity-free.toml</div>

---

<!-- _class: compact even tight smalltext -->

###### 30　制御則の保存

# α・β・γを、計算時の基準軌道と一緒に保存する

係数だけでは基準が分からない。状態・制御・乗数、乗数の増分、座標系と積分方向も残す。

<div class="pair"><div>

## HDDPの制御増分

$$\Delta u_k=\alpha_k+\beta_k(x-x_i^{\rm ref})
+\gamma_k\Delta\lambda$$

| 係数 | 役割 | 2弧例の各ファイルの形状 |
|:--|:--|--:|
| $\alpha$ | 定数項 | $4\times20$ |
| $\beta$ | 状態変化 | $4\times7\times20$ |
| $\gamma$ | 乗数変化 | $4\times16\times20$ |

区間番号 $k$ に対し、順方向は $i=k$、逆方向は $i=k+1$。

</div><div>

## 線形二次問題での再現

HDDPは最後の採択前か、収束判定時の係数を保持する。制御の上限と増分の上限も適用する。

```julia
s = load_policy_from_toml(file)
α, β, γ = s.α_all, s.β_all, s.γ_all
u = policy_control(model, s, k, x)
```

最初に採択した更新を再現した。全39区間の状態と制御の最大差は **0**。

</div></div>

> alpha、beta、gamma はJuliaの列優先順で保存し、読み込み時に元の形状を復元する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/policy.jl#L14-L22">基準点 14–22行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/policy.jl#L83-L111">制御評価 83–111行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/policy.jl#L133-L155">保存 133–155行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L134-L150">check-phases.jl 134–150行</a></div>

---

<!-- _class: keyrow -->

###### 31　制御則の解釈

# 射影法の係数は、返却された解の近傍で使う補助制御則

ファイルの method と outcome を見ると、どの時点で計算した係数かを判別できる。

| method | outcome | 基準と用途 |
|:--|:--|:--|
| `hddp` | `accepted` | 直近の採択前の状態。採択した制御更新を再現する。 |
| `hddp` | `converged` | 最終の収束判定時の状態。次の候補を評価できる。 |
| `linearized` | `postsolve` | 返却解で線形化し、静的変数を固定した局所制御則。 |
| `linearized` | `fixed` | 指令を固定した弧。係数はゼロで、元の指令を返す。 |

補助制御則には $\tfrac12\|\Delta u\|^2$ を課す。4変数では $(\tau,\tau d)$ で求めた増分を加え、許容範囲へ射影する。

> 補助制御則から射影法の反復過程は再生できない。保存を無効にした場合はファイルを作らない。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/policy.jl#L23-L41">policy.jl 23–41行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L156-L181">optimizer.jl 156–181行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/throttle_sweep.jl#L320-L335">throttle_sweep.jl 320–335行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/test/policy.jl#L68-L90">policy.jl 68–90行</a></div>

---

<!-- _class: keyrow -->

###### 32　MSJLとの受け渡し

# 計算の開始と再開には、5ファイルの構成を保つ

再開時は共通設定をそのまま使い、初期推定とHDDP補足の2つを前回の出力に差し替える。

| ファイル | 役割 |
|:--|:--|
| `config001.toml` | MSJL共通のモデル、推進系、単位、座標系 |
| `iniguess001.toml` | MSJL共通の初期状態、基準時刻、飛行時間、推力履歴 |
| `hddp001.toml` | HDDP専用の終端目標、初期乗数、収束条件 |
| **`result/iniguess001.toml`** | MSJLに戻せる更新後の初期推定。元のファイル名を維持 |
| **`result/hddp-result.toml`** | 対象弧の全節点状態、残差、反復履歴、最終乗数、再開設定 |

解析用の `hddp-policy.toml` と `thrust.csv` は別に出力する。`--plot` を指定すると推力図も作成する。

> MSJL参照版 f978752 の読込と推力計算は266項目が通過。全ミッションの再最適化は未検証。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/msjl.jl#L185-L211">読込 185–211行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/util/msjl.jl#L338-L362">保存 338–362行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/msjl_phases.jl#L233-L260">複数弧 233–260行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-reference.jl#L10-L38">check-reference.jl 10–38行</a></div>

---

<!-- _class: keyrow -->

###### 33　再現性と許容値

# 3変数例で再開後に解が変わる原因は、追加の最適化だった

保存した指令の再伝播では両モデルで状態が一致。最適化を再開すると新たな信頼領域で探索が続く。

| 1時間の二体問題 | 判定回数 | 無次元の最大残差 | 位置の最大成分誤差 |
|:--|--:|--:|--:|
| 3変数・既定設定 | 41 | $3.99\times10^{-10}$ | **39.95 m** |
| 3変数・再開後 | 16 | $7.30\times10^{-15}$ | **0.0111 mm** |
| 3変数・初回から許容値 $10^{-11}$ | 74 | $4.27\times10^{-16}$ | 0.0111 mm |
| 4変数・初回 | 5 | $2.17\times10^{-19}$ | $2.17\times10^{-8}$ m |

3変数例では再開後に終端質量が約0.458 g減った。4変数例は再開後の最初の判定で収束し、更新はゼロだった。

> 位置の尺度は 10⁸ km。各軸の許容差を1 mにする場合、無次元の tol_feasible は 10⁻¹¹ が目安。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-phases.jl#L14-L67">check-phases.jl 14–67行</a>　　入力　data/msjl/config001.toml、hddp001.toml　　集計　results/single.toml</div>

---

<!-- _class: chart -->

###### 34　未収束例の診断

# 40区間では、推力の向きを変えても半径の条件を満たせない

角度幅は合計144°。緑は各節点の半径の計算上限。破線は左が目標、右がペナルティのしきい値。

![Sundman 001では40区間後の半径上限が28557 km、目標は42165 km。螺旋001では34区間後の上限が10962 km、しきい値は26378 km](assets/radius-bounds.png)

> 左は終端で13,608 km以上不足する。右は35番目の区間で指数が1,541を超え、費用が無限大になる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/model_twobody_sundman.jl#L35-L40">Sundman 35–40行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/model/model_destiny_spiral.jl#L61-L75">螺旋の費用 61–75行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-angular-bounds.jl#L103-L126">check-angular-bounds.jl 103–126行</a>　　集計　results/radius-bounds.toml</div>

---

<!-- _class: compact even tight smalltext -->

###### 35　未収束例の診断

# 半径の上限は、推力上限と角運動量の変化から求めた

4変数モデルの2例を対象に、無推力の軌道からのずれを角度の小区間ごとに見積もった。

<div class="pair"><div>

## 角度で表した運動方程式

半径を $r$、比角運動量の大きさを $H$ と置く。横方向速度 $s=H/r$、動径速度 $u=\dot r$、$D=dt/d\nu=r^2/H$ とする。

$$s'=-u+Da_t,\quad u'=s-\mu/H+Da_r$$
$$H'=Dr a_t$$

$a_t,a_r$ は推力加速度の成分。同次項は回転なので、右辺の外力によるずれを積算できる。

</div><div>

## 上限の計算と確認

$B$ は $|H-H_0|$、$E$ は無推力時の横方向速度 $s_c$ との差の上限。$s_c>E$ を検査する。

$$r\le\frac{H_0+B}{s_c-E}$$

| 角度の分割数 | Sundman終端 [km] | 螺旋34区間後 [km] |
|--:|--:|--:|
| 1 | 28,621 | 10,962 |
| 2 | 28,577 | 10,962 |
| 4 | 28,557 | 10,962 |

</div></div>

> 多倍長の256 bitと384 bitで結果を照合した。区間演算による厳密保証は行っていない。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-angular-bounds.jl#L13-L59">上限と自己整合性 13–59行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/85c1378a12d7087132c243820306a7161172a6bf/docs/review/2026-12-12-phases/check-angular-bounds.jl#L61-L102">検算 61–102行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/dynamics/TwoBodySundmanPropagator.jl#L30-L35">角度変換 30–35行</a>　　導出　README.md</div>

---

<!-- _class: compact even tight smalltext -->

###### 36　適用条件と検証範囲

# 目的に合わせて解法を選び、終了状態と物理量を確認する

単一弧のHDDPと多点シューティング法で、境界条件と時間の扱いが異なる。

<div class="pair"><div>

## 検証した範囲

| 検証項目 | 通過数 |
|:--|--:|
| Juliaパッケージ全体 | **1,545 / 1,545** |
| MSJL読込・推力計算 | 266 / 266 |
| 解析解・伝播方向・出力 | 210 / 210 |
| 独立微分・2例 | 29 / 29 |
| 従来の低推力数値例 | 612 / 612 |

楕円軌道と半径上限は計141項目が通過。

</div><div>

## 結果を使う前に

**単一弧**　固定時間で前進する例は `run-msjl.jl` から実行する。

**複数弧**　`run-phases.jl` は共通の慣性系・中心天体を使う二体問題を扱う。7成分の連続性を課す。

**未対応**　天体暦に依存する目標、多天体摂動、フライバイや質量投棄による状態の跳びは含まない。

</div></div>

> 未収束の初期推定もある。再利用前に終了状態、物理単位の残差、質量収支、推力上限を確認する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/scripts/run-msjl.jl#L4-L24">run-msjl.jl 4–24行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/scripts/run-phases.jl#L3-L25">run-phases.jl 3–25行</a>　　再現手順　data/msjl/phases/README.md　　検証記録　README.md</div>
