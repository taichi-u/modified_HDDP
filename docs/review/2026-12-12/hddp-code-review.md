---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: modified_HDDP のコード検証
description: Julia 1.12.6 で再現した14件の問題と修正方針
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
  section:not(.cover) .refs{font-size:14px}
  section:not(.cover) .refs a{white-space:nowrap}
  section:not(.cover) .pair>div>p:has(img){margin:0!important}
  section:not(.cover) .pair>div>*:first-child{margin-top:0!important}
  section:not(.cover) .pair>div>*:last-child{margin-bottom:0!important}
  section:not(.cover) .pair>div p{line-height:1.45}
  section {background:#fff; color:#17334b; font-family:'Yu Gothic','Meiryo',sans-serif; font-weight:500; font-size:24px; line-height:1.49; padding:40px 62px 60px; justify-content:flex-start; letter-spacing:0; }
  h1,h2,h3,h6,p,ul,pre,table,blockquote{margin:0}
  h6{font-size:19px;color:#006f70;font-weight:700;letter-spacing:.035em;margin:0 0 7px}
  h1{font-size:42px;letter-spacing:-.025em;color:#102e4a;line-height:1.32;margin:0 0 11px;font-weight:700}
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
  section.cover h1{font-size:68px;line-height:1.27;color:white;letter-spacing:-.025em;margin:0 0 22px}
  section.cover h6{font-size:27px;color:#8edbd5;margin:0 0 24px}
  section.cover h1+p{font-size:30px;line-height:1.55;color:#e5f3f6;margin:0 0 68px}
  section.cover em{font-size:21px;font-weight:500;font-style:italic;color:#a8c9d6}
  section.overview td,.overview th{padding:10px 15px}
  section.overview table{font-size:22px}
  section.wider .pair{grid-template-columns:minmax(0,1.35fr) minmax(0,1fr);column-gap:36px}
  section.even .pair{grid-template-columns:minmax(0,1fr) minmax(0,1fr)}
  section.codewide pre{font-size:20px}
  section.onlytable table{margin-top:18px}
  section.onlytable td{padding:14px 16px}
  section.onlytable th{padding:13px 16px}
  section.onlytable table+p{font-size:22px;color:#36546b;margin-top:20px}
---
<!-- _class: cover -->
<!-- _paginate: false -->

###### modified_HDDP

# HDDPソルバーのコード検証

Juliaで再現した14件の問題と修正方針

*2026年12月12日　　main　d4c3f39*

<!-- 状態差分と収束判定を中心に、どの値を観測すれば不具合を見つけられるかを説明する。 -->

---
<!-- _class: overview -->

###### 調査結果と掲載ページ

# 既存テストが通っても、制約違反を見逃す

Julia 1.12.6で既存テスト41件がすべて成功した。返却軌道の検査と個別実験で14件の問題を確認した。

| 掲載ページ | 検証対象 | 主な観測結果 |
|:--|:--|:--|
| 3–4 | F01　状態差分 | 更新前後の差のノルムは39.83、保存値は0 |
| 5–6 | F02　終端制約 | 残差が許容値の*100倍*でも `:solved` を返す |
| 7 | F03　入力上限 | 上限0.8に対し、最大入力は*0.8944* |
| 8–10 | F04、F05、F12　信頼領域 | 解の取りこぼしと非有限値の誤判定 |
| 11–14 | F11、F06、F08、F13　軌道と入力 | 積分中断、初期値の変化、ゼロ除算 |
| 15–18 | F07、F09、F10、F14　入出力と終了処理 | 入力の欠落、反復回数のずれ、例外 |

> **調査範囲**　19ページに修正の優先順、20ページに再現手順を掲載。F10以降の5件は今回の追加分。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L268-L278">HybridDifferentialDynamicProgramming.jl 268–278行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L20-L34">runtests.jl 20–34行</a>　　再現 52–202行</div>

<!-- 対象は非公開リポジトリtaichi-u/modified_HDDPのmain。F01からF09の識別子は10月の調査と対応する。追加の24検証項目は明示した挙動を確認するためのもの。 -->


---

###### F01　状態差分

# 旧軌道を先に上書きするため、保存する差分がゼロになる

標準の線形二次レギュレータ（LQR）に付属の初期値と設定を使い、最初の更新を計測した。

<div class="pair">
<div>

![第1状態の更新量は約10まで変化するが保存値は全点で0](assets/increment.svg)

</div>
<div>

## 本体の322–323行

```julia
traj.x_all .= traj_new.x_all
Δx_all .= traj_new.x_all .- traj.x_all
```

上書き後、各要素が有限なら $X^+-X^+=0$ になる。

$$
\|X^+-X\|_F\approx39.83,\quad
\|\Delta X_{\mathrm{saved}}\|_F=0
$$

ノルムは全状態と全時点から計算した。

</div>
</div>

> **修正案**　先に差分を計算し、その後で新軌道をコピーする。更新を棄却したときは参照軌道を保つ。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L318-L329">HybridDifferentialDynamicProgramming.jl 318–329行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/data/lqr_config001.toml#L7-L15">lqr_config001.toml 7–15行</a>　　再現 19–27、53–64行</div>

<!-- Xは更新前、X⁺は採用する候補。計測用コピーと通常のsolveで返却状態と終了判定が一致した。実測ノルムは39.82767612467692。 -->


---

###### F01　後退計算への影響

# 差分がゼロだとフィードバックゲインを抑えられない

後退計算は、前回の状態変化に対するフィードバック量が大きいとき、ゲイン $\beta_k$ を縮小する。

<div class="pair">
<div>

![後退計算の倍率は現行で1、実測差分を入れた試算では第2区間以降で1未満](assets/gain.svg)

</div>
<div>

## 135行のゲイン倍率

$$
c_k=C\|\alpha_k+\varepsilon\mathbf{1}\|_2
$$
$$
r_k=\frac{c_k}{\max(c_k,\|\beta_k\Delta x_k\|_2)}
$$

$c_k>0$ かつ $\Delta x_k=0$ なら常に $r_k=1$。同じ補正前のゲインに実測差分を入れると、**39区間中38区間**で $r_k<1$ となる。

この例は次の判定で収束する。最終軌道への影響は未測定。

</div>
</div>

> **影響範囲**　前進計算の `dx` は候補と参照軌道から別に計算する。前進時のフィードバックは残る。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L135-L137">backward_sweep.jl 135–137行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/forward_sweep.jl#L45-L48">forward_sweep.jl 45–48行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L268-L273">HybridDifferentialDynamicProgramming.jl 268–273行</a>　　再現 34–49、65–69行</div>

<!-- Cは1000、εは10のマイナス20乗。図は2回目の後退計算を観測し、元のゲインを変えず倍率だけを試算した。最小倍率は3.74×10のマイナス14乗。 -->


---

###### F02　終端等式制約

# 符号付きの和は、負の残差も正負の相殺も見逃す

標準LQRの残差は $\psi=x_f-x_{\rm target}$。本体272行は、収束条件の一つとして残差の和を調べる。

<div class="pair">
<div>

![許容値で正規化した平面では、和が認める半平面と成分別の正方形が異なる](assets/region.svg)

</div>
<div>

## 現行の実行可能性判定

```julia
sum(costs.ψ_constr) < option.tol_feasible
```

許容値を $\tau$ とすると、図の赤い破線より下で $\psi_1+\psi_2<\tau$ が成り立つ。赤い2点は、どちらも許容範囲を外れている。

成分ごとに同じ許容値を課すと、許容域は中央の正方形の内側になる。

$$\max_i|\psi_i|<\tau$$

</div>
</div>

> **修正案**　有限性と最大絶対値を確認する。許容幅が異なる場合は $\max_i (|\psi_i|/\tau_i)<1$ を使う。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L270-L278">HybridDifferentialDynamicProgramming.jl 270–278行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L241-L244">model_lqr.jl 241–244行</a>　　再現 71–96行</div>

<!-- 収束には予測変化の絶対値が小さいことと後退計算の成功も必要。図は実行可能性の条件だけを示す。絶対値を和の外に付けても相殺は防げない。 -->


---
<!-- _class: onlytable -->

###### F02　LQRでの比較実験

# 許容値の100倍の残差を残したまま、収束と判定した

初期入力を全区間ゼロとし、既定の許容値 $\tau=10^{-10}$ で `solve` を実行した。値は終端残差の最大絶対値。

| 初期状態 $x_0$ | 現行の判定回数 | 現行の残差 | 判定式を変更した場合 |
|:--|--:|--:|--:|
| $(-10^{-8},0)$ | 1回 | *$1.00\times10^{-8}$* | $1.86\times10^{-25}$ |
| $(+10^{-8},0)$ | 2回 | $1.86\times10^{-25}$ | $1.86\times10^{-25}$ |
| $(6.85\times10^{-8},-10^{-8})$ | 1回 | *$1.00\times10^{-8}$* | $3.39\times10^{-25}$ |

3例とも現行の戻り値は `:solved`。最下段の終端残差は約 $(10^{-8},-10^{-8})$ で、履歴に残った和は $2.32\times10^{-23}$ まで小さくなる。

> **比較条件**　本体272行の和だけを無限大ノルムに替えた検証版では、3例とも2回目の判定で許容値を満たした。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L155-L156">HybridDifferentialDynamicProgramming.jl 155–156行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L271-L278">HybridDifferentialDynamicProgramming.jl 271–278行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L339-L339">339行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L356-L356">356行</a>　　再現 28–33、71–96行</div>

<!-- 判定回数はtraceのcost記録数。負の例では予測変化が約マイナス1.00×10のマイナス12乗で、後退計算も成功。比較版でも記録処理は元のままなので、表の値は返却軌道から再計算した。 -->


---

###### F03　制約付きLQR

# 入力上限0.8を指定しても、最大値は0.8944になる

既存テストと同じく前進時の飽和を無効にすると、39区間中10区間で入力の絶対値が上限を超える。

<div class="pair">
<div>

![制約付きLQRの入力は初めと終わりの各5区間で0.8を上回る](assets/controls.svg)

</div>
<div>

## 上限の定義が一致しない

モデルの205行は $g(u)=u^2-T$ とする。前進時の飽和は入力の大きさを $T$ に制限する。

$$
g(u)\le0\ \Longrightarrow\ |u|\le\sqrt{T}
$$

$T=0.8$ では $\sqrt{T}\approx0.8944$。実測の最大値は設定より *11.8%* 大きい。既存テストは目的値や終端制約を調べるが、最大入力を確認しない。

</div>
</div>

> **修正案**　$T$ を上限とし、制約を $u^2-T^2\le0$ に統一する。DoubleIntegratorも同じ式を使う。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L16-L16">model_lqr.jl 16行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L204-L206">model_lqr.jl 204–206行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/forward_sweep.jl#L50-L52">forward_sweep.jl 50–52行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_double_integrator.jl#L107-L108">model_double_integrator.jl 107–108行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L25-L34">runtests.jl 25–34行</a>　　再現 98–106行</div>

<!-- 既存テストと同じ目的値14.467425073837656とsolvedを得た。既存のgの最大値は約1.11×10のマイナス16乗。制約式を変えた後は解と目的値の基準も再計算する。 -->


---

###### F04　信頼領域の二次計画

# 曲率がゼロだと、解があるのに行列分解に失敗する

信頼領域の二次計画（QP）は、$\|s\|_2\le\Delta$ の範囲で $q(s)=g^\top s+\tfrac12s^\top Hs$ を最小化する。

<div class="pair">
<div>

![直線q(s)=sは区間の左端で最小になる](assets/flat.svg)

</div>
<div>

## 最小固有値が0の例

$H=0,\ g=1,\ \Delta=1$ なら $q(s)=s$。解は左端の **$s=-1$** で一意に定まる。

実装はコレスキー分解に失敗すると、次の値を対角に加える。

$$\lambda=-(1+10^{-3})\lambda_{\min}(H)=0$$

行列が変わらないため、再試行も失敗して `:cholesky_fail` と `NaN` を返した。

</div>
</div>

> **修正案**　正のシフトで探索を始め、半径条件と停留条件を確認する。線形問題では解析解と比較する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L31-L57">trustregion_quadprog.jl 31–57行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L91-L109">trustregion_quadprog.jl 91–109行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L86-L90">backward_sweep.jl 86–90行</a>　　再現 107–110行</div>

<!-- 1次元の反例。正のシフトを一度加えるだけで元問題の最適解になるとは限らない。一般の半正定値行列の零空間も扱う。 -->


---

###### F05　信頼領域の二次計画

# 負の曲率で得た境界解が、後退計算の更新に残らない

1区間の検証用LQRで入力コストの係数を $-0.5$ に設定した。入力0で勾配は0、曲率は $-1$ になる。

<div class="pair">
<div>

![負の放物線では境界の目的値がマイナス0.5、後退計算の更新量は0](assets/concave.svg)

</div>
<div>

## QPの解と制御更新量の差

$$
q(s)=-\tfrac12s^2,\quad |s|\le1
$$

QPは境界解 $s=1$ と補正行列 $H+\lambda I=0$ を返した。後退計算の86行は解を `_` で捨てる。

制約が非活性のとき、129行で擬似逆行列から再計算すると **$\alpha=0$**。改善方向が消える。

後続の乗数QPも失敗し、最終解は未評価。

</div>
</div>

> **修正案**　非活性時はQPが返したステップを保持する。活性時は制約を含めて境界方向を選び直す。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L69-L85">trustregion_quadprog.jl 69–85行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L86-L97">backward_sweep.jl 86–97行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L120-L131">120–131行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L160-L164">160–164行</a>　　再現 111–128行</div>

<!-- 負曲率を意図的につくった局所試験。実際のbackward_sweepでαを計測した。後続の乗数QPでbackward_failureとなったため、最終解への影響は未確定。 -->


---
<!-- _class: even -->

###### F12　信頼領域の二次計画

# 勾配がNaNでも、QPソルバーは最適と判定する

$H=1$、$\Delta=1$ で勾配に `NaN` を与えると、終了状態は `:optimal`、ステップは `[NaN]` だった。

<div class="pair">
<div>

## 37行の入力検査

```julia
if sum(isinf.(h_mat)) > 0 ||
   sum(isnan.(h_mat)) > 0
```

検査対象は `h_mat` だけ。61行で勾配からステップを求めるため、$s=-H^{-1}g$ も `NaN` になる。

</div>
<div>

## 分岐の結果

| 判定箇所 | NaNを含む条件 | 結果 |
|:--|:--|:--|
| 64行 | $\|s\|\le\Delta$ | 偽 |
| 94行 | 半径誤差が許容幅を超える | 偽 |
| 130行 | 初期の成功状態が残る | `:optimal` |

反復に入らず、無効な値を成功扱いする。

</div>
</div>

> **修正案**　入力の $H,g,\Delta$ と出力の $s$ がすべて有限かを確かめ、異常時には失敗状態を返す。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L33-L42">trustregion_quadprog.jl 33–42行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L60-L65">trustregion_quadprog.jl 60–65行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L93-L100">93–100行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L120-L130">120–130行</a>　　再現 177–181行</div>

<!-- 勾配だけがNaNとなる入力を関数に直接与えた。後段のOSQPが同じ入力を受け入れるかは検証していない。 -->


---

###### F11　二体問題の軌道伝播

# 積分が途中で止まっても、最後の点を終点に使う

二体問題で積分上限を1ステップに制限すると、伝播関数は警告の後に途中までの配列を返した。

<div class="pair">
<div>

![単位円の解析解と、時刻0.01で中断した位置の比較](assets/orbit.svg)

</div>
<div>

## 終点への到達を確認していない

$\mu=1$ の単位円軌道で、時刻1までの積分を指定した。刻みは0.01で固定した。

$$
\mathbf r(t)=(\cos t,\sin t,0)
$$

戻り値の最終時刻は *0.01*。モデルの203行は時間配列を使わず、`state_all[1:7, end]` を次状態に採用する。

実験で中断させたのは伝播関数単体。通常設定での発生頻度は未測定。

</div>
</div>

> **修正案**　積分器の終了理由と到達時刻を検査する。未到達なら、その試行を失敗として呼び出し元に伝える。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/dynamics/TwoBodyPropagator.jl#L184-L192">TwoBodyPropagator.jl 184–192行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_twobody.jl#L200-L203">model_twobody.jl 200–203行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/dynamics/TwoBodySundmanPropagator.jl#L227-L235">TwoBodySundmanPropagator.jl 227–235行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_twobody_sundman.jl#L86-L89">model_twobody_sundman.jl 86–89行</a>　　再現 170–176行</div>

<!-- maxiters=1、dt=0.01、adaptive=false。実測した位置は約(0.99995,0.01000,0)。図の点線は解析解で、計算が成功した区間を表すものではない。 -->


---

###### F06　Sundman変換と状態遷移行列

# 同じ伝播器を使うたびに、初期配列が1,100要素伸びる

状態遷移行列を計算する設定で、同じ `TwoBodySundmanPropagator` を2回呼び出した。

<div class="pair">
<div>

![初期配列は10要素から1110要素、2210要素へ伸びる](assets/growth.svg)

</div>
<div>

## 240行の代入が配列を共有する

```julia
x0_ = tbp.x0
```

242行の `append!` が、呼び出し元の初期配列に1階と2階の感度を追記する。

$$
n(j)=10+j(10^2+10^3)
$$

通常のモデルは区間ごとに新しい配列を作る。伝播器を再利用すると、入力の長さが呼び出し回数 $j$ に依存する。

</div>
</div>

> **修正案**　`copy(tbp.x0)` に追記する。2回の伝播後も元の長さが10で内容も同じことを確認する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/dynamics/TwoBodySundmanPropagator.jl#L53-L56">TwoBodySundmanPropagator.jl 53–56行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/dynamics/TwoBodySundmanPropagator.jl#L237-L253">TwoBodySundmanPropagator.jl 237–253行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_twobody_sundman.jl#L111-L116">model_twobody_sundman.jl 111–116行</a>　　再現 129–139行</div>

<!-- νの範囲を0から0.01とし、need_stm=trueで実際に積分した。軌道の数値誤差を示す実験ではない。 -->


---

###### F08　Destinyの終端制約

# 赤道面の軌道では、終端制約の分母がゼロになる

角運動量を $\mathbf h=\mathbf r\times\mathbf v$、基準面の法線を $\mathbf k$ とすると、昇交点方向は $\mathbf n=\mathbf k\times\mathbf h$ で決まる。

<div class="pair">
<div>

![分母を角運動量で割った値は軌道傾斜角0度と180度で0になる](assets/inclination.svg)

</div>
<div>

## 187行の正規化

離心率ベクトル $\mathbf e$ の射影を求める。

$$
\frac{|\mathbf e^\top\mathbf n|}{\|\mathbf n\|},
\quad \|\mathbf n\|=\|\mathbf h\||\sin i|
$$

$\mu=1$ とし、$\mathbf r=(1,0,0)$、$\mathbf v=(0,1,0)$ を与えると $\mathbf n=0$ となり、終端残差は *NaN* になった。

$\mathbf n\ne0$ でも、絶対値の引数が0を横切ると微分が不連続になり得る。

</div>
</div>

> **修正案**　赤道面での制約の意味を決め、別の幾何量で定義する。未対応なら自動微分の前に入力を拒否する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_destiny_spiral.jl#L181-L188">model_destiny_spiral.jl 181–188行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_destiny_spiral.jl#L201-L209">model_destiny_spiral.jl 201–209行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_destiny_spiral.jl#L155-L166">155–166行</a>　　再現 148–153行</div>

<!-- 傾斜角iは0度から180度。図は角運動量が非零の場合の分母を示している。微小値を分母に足すだけでは昇交点の意味を定められない。 -->


---
<!-- _class: even -->

###### F13　前進計算と入力飽和

# 入力と上限がともにゼロだと、次の状態がNaNになる

推力を使えない区間を想定して `max_thrust=0` とし、初期入力も0にして前進計算を呼び出した。

<div class="pair">
<div>

## 現行の飽和処理

$$
u_{\rm sat}=u\min\left(1,\frac{T}{\|u\|_2}\right)
$$

上限 $T$ と入力ノルムがともに0なら、比は $0/0$。第1区間の入力が `NaN` となり、次状態の2成分も `NaN` になった。

</div>
<div>

## ゼロ入力を保つ分岐

```julia
n = norm(u)
if n > T
    u .*= T / n
end
```

$T\ge0$ を事前に検査すれば、除算する場合は必ず $n>0$ になる。$T=0$ かつ $u=0$ なら、何もせず0を保つ。

</div>
</div>

> **確認点**　ゼロ上限を許す場合は入力0と非ゼロの両方を試す。許さない場合はモデルの初期化時に明示する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/forward_sweep.jl#L45-L55">forward_sweep.jl 45–55行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L26-L37">model_lqr.jl 26–37行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L148-L152">148–152行</a>　　再現 182–193行</div>

<!-- is_saturated=trueでの前進関数単体の試験。通常の正の上限で同じ現象が起きたという意味ではない。 -->


---
<!-- _class: wider -->

###### F07　軌道データの生成

# タイトルを省くと、未定義の変数を参照する

`generate_trjdata` は計算結果から再最適化用のデータを作る。引数の省略時だけ例外が起きる。

<div class="pair">
<div>

## 53行の既定値

```julia
title="HDDP solution: " * file_trjdata
```

関数に `file_trjdata` という引数はなく、モジュール内にも定義がない。Juliaが既定値を評価した時点で `UndefVarError` が発生する。

ファイルに保存する別の関数は `file_name` からタイトルを作り、明示的に渡している。

</div>
<div>

## 同じ計算結果での比較

| 呼び出し条件 | 観測結果 |
|:--|:--|
| タイトルを省略 | *UndefVarError* |
| `title="demo"` を指定 | 生成に成功 |

既存の再最適化テストはタイトルを指定するため、この例外を検出できない。

</div>
</div>

> **修正案**　既定値に固定文字列を使う。ファイル名を含める処理は、名前を受け取る保存関数に任せる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/util/util_io.jl#L47-L54">util_io.jl 47–54行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/util/util_io.jl#L87-L89">util_io.jl 87–89行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L73-L76">runtests.jl 73–76行</a>　　再現 140–147行</div>

<!-- エラーの種類と変数名、明示したタイトルの一致を確認した。保存関数はソースで確認した。 -->


---
<!-- _class: even -->

###### F09　複数フェーズの入力

# 2フェーズを渡しても、計算には第1フェーズしか使わない

39区間のLQR入力を複製し、第2フェーズの初期状態だけを $(23,45)$ に変更した。

<div class="pair">
<div>

## 入力から出力までのフェーズ数

| 処理 | 実測値 |
|:--|--:|
| TOMLと同じ形式の入力 | 2フェーズ |
| `prob.m_phase` | 2 |
| `prob.n_stage` | 39区間 |
| 再出力の `phase` | *1フェーズ* |

</div>
<div>

## 第2フェーズの情報が消える理由

77–80行で、初期状態、入力列、乗数、静的パラメータのすべてを `phase[1]` から読む。98行はフェーズ数だけを保存する。

$$
X_{(1,2)}=X_{(1)},\qquad U_{(1,2)}=U_{(1)}
$$

単一フェーズ時と状態列、入力列が完全に一致した。入力を無視したという通知もない。

</div>
</div>

> **修正案**　単一フェーズ仕様なら、読み込み時に件数を検査して複数フェーズの入力を明示的に拒否する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L75-L102">HybridDifferentialDynamicProgramming.jl 75–102行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/util/util_io.jl#L57-L67">util_io.jl 57–67行</a>　　再現 154–164行</div>

<!-- 複数フェーズの最適化を実装する場合は、区間の連結条件とデータの保存形式も別途定義する。 -->


---
<!-- _class: even -->

###### F10　反復上限での終了

# 1回更新して上限に達すると、反復回数が0と表示される

付属のLQR設定で `max_minor_iter=1` に変更した。1回目の更新を採用した直後にループを抜ける。

<div class="pair">
<div>

## 実行時に表示した値

```text
1   UPDATED
Status: forward_success
Iterations: 0
```

`:forward_success` は直近の試行を採用したことを示す。収束を確認する次の判定までは進んでいない。

</div>
<div>

## 373行の計算式

$$
N_{\mathrm{shown}}=\operatorname{length}(\mathrm{trace.cost})-1
$$

収束時は更新を伴わない最後の記録が1件増える。上限で終わるとその記録がないため、一律に1を引くと過少になる。

今回は履歴が1件なので、表示は $1-1=0$ になる。

</div>
</div>

> **修正案**　更新試行数と採用回数を別に数え、上限到達時には専用の終了状態を返す。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L249-L251">HybridDifferentialDynamicProgramming.jl 249–251行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L272-L283">HybridDifferentialDynamicProgramming.jl 272–283行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L337-L342">337–342行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L363-L381">363–381行</a>　　再現 165–169行</div>

<!-- trace.costは説明用の表記。実際にはlength(trace[:cost])を参照する。再現コードは表示も有効にしている。 -->


---
<!-- _class: even -->

###### F14　最初の反復での異常終了

# 履歴が空のとき、結果を表示すると例外が起きる

最初の後退計算が失敗し、信頼領域の半径が下限に達している場合を試した。

<div class="pair">
<div>

## 履歴を作る前にループを抜ける

311–314行で `:trust_region_failed` を設定し、そのまま `break` する。この時点では `:cost` のキーがまだない。

```julia
length(trace[:cost]) - 1
last(trace, :cost)[2]
```

373行の履歴参照で処理が止まる。

</div>
<div>

## 表示設定だけを変えた結果

| `is_silent` | 呼び出し元が受け取るもの |
|:--|:--|
| `true` | `:trust_region_failed` |
| `false` | *KeyError* |

再現条件は $c_u=0,\ c_{xf}=(0,0)$ とし、信頼領域の初期半径と下限をともに $10^{-8}$ とした。

</div>
</div>

> **修正案**　履歴が空なら終了理由だけを表示する。表示の有無にかかわらず同じ失敗状態を返す。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L311-L315">HybridDifferentialDynamicProgramming.jl 311–315行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L366-L381">HybridDifferentialDynamicProgramming.jl 366–381行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L53-L57">trustregion_quadprog.jl 53–57行</a>　　再現 194–202行</div>

<!-- F04で示した曲率ゼロを利用して初回の後退計算失敗を誘発。診断出力が元の失敗状態の受け取りを妨げている。 -->


---
<!-- _class: overview -->

###### 修正方針

# まず返却された解が制約を満たすかを検査する

誤った解を成功と判断する影響を重視し、次の順で修正と回帰テストを進める。

| 順位 | 対象 | 修正後の合格条件 |
|:--:|:--|:--|
| 1 | F02、F03　制約判定 | 返却軌道から再計算した終端残差と最大入力が許容範囲内にある |
| 2 | F01　状態差分 | 採用時に新旧軌道の差を保存し、棄却時は参照軌道を保持する |
| 3 | F04、F05、F12　QP | 境界の最小値を求め、NaNを含む解で成功を返さない |
| 4 | F11、F06、F08、F13　伝播 | 終点到達と初期値の不変性を確認し、特異な入力を検出する |
| 5 | F07、F09、F10、F14　入出力 | 引数省略、複数フェーズ、上限到達、初回失敗を正しく扱う |

> **テスト上の注意**　上限式を変えると最適値も変わり得る。目的値の基準を更新する前に、制約違反を調べる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L25-L34">runtests.jl 25–34行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L70-L89">runtests.jl 70–89行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L270-L278">HybridDifferentialDynamicProgramming.jl 270–278行</a>　　再現 52–202行</div>

<!-- 優先順は標準の入力や既存テストに近い条件で返却値が誤る場合を先にするという判断。修正後の実ミッションの性能は調べていない。 -->


---
<!-- _class: codewide -->

###### 検証条件と再現手順

# Juliaで14件の問題を再現する

2026年12月12日、Windows上のJulia 1.12.6で `taichi-u/modified_HDDP` の `main`（`d4c3f39`）を検証。

## 依存関係を解決したリポジトリ直下で実行

```text
julia --startup-file=no --compiled-modules=no --pkgimages=no --project=. docs/review/2026-12-12/reproduce.jl
```

| 検証 | 結果と読み方 |
|:--|:--|
| 既存テスト 41件 | すべて成功。乱数シードは20261005。標準の最適化と微分の確認を含む |
| 個別検証 24項目 | 14件の問題と比較条件を確認。個別検証の成功には不具合の再現を含む |
| 計測と比較 | F01はメモリ上のコピーで計測。F02の比較版は272行の判定式だけを変更 |

> **付属ファイル**　各ページの「再現」は `reproduce.jl` の行番号。測定値は `observations.toml` に収録。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L149-L156">HybridDifferentialDynamicProgramming.jl 149–156行</a>　 <a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L7-L36">runtests.jl 7–36行</a>　　再現 1–51行</div>

<!-- Juliaプロジェクトの依存関係が必要。再現コードは実験用に同一プロセス内で関数を追加するため、独立したプロセスでの実行を推奨。F01の行番号はコミット固定で、実装修正後にそのまま適用する用途には向かない。 -->
