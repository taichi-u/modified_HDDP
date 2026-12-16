---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの修正と数値検証
description: 14件の修正と、元の解・解析解に対する比較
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
  section.cover h1{font-size:68px;line-height:1.27;color:white;letter-spacing:-.025em;margin:0 0 22px}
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
---
<!-- _class: cover -->
<!-- _paginate: false -->

###### modified_HDDP

# HDDPの修正と数値検証

14件の修正を、元の計算結果と解析解で確かめる

*2026年12月12日　　Julia 1.12.6　　比較元 d4c3f39*

<!-- 修正前の確認には main の d4c3f39 と同一のソースを使った。各ページの行番号は修正後。 -->

---
<!-- _class: compact -->

###### 検証結果

# 入力上限を守る解を得て、終端制約の見逃しを解消した

制約付きLQRでは前進時の飽和を無効にし、ソルバーが返した39区間の入力を直接比較した。

<div class="pair">
<div>

![39区間の入力を上限と比較した折れ線図](assets/limit.svg)

</div>
<div>

## 同じ入力データでの比較

| 指標 | 修正前 | 修正後 |
|:--|--:|--:|
| 最大入力 | *0.8944* | **0.8000** |
| 上限を超えた区間 | *10* | **0** |
| 目的値 | 14.4674 | 14.8451 |

許容誤差は $10^{-10}$。修正後の目的値は、上限0.8を守る解析解と一致した。

</div>
</div>

> **別の検証例**　終端残差が許容値の100倍でも収束していた例は、修正後の2回目の判定で許容値を満たした。

<div class="refs">model_lqr.jl 198–201行　　HybridDifferentialDynamicProgramming.jl 282–285行　　runtests.jl 26–42行</div>

<!-- 上限からの差が1e-10を超える区間を違反と数える。標準LQRの負の終端残差は別の検証条件で、6ページに数値を示す。 -->

---
<!-- _class: overview -->

###### 比較方法

# 修正を6段階に分け、毎回同じ4ケースを解いた

各段階で収束状態、目的値の再計算、運動方程式との一致を確認した。回帰テストは累計で示す。

| 段階 | 修正と検証の対象 | 4ケースの比較 | 回帰テスト |
|:--|:--|--:|--:|
| 1 | F01・02・07・09・10・14　軌道、収束、入出力、終了 | 12 / 12 | 31 / 31 |
| 2 | F03・13　入力上限と飽和処理 | 12 / 12 | 46 / 46 |
| 3 | F04・05・12　二次計画と後退計算 | 12 / 12 | 95 / 95 |
| 4 | F06・08・11　軌道伝播と終端の幾何条件 | 12 / 12 | 127 / 127 |
| 5 | 更新棄却、境界方向、微分不能点の確認 | 12 / 12 | 140 / 140 |
| 6 | 軌道全体の再計算と再最適化の確認 | 12 / 12 | 159 / 159 |

> **比較条件**　標準LQR、制約付きLQR、二重積分器、その再最適化。各段階の測定値は `stages.csv` に収録。

<div class="refs">regressions.jl 3–227行　　runtests.jl 8–44、78–98行　　stages.csv　段階0が修正前</div>

<!-- 各段階でモジュールを読み直した。回帰テストと4ケースの比較は一部重なる。検査数の単純合計で評価しない。 -->

---
<!-- _class: compact -->

###### F01　状態差分と後退計算

# 旧軌道を上書きする前に、採用した変化量を保存する

標準LQRの最初の更新では、全状態・全時点にわたる差分のフロベニウスノルムが0から39.8277に変わった。

<div class="pair">
<div>

![修正前のゼロと修正後の第1状態の変化量](assets/step.svg)

</div>
<div>

## 旧322–323行の代入順を変更

```julia
delta .= candidate .- reference
reference .= candidate
```

後退計算では、$\|\beta_k\Delta x_k\|_2$ が上限を超えたときだけゲインを縮小する。旧実装では差が消え、縮小できなかった。

実測した差分ノルムを `:state_step` に保存する。棄却時には参照軌道を変えない。

</div>
</div>

> **結果**　標準LQRは前後とも1回で更新を完了。修正前後での状態の最大差は $3.89\times10^{-13}$ だった。

<div class="refs">HybridDifferentialDynamicProgramming.jl 108–112、335–347行　　backward_sweep.jl 178–184行　　regressions.jl 9–23、194–201行</div>

<!-- 初期入力は全区間でゼロ。図の修正後の系列は返却軌道から再計算した。保存値との一致は全要素の単体テストと実際の更新ノルムで確認した。 -->

---
<!-- _class: compact -->

###### F02　終端等式制約

# 負の残差と正負の相殺を、最大絶対値で検出する

本体の旧272行では、符号付きの和が小さいだけで終端制約を満たすと判定していた。

<div class="pair">
<div>

![和が認める領域と新しい最大絶対値の領域](assets/region.svg)

</div>
<div>

## 許容値を $\tau$ とした判定領域

赤い破線の下側は旧条件 $\psi_1+\psi_2<\tau$ を満たす。負の残差や、互いに打ち消す2成分も通過する。

$$
\|\psi\|_\infty=\max_i|\psi_i|<\tau
$$

新条件を満たすのは中央の正方形の内側。非有限値を除外し、履歴と最終表示も同じ指標にそろえた。

</div>
</div>

> **収束条件**　終端残差に加え、後退計算の成功、予測変化の大きさ、入力上限を確認する。

<div class="refs">HybridDifferentialDynamicProgramming.jl 281–295、353–365、384行　　regressions.jl 25–36行</div>

<!-- 2つの点は模式例で、次ページの実験は許容値の100倍の残差を与える。 -->

---
<!-- _class: onlytable -->

###### F02　標準LQRでの反例

# 正負が相殺する例も、2回目の判定で許容値を満たした

初期入力をすべてゼロにし、既定の許容値 $\tau=10^{-10}$ で返却軌道の最大絶対残差を計算した。

| 初期状態 | 修正前 | 修正後 | 判定回数 |
|:--|--:|--:|--:|
| $(-10^{-8},0)$ | *$1.00\times10^{-8}$* | $1.08\times10^{-24}$ | 1 → 2 |
| $(+10^{-8},0)$ | $1.86\times10^{-25}$ | $1.08\times10^{-24}$ | 2 → 2 |
| $(6.85\times10^{-8},-10^{-8})$ | *$1.00\times10^{-8}$* | $1.65\times10^{-24}$ | 1 → 2 |

最下段では旧実装の残差が約 $(10^{-8},-10^{-8})$。和は $2.32\times10^{-23}$ まで小さくなり、違反が見えなくなっていた。

> **比較結果**　正の残差だけを与えた対照例も2回で収束した。3例すべてで最大絶対残差は許容値を十分に下回る。

<div class="refs">HybridDifferentialDynamicProgramming.jl 281–295行　　regressions.jl 25–36行　　compare.jl　符号と相殺の比較</div>

<!-- 制約判定はモデル側ではなくsolve本体にある。初期値ファイルだけを読み、tol_feasibleの設定ファイルは使わない。 -->

---
<!-- _class: even compact -->

###### F03　入力の上限と解析解

# 入力上限を二乗して、制約式と飽和処理の意味をそろえた

旧式 $u^2-T\le0$ では $|u|\le\sqrt T$ となる。モデルが指定する振幅の上限は $T=0.8$。

<div class="pair">
<div>

## 39区間の最小二乗問題

制約を $u_k^2-T^2\le0$ に修正した。終端の位置と速度から、次の2式を得る。

$$
\sum_k u_k=0,\quad
0.0375\sum_k(20-k)u_k=10
$$

費用 $\sum_k u_k^2$ を最小にする入力列は中央を境に反対称になる。

</div>
<div>

## 独立に求めた参照入力

$$
u_k^*=\mathrm{clip}\big(c(20-k),-T,T\big)
$$

両端の各8区間が上限に達する。位置条件に代入すると $c\approx0.06745718$ となり、$11c<T<12c$ も満たす。

実装と解析解の最大入力差は $10^{-14}$ 未満だった。

</div>
</div>

> **テスト変更**　旧目的値と反復5回の固定判定を、全39入力・目的値・上限・終端残差の検査に変更した。

<div class="refs">model_lqr.jl 198–201行　　forward_sweep.jl 8–12行　　runtests.jl 26–42行</div>

<!-- kは1から39。最適性条件より飽和していない入力は区間番号の一次式となる。二重積分器もLQRの制約式を使う。 -->

---
<!-- _class: even compact -->

###### F13　入力飽和

# 入力と上限がどちらもゼロのときは、除算しない

上限がゼロの区間は入力をゼロに保つ。負の上限や非有限の上限はモデルの初期化時に拒否する。

<div class="pair">
<div>

## 旧処理で発生したゼロ除算

$$
u_{\mathrm{sat}}=u\min(1,T/\|u\|_2)
$$

$T=0$ かつ $u=0$ のときに $0/0$ が生じ、次の状態の2成分にも `NaN` が伝わった。

修正後は $\|u\|_2>T\ge0$ のときだけ、入力を上限まで縮小する。

</div>
<div>

## 修正後の出力

| 入力 | 上限 | 出力 |
|:--|--:|--:|
| 0 | 0 | **0** |
| 1 | 0 | **0** |
| 0.1 | 1 | 0.1 |
| $(3,4)$ | 1 | $(0.6,0.8)$ |

ゼロ上限の2例では、39区間すべてで入力がゼロとなり、全状態が有限値だった。

</div>
</div>

> **確認点**　前進時の飽和を無効にした場合も、収束を宣言する直前に入力の大きさを検査する。

<div class="refs">forward_sweep.jl 3–21、70–72行　　model_lqr.jl 39行　　model_twobody.jl 50行　　regressions.jl 75–96行</div>

<!-- 上限は振幅で、単一入力なら絶対値、多次元入力なら2ノルム。 -->

---
<!-- _class: compact -->

###### F04　信頼領域の二次計画

# 曲率ゼロの問題でも、境界の最小値を求められる

二次計画（QP）では $q(s)=g^\top s+\tfrac12s^\top Hs$ を $\|s\|_2\le\Delta$ の範囲で最小化する。

<div class="pair">
<div>

![曲率ゼロで線形の目的関数は左端で最小](assets/flat.svg)

</div>
<div>

## 旧処理は同じ分解を繰り返した

$H=0$ では最小固有値に比例する補正も0であり、コレスキー分解に再び失敗した。

新処理は固有ベクトルの座標で、次の式を満たすシフト $\lambda$ を求める。

$$(H+\lambda I)s=-g$$

$g=1,\ \Delta=1$ なら $\lambda=1$。解は左端の **$s=-1$** になる。

</div>
</div>

> **確認点**　平坦な方向に勾配がなければ内点解も許す。正定値の問題は従来のニュートン法で解く。

<div class="refs">trustregion_quadprog.jl 29–67、71–119行　　regressions.jl 98–119行</div>

<!-- 必要なシフトはステップのノルムが単調に減ることを使って二分探索する。 -->

---
<!-- _class: compact -->

###### F05　負の曲率と後退計算

# QPが選んだ境界方向を、制御更新に残す

1区間のLQRで入力コストの係数を $-0.5$ に設定し、入力0から始めた。勾配は0、曲率は $-1$ となる。

<div class="pair">
<div>

![修正前のゼロ更新と修正後の境界解の違い](assets/hard.svg)

</div>
<div>

## 擬似逆行列から解を作り直さない

$$q(s)=-\tfrac12 s^2,\quad |s|\le1$$

補正後の行列は0となる。旧処理は擬似逆行列を使った再計算で $\alpha=0$ に戻していた。

修正後は制約が非活性ならQPの解を使う。特異な場合は反対側の境界も調べ、必要なら活性制約に沿った方向で解き直す。

</div>
</div>

> **実測**　後退計算は成功し、$|\alpha|=1$ となった。局所目的値は0から $-0.5$ に低下した。

<div class="refs">backward_sweep.jl 9–35、116、143–174行　　regressions.jl 129–152行</div>

<!-- 活性な線形制約の法線成分を固定し、その零空間で残りの半径を使う。局所二次モデルと後退計算のテストであり、軌道全体の大域最適性は主張しない。 -->

---
<!-- _class: even compact -->

###### F12　非有限値の検査

# 無効な入力から最適解を返す経路を閉じた

旧処理は行列 $H$ だけを検査していた。勾配が `NaN` だと反復条件が偽になり、初期状態の `:optimal` が残った。

<div class="pair">
<div>

## 新しい判定順

1. $H$、$g$、$\Delta$ の有限性を確認する。
2. $\Delta>0$ を確認する。
3. 補正行列と解の有限性を確かめる。

失敗した場合は後退計算を止め、そのステップを制御更新に使わない。

</div>
<div>

## 反例と対照例

| 入力条件 | 修正後 |
|:--|:--|
| 勾配が `NaN` | `:inf_nan` |
| 行列または半径が無限大 | `:inf_nan` |
| 半径が0または負 | `:invalid_radius` |
| $H=1, g=3, \Delta=1$ | $s=-1$ |

正負の無限大と `NaN` を個別に検査した。

</div>
</div>

> **回帰テスト**　1次元と2次元の問題で、解の半径、停留条件、補正後の行列の最小固有値を検査した。

<div class="refs">trustregion_quadprog.jl 29–37、46–66、113–119行　　backward_sweep.jl 116–120行　　regressions.jl 98–128行</div>

<!-- 異常入力を意図的に渡して各戻り値を検査した。 -->

---
<!-- _class: compact -->

###### F06　Sundman変換と状態遷移行列

# 初期配列を変えず、感度計算の作業領域を毎回作る

状態遷移行列（STM）を求める設定で、同じ伝播器を使って連続して2回積分した。

<div class="pair">
<div>

![旧版の配列は伸びるが修正版の元配列は10要素にとどまる](assets/initial.svg)

</div>
<div>

## 共有配列への追記を廃止

代入だけでは配列が共有される。旧処理は元の10要素に、呼び出すたびに1階・2階感度を追記していた。

$$10 + 10^2 + 10^3 = 1{,}110$$

修正後はこの1,110要素を毎回別に確保する。元の配列は長さ10のままで、値も変わらない。

</div>
</div>

> **再現性**　2回分の状態列、1階感度、2階感度はすべて一致した。通常の二体問題でも同じ検査を行った。

<div class="refs">TwoBodySundmanPropagator.jl 237–250行　　TwoBodyPropagator.jl 195–207行　　regressions.jl 154–176行</div>

<!-- 同じ積分条件で得た配列を要素ごとに比較した。 -->

---
<!-- _class: even compact -->

###### F11　積分の途中終了

# 指定した終点まで到達した結果だけを使う

以前は時刻1を指定した積分が0.01で止まっても、最後に保存された状態を次の区間に渡していた。

<div class="pair">
<div>

## 伝播関数での検査

終了理由が成功を示し、最後の保存時刻が指定した終点と一致し、終端値が有限であることを確認する。

```julia
reached == target
all(isfinite, last(sol.u))
```

途中で止まった場合は `PropagationError` を送出する。

</div>
<div>

## 二体問題とSundman変換で確認

| 条件 | 修正後 |
|:--|:--|
| 単位円を0.1まで積分 | 解析解と一致 |
| 反復上限を1に制限 | 中断を検知 |
| 終点を保存しない設定 | 欠落を検知 |

STMの有無を変え、位置の誤差が $10^{-9}$ 以下であることも確認した。

</div>
</div>

> **呼び出し側**　候補の積分中断時は更新を棄却する。初期軌道を作れない場合は例外を呼び出し元に伝える。

<div class="refs">Dynamics.jl 16–25行　　HybridDifferentialDynamicProgramming.jl 303–328行　　regressions.jl 154–176行</div>

<!-- 進行中の不完全な計算を候補にしない。積分器が成功しても終端サンプルを省いた出力は拒否する。 -->

---
<!-- _class: compact -->

###### F08　DestinySpiralの終端条件

# 昇交点を定められない軌道は、微分の前に知らせる

角運動量 $\mathbf h$ と基準面の単位法線 $\mathbf k$ から作る $\mathbf n=\mathbf k\times\mathbf h$ が、分母に現れる。

<div class="pair">
<div>

![傾斜角0度と180度では昇交点を定める分母がゼロ](assets/inclination.svg)

</div>
<div>

## 赤道面とその近傍

$$
\|\mathbf n\|\le\sqrt{\epsilon_{\rm mach}}\,\|\mathbf h\|
$$

この範囲では昇交点方向が不安定になる。終端残差に `NaN` を混ぜず、`DomainError` で入力の問題を知らせる。

絶対値の引数がちょうど0のときは、関数値を返せても微分計算は明示的に止める。

</div>
</div>

> **確認点**　傾きのある通常の軌道は、元の制約式から導いた値と一致し、1階・2階微分も有限だった。

<div class="refs">model_destiny_spiral.jl 155–159、181–197、209–213行　　regressions.jl 178–192行</div>

<!-- 判定幅にはFloat64の機械イプシロンの平方根を使った。赤道面の代替制約を導入するには物理的な仕様の決定が必要。 -->

---
<!-- _class: even compact -->

###### F07・F09　軌道データの入出力

# 初期値の欠落を防ぎ、タイトルを省略しても再利用できる

再最適化に必要な初期状態と入力列が、データ生成と再読み込みを経ても変わらないことを検証した。

<div class="pair">
<div>

## F07　既定タイトル

旧処理は引数にない `file_trjdata` を参照し、タイトル省略時に例外が発生した。

| 渡した引数 | 生成したタイトル |
|:--|:--|
| 省略 | `HDDP solution` |
| `title="demo"` | `demo` |

保存関数では従来どおりファイル名を使う。

</div>
<div>

## F09　入力フェーズ数

旧処理は2フェーズを読み込むと第1フェーズだけで計算し、再出力は1フェーズだった。

| 入力数 | 修正後 |
|:--|:--|
| 0または2以上 | `ArgumentError` |
| 1 | 初期状態・入力列が一致 |

フェーズ数を配列の参照前に検査する。

</div>
</div>

> **対応範囲**　単一フェーズの仕様を明示した。複数フェーズの連結条件や最適化処理は追加していない。

<div class="refs">util_io.jl 47–67、87–89行　　HybridDifferentialDynamicProgramming.jl 75–82行　　regressions.jl 38–50行</div>

<!-- ファイル名のない生成関数にだけ固定の既定値を持たせた。 -->

---
<!-- _class: even compact -->

###### F10・F14　ソルバーの終了処理

# 更新回数と終了理由を、履歴の長さに頼らず報告する

更新の試行回数と採用回数を別に数える。最後の収束確認だけを行った回は更新試行に含めない。

<div class="pair">
<div>

## F10　更新上限が1回のとき

| 項目 | 修正前 | 修正後 |
|:--|--:|--:|
| 試行回数の表示 | *0* | **1** |
| 採用回数の表示 | なし | **1** |

初回の更新後に上限へ達すると、終了状態は `:max_minor_iter` となる。収束確認が済んだ場合だけ `:solved` を返す。

</div>
<div>

## F14　履歴のない失敗

従来は表示を有効にすると `KeyError` が元の失敗を隠していた。

現在の軌道から目的値と残差を計算し、履歴にある項目だけを参照する。

初回の後退計算を失敗させると、表示の有無にかかわらず `:trust_region_failed` を受け取れた。

</div>
</div>

> **試験条件**　曲率ゼロの旧例はQP修正で計算が進むため、別途シフト上限を0にして初回失敗を再現した。

<div class="refs">HybridDifferentialDynamicProgramming.jl 257–261、298、328–341、369–387行　　regressions.jl 52–73行</div>

<!-- 初期半径、最大半径、最小半径は1e-8。旧例と同じ入力でも表示有無による終了状態の違いがないことを検査した。 -->

---
<!-- _class: onlytable -->

###### 数値比較　目的値と反復数

# 標準LQRと二重積分器の目的値は元の許容誤差内に収まった

同一のWindows環境、Julia 1.12.6で比較した。試行回数は収束判定だけを行った最後の1回を含まない。

| ケース | 修正前の目的値 | 修正後の目的値 | 試行回数 | 終端残差の最大絶対値 |
|:--|--:|--:|--:|--:|
| 標準LQR | 14.393071762467 | 14.393071762467 | 1 → 1 | $4.10\times10^{-4}$ |
| 制約付きLQR | 14.467425073838 | **14.845076855512** | 5 → 7 | $1.64\times10^{-15}$ |
| 二重積分器 | 17.714080848643 | 17.714080848618 | 184 → 195 | $8.88\times10^{-16}$ |
| 再最適化 | 17.714080848643 | 17.714080848618 | 0 → 0 | $8.88\times10^{-16}$ |

標準LQRには付属設定の許容値 $10^{-3}$、他の3例には既定の $10^{-10}$ を使った。全例が条件を満たした。

> **反復回数**　二重積分器は11回増えた。制約付きLQRは上限の定義を修正したため、新しい解析解と比較した。

<div class="refs">before.toml　after.toml　stages.csv　　regressions.jl 203–226行　　runtests.jl 26–42、78–98行</div>

<!-- 修正によりすべてのケースで速くなるとは限らない。標準LQRの絶対目的値差は1.42e-14、二重積分器は2.51e-11。 -->

---
<!-- _class: even compact -->

###### 数値比較　返却軌道

# 全区間で次の状態を再計算し、返却値とのずれを調べた

各時点の状態と入力を運動方程式に戻し、返却された次状態と比較した。全4ケースで最大誤差は0だった。

<div class="pair">
<div>

## 軌道と目的値の検査

$$
\max_k\|x_{k+1}-f(x_k,u_k)\|_\infty
$$

さらに、各区間の費用と終端費用の和が履歴の目的値と一致することを確かめた。

$$J=\sum_{k=1}^{39}\ell(x_k,u_k)+\phi(x_{40})$$

</div>
<div>

## 修正前後の最大絶対差

| ケース | 状態 | 入力 |
|:--|--:|--:|
| 標準LQR | $3.89\times10^{-13}$ | $1.04\times10^{-12}$ |
| 制約付きLQR | 0.1083 | 0.1156 |
| 二重積分器 | $1.53\times10^{-7}$ | $4.17\times10^{-7}$ |

制約付きLQRは、上限超過を解消したことで入力列と状態列の両方が変わった。

</div>
</div>

> **再最適化**　修正後の二重積分器の解を再び与えると、追加の更新は0回で、状態列と入力列が完全に一致した。

<div class="refs">regressions.jl 203–226行　　compare.jl　before.toml　after.toml</div>

<!-- 右表は旧版と新版の差。左側で調べた運動方程式の残差とは異なる。 -->

---
<!-- _class: codewide overview -->

###### 再現手順

# テストと数値比較を別々のJuliaプロセスで再現できる

依存関係を解決したリポジトリ直下で実行する。Windowsのセキュリティ設定は変えずに検証した。

```text
julia --startup-file=no --compiled-modules=no --pkgimages=no --project=. scripts/test-windows.jl
julia --startup-file=no --compiled-modules=no --pkgimages=no --project=. docs/review/2026-12-12-fixes/compare.jl
```

| 実行対象 | 結果 | 確認内容 |
|:--|:--|:--|
| 全体テスト | **202 / 202** | 更新後の既存テスト43件と回帰テスト159件 |
| 数値比較 | **35 / 35** | 修正前の全軌道、制約付き解析解、残差の符号と相殺 |
| 図の再生成 | `figures.py` | Python 3.11以降、NumPy、Matplotlibと日本語フォントを使用 |

> **対象範囲**　数値比較は付属の4ケースと個別の反例に基づく。実ミッション全体での収束性や実行時間は未評価。

<div class="refs">scripts/test-windows.jl　　test/runtests.jl　　test/regressions.jl　　compare.jl</div>

<!-- 2つの試験には共通の検査がある。元の41件のうち、制約付きLQRの旧期待値を3項目から5項目に更新した。 -->
