---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: 4変数の低推力モデルと数値検証
description: 無推力区間の質量収支、推力履歴、二体問題とMSJLでの再現性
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
---
<!-- _class: cover -->
<!-- _paginate: false -->

###### modified_HDDP　／　低推力軌道の数値検証

# 無推力区間で質量を保つ4変数モデル

推力の大きさと3軸成分から、軌道と燃料消費を検証する

*2026年12月12日　　Julia 1.12.6　　TwoBodyProblem・TwoBodySundman・DestinySpiral*

---

<!-- _class: kicker -->

###### 01　計算結果

# 348.79日のうち、推力を止めた148.24日の質量減少は0 kg

太陽を中心とする二体問題を40等分し、全区間の初期推力をゼロにして解いた。

<div class="pair"><div>

| 計算条件・結果 | 値 |
|:--|--:|
| 初期質量 | 1,000 kg |
| 終端質量 | **603.264 kg** |
| 推力の上限 | 0.500 N |
| 無推力の区間数 | **17 / 40** |
| 反復回数 | 33 |
| 終端残差の最大絶対値 | 2.93 × 10⁻¹⁴ |

</div><div>

![同一の経過日数に対する推力の大きさ、X、Y、Z成分](assets/thrust-history.png)

</div></div>

> 上段は実推力の大きさ。下の3段は、同じ時刻における符号付きの各成分。終端残差は無次元。

<div class="refs">入力　data/twobody_traj_iniguess001.toml　　出力　results/transfer-native/thrust.csv、states.csv　　集計　results/checks.toml</div>

---

<!-- _class: even compact -->

###### 02　質量流量の修正

# 従来の平滑化では、推力を止めても1時間で5.802 g減る

MSJLの例で初期質量を1,000 kg、比推力を2,000 sにそろえ、最適化せずに1,800秒ずつ2区間を伝播した。

<div class="pair"><div>

## 従来の3変数　直交推力

力の換算係数を $F_s$、無次元の平滑化係数を $\epsilon$ とする。実推力 $\mathbf F$ がゼロでも平方根の項が残る。

$$
-\dot m=\frac{\sqrt{\|\mathbf F\|^2+F_s^2\epsilon}}{g_0 I_\mathrm{sp}}
$$

この例では $F_s=100$ N、$\epsilon=10^{-7}$。推力0.03162 Nに相当する流量が残る。

</div><div>

## 追加した4変数　スロットルと方向

入力は $q=(\tau,d_x,d_y,d_z)$。制約は $0\le\tau\le1$ と $\|\mathbf d\|\le1$。

$$
\mathbf F=T_{\max}\tau\mathbf d,\qquad
-\dot m=\frac{T_{\max}\tau}{g_0 I_\mathrm{sp}}
$$

$\tau=0$ なら、方向の値にかかわらず流量はゼロ。2区間の実測値も **0 kg** だった。

</div></div>

> $\tau>0$ で $\|\mathbf d\|<1$ の場合、流量は実推力の大きさから見積もる値より大きくなる。

<div class="refs">旧版　<a href="https://github.com/taichi-u/modified_HDDP/blob/46a44477d1305084bf78915e460c7719f80b5088/src/dynamics/TwoBodyPropagator.jl#L70-L81">TwoBodyPropagator.jl 70–81行</a>　　修正　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/dynamics/TwoBodyPropagator.jl#L79-L95">TwoBodyPropagator.jl 79–95行</a>　　確認　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/test/msjl_thrust.jl#L16-L32">msjl_thrust.jl 16–32行</a></div>

---

<!-- _class: even tight compact -->

###### 03　状態方程式と感度

# 4番目の入力まで、加速度と質量の微分に含める

従来の微分計算では制御列が `8:10` に固定されていた。状態7個と制御4個を扱えるよう、11列に拡張した。

<div class="pair"><div>

## 停止中も混合微分は残る

加速度の推力項 $\mathbf a_T=T_{\max}\tau\mathbf d/m$ を、質量を固定して偏微分する。

$$
\frac{\partial \mathbf a_T}{\partial \mathbf d}
 = \frac{T_{\max}\tau}{m}I_3,\qquad
\frac{\partial^2\mathbf a_T}{\partial\tau\,\partial\mathbf d}
 = \frac{T_{\max}}{m}I_3 .
$$

ゼロ推力で $\tau$ や $\|\mathbf d\|$ による除算は生じない。

</div><div>

## Sundman変換にも積の微分を適用

$$
\eta=\frac{dt}{d\nu}=\frac{\|\mathbf r\|^2}{\|\mathbf r\times\mathbf v\|},
\qquad \frac{d\mathbf x}{d\nu}=\eta f
$$

一次微分には $\eta Df$ と $fD\eta$、二次微分には交差項も必要になる。

自動微分で右辺を、中央差分で積分後の混合微分を照合した。

</div></div>

> 時間と角度のどちらで積分する場合も、噴射中と無推力の両方で有限な感度が得られた。

<div class="refs">旧版　<a href="https://github.com/taichi-u/modified_HDDP/blob/46a44477d1305084bf78915e460c7719f80b5088/src/model/model_twobody.jl#L242-L245">model_twobody.jl 242–245行</a>　　修正　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/dynamics/TwoBodyPropagator.jl#L100-L155">TwoBodyPropagator.jl 100–155行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/dynamics/TwoBodySundmanPropagator.jl#L36-L50">TwoBodySundmanPropagator.jl 36–50行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/98b7f4a90d422e9f441159ad9f46dff8324473c5/test/thrust.jl#L126-L178">thrust.jl 126–178行</a></div>

---

<!-- _class: compact even tight -->

###### 04　更新方法と停止条件

# 全区間が無推力でも、推力の向きを探索できるようにした

$\tau=0$ のとき、方向を変えても一次近似の推力は変わらない。4変数形式では探索中の座標を変える。

<div class="pair"><div>

## 既定の更新は射影を使う一次法

$$
\mathbf w=\tau\mathbf d,\qquad
C=\{(\tau,\mathbf w):\|\mathbf w\|\le\tau\le1\}
$$

終端条件を線形化し、各区間の入力を $C$ に収める。候補を元の4変数に戻し、非線形の軌道を伝播して採否を決める。

従来の二次近似によるHDDP更新も `throttle_step="hddp"` で選択できる。

</div><div>

## 終端残差と一次最適性を別々に確認

全区間の入力を $z$、ラグランジアンを $L$ として、許容入力内の改善余地を測る。

$$
G=\max_{s\in C^N}\nabla L(z)^\top(z-s)
$$

40区間の例では、終端残差は15反復目に $10^{-7}$ を下回った。$G$ が $10^{-10}$ を下回ったのは **33反復目** だった。

</div></div>

> 収束判定には入力範囲と線形化した制約の残差も使う。一次最適性は大域最適性を保証しない。

<div class="refs">更新の選択　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/HybridDifferentialDynamicProgramming.jl#L239-L246">HybridDifferentialDynamicProgramming.jl 239–246行</a>　　射影　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/throttle_sweep.jl#L5-L68">throttle_sweep.jl 5–68行</a>　　判定　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/throttle_sweep.jl#L165-L225">throttle_sweep.jl 165–225行</a></div>

---

<!-- _class: onlytable -->

###### 05　従来の3変数モデルとの比較

# 同じ40区間で、3変数の計算も最後まで解けるようにした

修正前の計算は信頼領域の連立方程式で `SingularException(6)` が発生し、途中で停止した。

| 同じ初期推力・終端目標 | 修正前の3変数 | 修正後の3変数 | 追加した4変数 |
|:--|:--|:--|:--|
| 更新方法 | HDDP | HDDP | 射影を使う一次法 |
| 終了結果 | 特異行列で停止 | 2,133反復で収束 | **33反復で収束** |
| 最大絶対残差 | — | 2.64 × 10⁻⁸ | 2.93 × 10⁻¹⁴ |
| 消費質量 | — | 396.770480 kg | 396.735869 kg |

正定値のときはCholesky因子を直接使う。数値的に特異な場合は固有値分解で解を求める。

> 消費質量の差は約34.6 g。質量流量の式と更新方法が同時に変わるため、差の全量を平滑化の影響とは言えない。

<div class="refs">旧版　<a href="https://github.com/taichi-u/modified_HDDP/blob/46a44477d1305084bf78915e460c7719f80b5088/src/trustregion_quadprog.jl#L42-L64">trustregion_quadprog.jl 42–64行</a>　　修正　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/trustregion_quadprog.jl#L40-L67">trustregion_quadprog.jl 40–67行</a>　　検証　check.jl 138–163行、results/checks.toml</div>

---

<!-- _class: verif -->

###### 06　同じ推力で質量流量だけを変更

# 4変数解の推力を固定すると、平滑化で65.36 g多く消費する

40区間の実推力と時間を変えずに再伝播した。4変数では噴射中の方向の長さを1とした。

| 固定した推力履歴 | 3変数の流量で消費 | 4変数の流量で消費 | 平滑化による増分 |
|:--|--:|--:|--:|
| 4変数で最適化 | 396.801228 kg | 396.735869 kg | **65.359 g** |
| 3変数で最適化 | 396.770480 kg | 396.742206 kg | 28.274 g |

4変数解では増分のうち **65.345 g** が無推力の17区間に生じた。噴射中の23区間にも0.014 gの差が残る。再最適化した2つの解の差34.611 gには、推力履歴の変化も含まれる。

$$
\Delta m=\sum_k \frac{\Delta t_k}{g_0 I_\mathrm{sp}}\,\frac{e}{\sqrt{\|\mathbf F_k\|^2+e}+\|\mathbf F_k\|},\qquad e=10^{-8}\ \mathrm{N}^2
$$

> 4変数解に平滑化を加えると、目標からの終端位置のずれは最大成分で202.61 km。再最適化が必要になった。

<div class="refs">固定した推力の再伝播　check-flow.jl 8–24行、26–66行　　計算結果　fixed-commands.toml</div>

---

<!-- _class: orbit compact -->

###### 07　太陽中心の軌道

# 長い惰性飛行を終え、到着の約61日前に再噴射する

出発時刻を0日とし、入力座標のXY平面に投影した。縦横の縮尺は同じ。

<div class="pair"><div>

![太陽中心のXY投影。青い噴射弧と緑の惰性弧を分け、進行方向と推力を重ねた](assets/transfer.png)

</div><div>

## 軌道の読み方

**青の実線** は噴射中、**緑の破線** は惰性飛行。白丸は出発、到着と噴射の切り替えを示す。

濃紺の山形は進行方向。*赤い矢印* は各噴射区間の中点に置いた推力のXY成分で、長さは投影した力に比例する。

## 2回の惰性飛行

最初は約8.72日。2回目は約139.52日続き、経過287.75日で最後の噴射を始める。

</div></div>

> 曲線は節点の位置と速度を用いた3次補間。赤い矢印の長さは1 N当たり $0.52\times10^8$ km相当。

<div class="refs">figures.jl 5–76行　　results/transfer-native/states.csv、thrust.csv　　入力に基準日時・座標面の記載がないため、暦日と座標系名は付けていない。</div>

---

<!-- _class: chart mag -->

###### 08　推力履歴　／　大きさ

# 推力を止めた2つの期間で、始点と終点の質量が一致した

制御の切り替えで推力が跳ぶため、各区間を一定値として描いた。横軸は出発からの日数。

![40区間の推力の大きさ。上限0.5 N、52日と148日から推力がゼロになる](assets/thrust-magnitude.png)

| 無推力の区間 | 経過日数 | 開始時の質量 | 終了時の質量 | 消費 |
|:--|:--|--:|--:|--:|
| 第7区間 | 52.31850 – 61.03825 | 898.054829 kg | 898.054829 kg | **0 kg** |
| 第18〜33区間 | 148.23575 – 287.75175 | 733.354973 kg | 733.354973 kg | **0 kg** |

> 非ゼロの23区間を含む全区間で、指令から求めた消費と状態の質量差のずれは最大1.74 × 10⁻¹³ kgだった。

<div class="refs">物理単位への変換　<a href="https://github.com/taichi-u/modified_HDDP/blob/98b7f4a90d422e9f441159ad9f46dff8324473c5/src/util/thrust_history.jl#L41-L64">thrust_history.jl 41–64行</a>　　描画　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/scripts/plot-thrust.jl#L25-L89">plot-thrust.jl 25–89行</a>　　結果　results/figures/thrust-magnitude.pdf</div>

---

<!-- _class: chart -->

###### 09　推力履歴　／　符号付き3成分

# 最後の再噴射でX成分とY成分が負に変わる

上から $F_x,F_y,F_z$。同じ縦軸の縮尺で、経過287.75日以降の向きの変化を比較できる。

![符号付きの推力3成分。再噴射後はXとYが負で、Zも終盤に正から負へ転じる](assets/thrust-components.png)

> 第34区間の推力は $(-0.130,-0.358,+0.054)$ N。3成分の二乗和の平方根は約0.384 N。

<div class="refs">検算　check-figures.jl 5–31行　　結果　results/figures/thrust-components.pdf、results/transfer-native/thrust.csv の35行目</div>

---

<!-- _class: split compact -->

###### 10　MSJL入出力　／　等時間の2区間

# MSJL用の推力と、再開に必要な4変数を両方保存する

共通設定と初期推定はMSJL形式。対象フェーズ番号、終端目標、HDDPの反復設定は補足TOMLから読む。

<div class="pair"><div>

![MSJL形式の1時間の例。30分でX成分が反転し、推力の大きさが変化する](assets/msjl.png)

</div><div>

## 30分ごとの実推力

| 経過時間 | 大きさ |
|:--|--:|
| 0〜30分 | 6.496 mN |
| 30〜60分 | 23.814 mN |

$F_x$ の符号が反転し、$F_z$ は両区間ともほぼゼロ。

**5反復で収束**し、消費は2.781 g。出力を再読込すると、追加の更新なしで同じ解を得た。

</div></div>

> `control_fwd` には実推力 [N]、`native_control_fwd` には各区間のスロットルと方向を格納する。

<div class="refs">読込　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L38-L81">msjl.jl 38–81行</a>　　書出　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L186-L231">msjl.jl 186–231行</a>　　診断　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L233-L294">msjl.jl 233–294行</a>　　結果　results/msjl-native/</div>

---

<!-- _class: pairplots -->

###### 11　長区間の推力履歴

# 角度を等分した軌道では、区間ごとに経過時間が変わる

最初の300区間を拡大した。上段は大きさ、下の3段は符号付き成分。横軸は積分して求めた経過日数。

<div class="pair"><div>

## Sundman　上限 0.700 N

![Sundmanの最初の300区間。噴射中のX成分が負から正に変わる](assets/sundman.png)

全10,000区間のうち **8,020区間** が無推力。

</div><div>

## スパイラル　上限 0.040 N

![スパイラルの最初の300区間。Z成分を含む推力が繰り返し切り替わる](assets/spiral.png)

全12,000区間のうち **3,476区間** が無推力。

</div></div>

> 両例とも $dt/d\nu$ を積分した。推進剤消費から時間を逆算すると、無推力区間でゼロ除算が生じる。

<div class="refs">経過時間　<a href="https://github.com/taichi-u/modified_HDDP/blob/98b7f4a90d422e9f441159ad9f46dff8324473c5/src/util/thrust_history.jl#L3-L30">thrust_history.jl 3–30行</a>　　全区間の図と拡大図　各結果フォルダーの figures/thrust-history.pdf、thrust-first-300.pdf</div>

---

<!-- _class: verif -->

###### 12　長区間の再最適化

# 同じ実推力でも、質量流量の式を変えると終端がずれる

3変数の保存解を再伝播し、同じ実推力で4変数に変換した。終端残差が増えたため再最適化した。

| 計算条件 | Sundmanの残差 | 消費 [kg] | スパイラルの残差 | 消費 [kg] |
|:--|--:|--:|--:|--:|
| 3変数の保存解を再伝播 | 7.64 × 10⁻⁸ | 78.8341 | 7.92 × 10⁻⁹ | 14.7094 |
| 4変数に変換して再伝播 | *9.26 × 10⁻³* | 78.0508 | *5.51 × 10⁻³* | 14.1546 |
| 4変数で再最適化 | **1.80 × 10⁻⁹** | **77.6695** | **1.36 × 10⁻¹¹** | **13.9481** |
| 別の初期推力から最適化 | 5.89 × 10⁻⁹ | 77.6695 | 7.81 × 10⁻¹² | 13.9481 |

再最適化はそれぞれ15反復、40反復で収束。飛行時間は64.21日、442.53日。どちらも無推力時の消費は0 kg。

> 固定したのは角度の刻みと区間数。再最適化で飛行時間も変わるため、同一時間での燃費比較には使えない。

<div class="refs">check-long.jl 7–69行、check-starts.jl 8–91行　　results/long-checks.toml、initial-checks.toml　　残差は各モデルの無次元の最大絶対値。</div>

---

<!-- _class: compact even -->

###### 13　初期推力への依存

# 初期推力を変えても、長区間の終端質量はほぼ一致した

保存解を使わずに解いた。両例とも終端残差の許容値は $10^{-5}$、一次最適性の許容値は $10^{-10}$。

<div class="pair"><div>

## Sundman　1万区間

元の初期推定は **1,778区間** が推力上限を超過。最大値は30.703 Nで、今回の上限は0.700 Nだった。

計算用のコピーで方向を保ち、超過分だけを上限に収めた。

| 反復 | 終端質量の差 | 推力成分の最大差 |
|:--|:--|:--|
| 17回 | 1.29 × 10⁻⁸ kg | 0.490 mN |

</div><div>

## スパイラル　1万2千区間

初期推力を各区間の速度方向に取り、終端条件を挟むスロットルを二分法で求めた。

初期スロットルを **0.497812** とすると、噴射がない初期値で生じる半径の問題を回避できた。

| 反復 | 終端質量の差 | 推力成分の最大差 |
|:--|:--|:--|
| 93回 | 1.99 × 10⁻¹¹ kg | 0.00846 mN |

</div></div>

> 差の基準は3変数の保存解から再最適化した4変数解。比較に使った初期推定ファイルは書き換えていない。

<div class="refs">初期推定　data/twobodysundman_traj_iniguess103.toml、destiny_spiral_iniguess203.toml　　条件と照合　check-starts.jl 8–91行</div>

---

<!-- _class: verif -->

###### 14　収束しない条件と判定の修正

# 軌道が半径の下限に近づいたときの過大な更新を抑えた

スパイラルでは、終端残差が少し減る一方で、半径に対する指数ペナルティが急増する試行があった。

| 4変数の初期推定 | 終了状態 | 診断 |
|:--|:--|:--|
| Sundman 001、40区間 | `trust_region_failed` | 残差は2.812から2.682。5反復目で更新できず停止 |
| スパイラル 001、40区間 | `nonfinite_model` | 最小半径が約10,958 km。初期ペナルティが無限大 |
| スパイラル 203、全区間ゼロ | `trust_region_failed` | 同梱設定では19反復目で停止。残差は6.698 |

非負の重みと質量の単調減少から $J\ge\sum_k\ell_k-c_{mf}m_0$ が成り立つ。この下限が初期コストを超えるほどペナルティが増えた候補は採用せず、更新幅を縮める。

> 半径に対するペナルティは軌道全体の下限保証を与えない。初期値と、終了時の残差・終了状態の両方を確認する。

<div class="refs">半径項　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/model/model_destiny_spiral.jl#L72-L75">model_destiny_spiral.jl 72–75行</a>　　有限性と採否　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/throttle_sweep.jl#L186-L205">throttle_sweep.jl 186–205行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/throttle_sweep.jl#L243-L253">throttle_sweep.jl 243–253行</a>　　check-limits.jl 25–78行</div>

---

<!-- _class: verif -->

###### 15　出力の独立検算

# 別の積分法で検算した40区間の位置差は最大2.3 cm

得られた制御列を物理単位に戻し、各区間を256分割して固定刻みの4次Runge–Kutta法で再積分した。

| 確認項目 | 40区間の4変数解 | 比較対象 |
|:--|:--|:--|
| 位置の最大成分差 | 2.295 × 10⁻⁵ km | 全41節点の位置を照合 |
| 速度の最大成分差 | 2.105 × 10⁻¹² km/s | 全41節点の速度を照合 |
| 質量の最大差 | 6.208 × 10⁻¹¹ kg | 区間の指令から流量を再計算 |
| 区間の分割数を128から256へ変更 | 6.548 × 10⁻⁵ km | 2通りのRK4での位置の最大成分差 |
| 既存の保存解から解き直した場合 | 1.186 × 10⁻⁸ N | 初期推力ゼロからの解と推力成分を照合 |

> 積分法間の差は計算の整合性を示す。終端目標からのずれや、実際の軌道予測誤差とは区別する。

<div class="refs">運動方程式と単位の復元　check.jl 9–42行　　誤差の集計　同44–91行　　results/checks.toml の transfer-native、transfer-restart</div>

---

<!-- _class: verif -->

###### 16　推力の切替時刻と再積分

# 時刻を連続して積分し、位置差を4.43 mから15.7 cmに縮小

CSVに保存した推力を、各区間の開始・終了時刻に合わせて再生した。比較では推力と積分法をそろえた。

| 出力時刻の計算法 | Sundmanの位置差 | スパイラルの位置差 |
|:--|--:|--:|
| 初版　各区間の保存状態から時刻を計算 | 4.96 mm | 4.43 m |
| 修正　初期状態から時刻と状態を続けて積分 | **1.19 mm** | **15.7 cm** |
| 修正前後の切替時刻の最大差 | 2.63 μs | 52.36 μs |

角度刻みの軌道を基準に、全節点・全成分で位置の差を比較した。各区間を256分割し、物理時間で4次Runge–Kutta法を使った。加算時の丸め誤差は補償加算で抑えた。

> どちらの軌道でも推力指令と節点質量は同じ。CSVの時刻を使った再積分でも終端残差は許容値内だった。

<div class="refs">初版　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/src/util/thrust_history.jl#L3-L17">thrust_history.jl 3–17行</a>　　修正　<a href="https://github.com/taichi-u/modified_HDDP/blob/98b7f4a90d422e9f441159ad9f46dff8324473c5/src/util/thrust_history.jl#L3-L30">thrust_history.jl 3–30行</a>　　検算　check-time.jl 14–38行、98–123行　　results/time-replay.toml</div>

---

<!-- _class: verif -->

###### 17　一次最適性の独立検算

# 別の計算法でも、2例とも一次最適性の許容値を満たした

保存した推力指令と終端乗数を使った。HDDPの感度計算を使わず、入力を1変数ずつ虚数方向に少し変えて軌道を再積分した。

$$
L=J+\lambda^\top\psi,\qquad
\frac{\partial L}{\partial z_j}\simeq\frac{\operatorname{Im}L(z+i h e_j)}{h},\qquad h=10^{-20}
$$

| 4変数の計算例 | ソルバーの記録 $G$ | 複素ステップ法の $G$ | 乗数の符号を反転 |
|:--|--:|--:|--:|
| 太陽中心 40区間 | 7.351 × 10⁻¹¹ | **7.245 × 10⁻¹¹** | 45.13 |
| MSJL 2区間 | 8.985 × 10⁻¹⁸ | **8.929 × 10⁻¹⁸** | 2.781 × 10⁻⁷ |

$G$ は第4節で定義した一次近似での改善余地。太陽中心は各区間を256分割、MSJLは16分割して固定刻みの4次Runge–Kutta法で計算した。

> 許容値はどちらも $10^{-10}$。乗数の符号を逆にすると両方で超過し、終端残差だけでは分からない誤りを検出できた。

<div class="refs">再伝播　check-stationarity.jl 37–64行　　勾配と一次最適性　同68–89行　　刻み幅と符号の検査　同91–115行　　保存値　results/checks.toml</div>

---

<!-- _class: verif -->

###### 18　同じモデルで更新方法と初期値を比較

# 更新方法と初期推力が、制約を満たせるかどうかを左右する

両例とも4変数。MSJLでは更新方法を比較し、スパイラルでは初期推力だけを変えた。

| 計算例 | 初期推力 | 更新方法 | 結果 | 終端残差 |
|:--|:--|:--|:--|--:|
| MSJL | 同梱の初期推定 | HDDP | 250反復で上限 | 3.13 × 10⁻⁷ |
| MSJL | 同梱の初期推定 | 射影法 | **5反復で収束** | 2.17 × 10⁻¹⁹ |
| MSJL | 射影法の解と乗数 | HDDP | 追加更新なしで収束 | 2.17 × 10⁻¹⁹ |
| スパイラル | 全区間ゼロ | 射影法 | 19反復で更新停止 | 6.70 |
| スパイラル | 各区間の速度方向 | 射影法 | **94反復で収束** | 1.47 × 10⁻¹² |

> スパイラルは同梱設定どおり、信頼領域の初期半径を $10^{-3}$ に統一。第13節の93反復では $10^{-1}$ を使った。

<div class="refs">check-methods.jl 4–45行、check-spiral.jl 7–40行　　results/methods.toml、spiral-starts.toml　　終端許容値はMSJLが10⁻¹²、スパイラルが10⁻⁵。</div>

---

<!-- _class: verif -->

###### 19　MSJLの再読込で見つかった問題

# 推力の軸順と時刻の型をそろえ、区間数を保つ

MSJL参照版 `f978752` の読込関数で、TOMLに書き出した結果をもう一度開いて調べた。

| 入力の例 | 参照版で起きたこと | 選択フェーズでの書き出し |
|:--|:--|:--|
| 推力3行、各行2区間 | 3変数では1区間と誤認 | 3成分 × 2区間を6個の値に展開 |
| 同じ入力を4変数に変換 | 配列を数とみなし、有限性の検査で停止 | 実推力と4変数の両方を一次元で保存 |
| 整数の格子 `[0, 1]` | 空の格子と判定 | 浮動小数点の `[0.0, 1.0]` で保存 |

実推力の既定の順序は $(X_1,X_2,Y_1,Y_2,Z_1,Z_2)$。時系列順を指定した場合は $(X_1,Y_1,Z_1,X_2,Y_2,Z_2)$。後退区間も物理推力と切り替え時刻を保つ。

> MSJLの読込・微分の照合は12条件、234件が成功した。元の入力と他フェーズの値は変更していない。

<div class="refs">変換　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L18-L36">msjl.jl 18–36行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L63-L81">63–81行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L204-L218">204–218行</a>　　再読込　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/test/msjl_thrust.jl#L125-L157">msjl_thrust.jl 125–157行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/docs/review/2026-12-12-thrust/check-msjl-reader.jl#L70-L131">check-msjl-reader.jl 70–131行</a></div>

---

<!-- _class: verif -->

###### 20　MSJLの後退区間　／　保存する指令の整合性

# 後退推力の二つの表現が矛盾すると、再読込で向きが変わる

前進側を3変数で解くとき、後退側の4変数指令を検査していなかった。MSJLは4変数指令があると、そちらを優先して推力を計算する。

| 上限 $T_{\max}=0.5$ N の入力例 | 保存されている値 | 読み取れる実推力 |
|:--|:--|:--|
| 物理推力 | $(0.1, 0, 0)$ N | X方向に0.1 N |
| 矛盾する4変数指令 | $(0.4, 0, 0.5, 0)$ | **Y方向に0.1 N** |
| 一致する4変数指令 | $(0.4, 0.5, 0, 0)$ | X方向に0.1 N |

前進側の形式によらず、読込時に $\mathbf F=T_{\max}\tau\mathbf d$ を照合する。矛盾する指令、必要な配列の欠落、非有限の飛行時間を拒否する。

> 一致する例では方向の長さ0.5を保つ。長さ1に正規化すると後退側の実推力が2倍になってしまう。

<div class="refs">旧版　<a href="https://github.com/taichi-u/modified_HDDP/blob/46bb923259334bfad025b703c1d70b3aecb20775/src/util/msjl.jl#L63-L81">msjl.jl 63–81行</a>　　修正　<a href="https://github.com/taichi-u/modified_HDDP/blob/cae9e1f0d1bf0b2535b487a26fed1fb0d8269475/src/util/msjl.jl#L39-L61">msjl.jl 39–61行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/cae9e1f0d1bf0b2535b487a26fed1fb0d8269475/src/util/msjl.jl#L71-L97">71–97行</a>　　確認　<a href="https://github.com/taichi-u/modified_HDDP/blob/cae9e1f0d1bf0b2535b487a26fed1fb0d8269475/test/msjl_thrust.jl#L159-L211">msjl_thrust.jl 159–211行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/cae9e1f0d1bf0b2535b487a26fed1fb0d8269475/docs/review/2026-12-12-thrust/check-msjl-reader.jl#L138-L147">check-msjl-reader.jl 138–147行</a></div>

---

<!-- _class: verif -->

###### 21　再現手順と適用範囲

# 4変数を選び、推力履歴と質量収支を確認する

`control_formulation` を `magnitude_relaxed_direction`、質量流量を `native` に設定する。

| 出力先 | 確認する内容 |
|:--|:--|
| `iniguess001.toml` | 実推力と4変数指令。MSJLの再読込で使用 |
| `hddp-result.toml` | 終端残差、質量収支、方向の緩和による消費差、反復履歴 |
| `thrust.csv` | 区間の始終時刻、各軸の推力、大きさ、指令と状態から求めた消費量 |
| `figures/` | 大きさ、X・Y・Zの各単独図、3成分の組図、4段図をPDFとPNGで保存 |

`thrust-viewer.html` で6例の推力と消費質量を区間ごとに確認できる。MSJL実例の第4フェーズは再読込に成功し、全体読込は他フェーズの上限超過で停止した。

> MSJL連携は等時間刻みの二体問題で、1フェーズの前進部分に対応。複数フェーズの同時最適化は対象外。

<div class="refs">実行　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/scripts/run-msjl.jl#L4-L32">run-msjl.jl 4–32行</a>　　共通設定と補足　<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/data/msjl/config-native001.toml#L1-L18">config-native001.toml 1–18行</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/ce4b41b455f8cad1e26cbabdd970ace899fa09a0/data/msjl/hddp-native001.toml#L1-L15">hddp-native001.toml 1–15行</a>　　再現手順　README.md</div>
