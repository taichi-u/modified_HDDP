---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: 多相HDDPの再帰と数値検証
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
  section {padding-top:43px!important}
  .pair {display:flex;align-items:center;gap:36px;margin:12px 0 0}
  .pair > div {flex:1;text-align:left}
  .pair p,.pair img {margin:0}
  .pair img {display:block}
  .pair h3 {font-size:26px;color:#0c656a;margin:0 0 10px}
  .pair div p+p {margin-top:18px}
  .pair div b,.accent {color:#006e6b;font-weight:bold}
  .pair div .big {font:700 49px/1.18 "Segoe UI","Yu Gothic";color:#0b6969;margin:0}
  .pair .note {font-size:20px;color:#426079}
  .pair .num {font-size:30px;line-height:1.2;color:#133951}
  .pathway {display:grid;grid-template-columns:1fr 1.2fr 1fr;align-items:center;margin:30px 0 16px}
  .pathway div {text-align:center;padding:15px 0;border-top:3px solid #245e78;border-bottom:3px solid #245e78}
  .pathway div:nth-child(2) {background:#e9f5f2;border-color:#0c7774}
  .pathway b {display:block;font-size:27px;color:#0e6265}
  section .refs {max-width:1075px}
  .sectionnum {color:#007570}
  .pair div .big + p{margin-top:4px}
  section mjx-container[display="true"] {margin:0.48em 0!important}
  section pre {margin-top:16px!important}
  h6, h1 {text-align:left}
---

###### 研究ノート　／　Lantoine & Russell（2012）Part 1
# 4変数推力の初期推定から HDDP で収束
1時間のランデブーで、旧版が250回で打ち切った問題を同じ許容値で解いた。

<div class="pair">
<div>
<p class="big">5.01 × 10⁻¹³</p>
<p>無次元の最大絶対残差</p>
<p class="num">44 回の後退計算・30 回の採択</p>
<p>終端位置・速度の6成分を拘束し、<br>2区間の推力率と方向を更新した。</p>
<p class="note">初期質量 1,000 kg　／　推力上限 0.5 N</p>
</div>

![w:560](assets/native.svg)

</div>

> 射影法や SQP を呼び出さず、元の初期推定から推力と乗数を更新した。

<div class="refs">native/hddp-result.toml　｜　convergence.jl　｜　許容値 10⁻¹²　｜　Julia 1.12.6</div>

---

###### 01　／　手法の分離
# solve が呼び出す最適化手法を HDDP に限定
旧版は4入力を選ぶだけで探索手法が変わり、制御則の意味も変わっていた。

| 呼び出し | 実行経路 | 保存する係数 |
|---|---|---|
| 3入力の単相・従来モデル | 単相 HDDP | α、β、γ |
| 実時間二体・4入力 | 再帰 HDDP、静的変数なし | α、β、γ |
| RecursiveHDDP | 相境界を含む二次の後退計算 | α、β、C、γ と境界則 |
| comparison/ 内の専用関数 | 射影法と多点シューティング | 比較解まわりの補助係数 |

旧設定の **projected** や **sqp** を指定するとエラーを返す。
HDDP の区間制約を解く二次問題と、前進時の推力上限は維持する。

> 比較用モジュールは本体から読み込まない。HDDP が失敗した場合も、その終了理由を返す。

<div class="refs">src/HybridDifferentialDynamicProgramming.jl 166–181、415–423　｜　src/recursive/single.jl 34–65　｜　comparison/Comparison.jl</div>

---

###### 02　／　同じ初期推定からの比較
# 旧版の未収束を再現してから、同じ6成分を検算
位置は 10⁸ km、速度は 100 km/s で無次元化した。許容値は全行で 10⁻¹²。

| 手法 | 判定を含む回数 | 採択 | 最大絶対残差 | 出力 |
|---|---:|---:|---:|---|
| 旧 HDDP | 250 | 248 | 3.13 × 10⁻⁷ | 上限で終了 |
| **再帰 HDDP** | **44** | **30** | **5.01 × 10⁻¹³** | **収束** |
| 比較用の射影法 | 5 | 4 | 2.17 × 10⁻¹⁹ | 比較解 |

$$
 \|\psi\|_\infty=5.009\times10^{-13},\qquad
 \|\psi\|_2=5.059\times10^{-13}
$$

再帰版は停留性 4.40 × 10⁻¹² と正の縮約曲率も確認した。再開時の採択数はゼロ。

> 再帰版は初期の制御・乗数を維持し、二次近似、変数スケール、信頼領域と判定を同時に変更した。

<div class="refs">2026-12-12-thrust/results/methods.toml　｜　2026-12-12-phases/results/result-native/　｜　test/msjl_thrust.jl 32–103</div>

---

###### 03　／　推力モデルと感度
# 推力率と方向を同時にゼロにすると一次感度が消える
推力率 τ と方向ベクトル d を別々の変数として扱い、流量は τ で計算する。

$$
 \begin{aligned}
 F&=F_{\max}\tau d,\quad
 -\dot m=\frac{F_{\max}\tau}{g_0 I_{\mathrm{sp}}},\quad
 0\le \tau\le 1,\quad \|d\|_2\le 1 \\[6pt]
 \frac{\partial F}{\partial\tau}&=F_{\max}d,\qquad
 \frac{\partial F}{\partial d}=F_{\max}\tau I_3
 \end{aligned}
$$

| 1時間の例で与えた初期値 | 実測した結果 |
|---|---|
| τ = 0、d = 0 | 方向を変えても一次の推力変化はゼロ。3回で収束扱いにしない |
| τ = 0.005、d = 0 | 54回で収束。終端残差の2ノルム 5.79 × 10⁻¹³ |
| τ = 0.1、d = 0 | 終端残差は許容内。停留性が基準に届かず終了 |

> どの初期値でも収束する保証はない。初期推定を自動で変更する処理は入れていない。

<div class="refs">src/model/low_thrust.jl 91–115　｜　src/recursive/twobody.jl 78–103　｜　test/msjl_thrust.jl 237–270</div>

---

###### 04　／　Part 1　式 (15)〜(24)、(34)
# 静的パラメータを動かすと、制御則に C が加わる
飛行時間や境界状態の変更が、同じ相の全区間の指令に及ぼす影響を保持する。

$$
 \delta u_k=\underbrace{\alpha_k}_{A_k}+
 \underbrace{\beta_k}_{B_k}\delta x_k+
 C_k\delta w+\underbrace{\gamma_k}_{D_k}\delta\lambda
$$

| 係数 | 1区間の次元 | 2相の線形例で得た値（第2相・第1区間） |
|---|---|---|
| α | 制御数 | 収束点でほぼゼロ |
| β | 制御数 × 状態数 | −0.625 |
| **C** | 制御数 × 静的変数の列数 | **[−1.125, 0.375]** |
| γ | 制御数 × 相の等式数 | −0.0625 |

> 例の C は第2相の変数と初相から引き継いだ変数の2列。γ は一貫して乗数感度を表す。

<div class="refs">src/recursive/problem.jl 111–144　｜　minimize.jl 110–119　｜　test/recursive.jl 55–110</div>

---

###### 05　／　Part 1　式 (25)〜(29)、(47)〜(54)
# 相の境界で乗数と静的変数を順に消去する
次相の入口写像 Γ と前相の境界費用を合成し、二次の情報を前相に渡す。

<div class="pathway"><div><b>第1相</b>←　区間を逆順に処理</div><div><b>接続点</b>←　λ を最大化、w を最小化</div><div><b>第2相</b>←　終端から計算を開始</div></div>

$$
 \begin{aligned}
 \delta\lambda_+ &= A_\lambda + C_\lambda\delta w_+ \\
 \delta w_+ &= A_w+B_w\delta x_-+C_w\delta w_-+D_w\delta\lambda_-
 \end{aligned}
$$

前進時は順序が逆になる。前相の出口変動からまず δw を決め、δλ、δu を求める。

> 2相の循環境界例では、全8変数を一度に解いた KKT 系と制御・静的変数・乗数が一致した。

<div class="refs">src/recursive/expansion.jl 106–138　｜　minimize.jl 125–147　｜　solve.jl 1–46　｜　test/recursive.jl 77–110</div>

---

###### 06　／　Part 1　式 (19)〜(24)、(29)
# 状態遷移と入口写像の曲率を価値関数に反映する
写像 F のヤコビアンを D、写像後の価値を V として、二次形式を合成する。

$$
 Q_{zz}=L_{zz}+D^\mathsf{T} V_{yy}D+
 \underbrace{\sum_j V_{y_j}\nabla^2 F_j}_{\text{map curvature}}
$$

| 微分対象 | 計算方法 |
|---|---|
| 一般の離散写像、費用、境界 | 自動微分で一次項、二次項、交差項を得る |
| 二体の位置・速度・質量 | 一次・二次の変分方程式を状態と同時に積分する |
| 飛行時間 | $F_t=f,\; F_{ty}=f_y\Phi,\; F_{tt}=f_y f$ を符号付き時間と合成する |
| 初期写像 Γ | 上式で F を Γ に置き換え、入口の曲率を含める |

> 順方向と逆方向で、一次方向微分と二次方向微分をそれぞれ中心差分と照合した。

<div class="refs">src/recursive/expansion.jl 16–35、59–81　｜　twobody.jl 46–72　｜　test/recursive_time.jl 1–18</div>

---

###### 07　／　Part 1　式 (30)〜(46)、(55)〜(58)
# 採択と収束を別々に判定する
試行ごとに拡張目的の変化を予測と比べ、収束時には正則化前の曲率を確認する。

$$
 \rho=\frac{\mathcal J_{\rm trial}-\mathcal J_{\rm ref}}{ER},\quad
 \mathcal J=J+\lambda^\mathsf T\psi+\sigma\|\psi\|_2^2,\quad
 f=\frac{\|[\psi_1;\ldots;\psi_M]\|_2}{M}
$$

| 処理 | 実装した判定 |
|---|---|
| 信頼領域 | ρ が 1 の内帯に入れば拡大、外帯なら維持、範囲外なら棄却・縮小 |
| ペナルティ | 採択して f が悪化したときに、旧 h と f を使って σ を更新 |
| 停留性と実行可能性 | 予測変化の絶対値、等式、不等式、勾配と相補性を検査 |
| 二次条件 | 制御と静的変数の自由方向で正、乗数方向で負の曲率を要求 |

> 棄却した試行では基準点と係数を保ち、次の後退計算で同じ局所微分を再利用する。

<div class="refs">src/recursive/solve.jl 88–120、149–190　｜　minimize.jl 41–96　｜　test/recursive.jl 141–204</div>

---

###### 08　／　静的変数と符号付き時間
# 両端から積分した状態は同じ接続点に達した
無重力の1軸運動で、両端の状態、飛行時間、出発時刻、接続点を含む12変数を最適化した。

<div class="pathway"><div><b>出発　100 s</b>10 kg　→　順時間</div><div><b>接続　101.5 s</b>9.25 kg</div><div><b>到着　103 s</b>逆時間　←　8.5 kg</div></div>

$$
 m'=m-0.5\Delta t,\qquad
 \Delta v=d\log(m/m'),\qquad
 r'=r+v\Delta t+d\Delta t-2m'\Delta v
$$

各相は3区間。排気速度 1 km/s、流量 0.5 kg/s の解析解と全6区間を照合した。
逆時間では積分方向と指令を読む順序を反転し、推力の符号を保持した。

> 終端の位置 4.037486 km、速度 0.997795 km/s。保存した境界則の再生でも接続を確認した。

<div class="refs">test/recursive_pair.jl 3–31、33–58　｜　src/recursive/twobody.jl 25–43　｜　solve.jl 77–86</div>

---

###### 09　／　太陽中心・40区間の二体遷移
# 348.79日の遷移は、既存の解を摂動した局所検証
比較解を初期推定として読み、接続状態と噴射指令をずらしてから HDDP を実行した。

<div class="pair">
<div>
<h3>固定した条件</h3>
<p>各相 174.395 日。40区間のうち、元の解で惰行だった17区間は無推力に固定した。</p>
<h3 style="margin-top:18px">再計算した量</h3>
<p>接続点の7状態と23区間の噴射指令。方向は単位球の接平面で2成分を動かし、力学には推力率と3方向成分を渡した。</p>
<p class="note">接続位置の摂動は [+50,000, −50,000, +5,000] km。</p>
</div>

![w:318](assets/orbit.png)

</div>

> 最適化は両相とも順時間。第2相の検算には到着状態からの逆時間伝播を使った。

<div class="refs">compare.jl 12–84、119–157　｜　過去の初期解　2026-12-12-phases/results/transfer/　｜　現行出力　results/states.csv</div>

---

###### 10　／　二相での残差と終端質量
# 3回の更新で接続と到着の位置誤差がともに1 m未満
判定を含む4回の後退計算で、13成分の等式をまとめた指標 f が 10⁻¹⁰ を下回った。

<div class="pair">
<div>
<p class="big">603.264131 kg</p>
<p>終端質量。比較解との差は約 0.15 mg。</p>
<p><b>接続点</b>　位置誤差 0.959 m<br><b>到着点</b>　位置誤差 0.755 m</p>
<p>採択比 ρ は順に 1.00008、1.00003、0.97923。<br>最終の停留性は 5.59 × 10⁻⁸。</p>
</div>

![w:585](assets/residual.png)

</div>

> 全区間ゼロ推力からの長期遷移と、自由な惰行区間の選択は、この結果の検証範囲に含まれない。

<div class="refs">results/hddp-result.toml　｜　compare.jl 119–171　｜　再伝播の最大状態差はモデル単位で 7.96 × 10⁻¹³</div>

---

###### 11　／　実推力と質量収支
# 無推力の17区間では質量が減らない
区間内の指令は一定。推力の大きさと符号付き3成分を同じ時間軸にそろえた。

<div class="pair">

![w:612](assets/thrust.png)

<div>
<h3>推力上限　0.5 N</h3>
<p>出発からの経過日数を横軸にとり、切替時刻を段差で示した。</p>
<p><b>消費質量　396.735869 kg</b></p>
<p>比推力 2,000 s、標準重力加速度 9.8 m/s² の設定で、各区間の推力率から質量変化を検算した。</p>
<p class="note">全区間で質量差と流量積分の差が 10⁻⁹ kg 未満。</p>
</div>
</div>

> 推力の大きさと成分は PDF と 600 dpi PNG に分けて保存した。元の値は CSV から再計算できる。

<div class="refs">compare.jl 86–117　｜　results/thrust.csv　｜　assets/magnitude.pdf、assets/components.pdf　｜　figures.jl</div>

---

###### 12　／　結果の再利用
# 保存した制御則から更新を再生できる
制御則には係数のほか、基準の状態・制御・乗数・静的変数と相ごとの積分方向を残す。

| ファイル | 確認する内容 |
|---|---|
| native/iniguess001.toml | MSJLで使える実推力と4変数指令 |
| native/hddp-result.toml | 手法、全節点の状態、終端残差、履歴、再開用の最終乗数 |
| results/hddp-result.toml | 二相例の初期化条件、静的変数、物理状態と局所座標の指令 |
| results/hddp-policy.toml | 全相の α、β、C、γ と静的変数・乗数の更新則 |

~~~julia
law = load_policy_from_toml("results/hddp-policy.toml")
replay = replay_policy(prob, law)
~~~

> 再生には同じ問題定義と方向の座標系を使う。採択時の係数は更新前、収束時の係数は判定点に対応する。

<div class="refs">src/recursive/policy.jl 3–64　｜　solve.jl 77–86　｜　test/recursive.jl 86–110　｜　README.md に全58式と検証手順を収録</div>
