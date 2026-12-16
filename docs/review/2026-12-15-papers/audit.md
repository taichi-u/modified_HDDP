---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの論文照合と数値検証
style: |
  .pair {display:grid;grid-template-columns:1fr 1fr;gap:38px}
  .pair pre {margin-top:0!important}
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

###### HDDP　/　LANTOINE & RUSSELL　2012　　　　PART 1 + PART 2
# 2相の線形二次問題は1回の更新で解析解と一致
惑星間飛行では初期推定と自由度により結果が変わった。論文の条件に戻すと課題が残る。

| 問題 | 検証結果 | 判定 |
|---|---|---|
| 2相・10区間の線形二次問題 | 制御の最大絶対誤差は $9.05\times10^{-15}$ | **解析解と一致** |
| 循環境界を含む独自の2相問題 | 前回の感度を使い、19回の判定で $J\simeq8$ | **鞍点解と一致** |
| 地球・火星、40区間 | 18区間の惰行を固定すると 598.642 kg | **条件付きで収束** |
| 地球・火星のゼロ推力開始 | 信頼領域の内部反復で停止 | 未収束 |
| 多周回4例 | 40〜300区間すべてでシフト上限に到達 | 未収束 |
| GTOC4、25相 | 天体暦の伝播と境界126成分を検査 | 境界のみ |

> 全体テスト2,041件、HDDP単独の出力検査100件を通過。数値例の収束は終了状態で別に判定した。

<div class="refs">Lantoine & Russell, JOTA 154 (2012)　・　Part 1 pp.382–417　・　Part 2 pp.418–442　・　results/verification.toml</div>

---

###### 01　/　論文、関数、テスト、数値例
# 枝番を含む131式をコードの行と対応付けた
Part 1 は103式、Part 2 は28式。表には各式に最も近いテストと数値例を記載した。

| 論文の式 | 計算内容 | 主な実装 | 検証方法 |
|---|---|---|---|
| I (1)〜(14) | 多相問題と拡張目的 | solve.jl 51行、expansion.jl 83行 | 3相の解析解 |
| I (15)〜(29) | 遷移・入口・境界の微分 | expansion.jl 26、106行 | 有限差分、自動微分 |
| I (30)〜(46) | 信頼領域と有効制約 | minimize.jl 17、41行 | 上限・特異な曲率 |
| I (47)〜(54) | 3種類の更新則と価値 | expansion.jl 37行 | 手計算と交差微分 |
| I (55)〜(63) | 採択・罰則・随伴 | solve.jl 90、99、111行 | 半径更新、随伴の恒等式 |
| II (1)〜(24) | 更新制限と4種類の例 | variants.jl、examples/part2 | ケース別に検証 |

> 同じ行列演算で複数の式を評価する。対応表で直接検査、等価な計算、間接検査、差異を区別した。

<div class="refs">equations.md　・　equations.csv　・　参照ページは添付採択稿の通し番号。個別リンクは各表に記載。</div>

---

###### 02　/　PART 1　p.33　脚注 f
# 循環境界では前回採択した初相の感度を使う
最終相の出口 $y=(x_{M,f},w_M,\lambda_M)$ と、初相の静的変数 $a=w_1$ の結合を扱う。

$$
K=[B_w\, C_w\, D_w], \qquad
\Delta H_{yy}=K^\top H_{aa}^{(1)} K+H_{ay}^\top K+K^\top H_{ay}
$$

| 計算の時点 | `cyclic_boundary = :paper` の動作 |
|---|---|
| 初回 | 過去の感度がないため、終端の曲率補正をゼロとする |
| 後退時 | 前回の $K$ と偏微分で終端を補正し、現基準点の直接項を初相に一度だけ加える |
| 前進時 | 初相から順に新しい状態、制御、残差を計算。予測変化に混合項を一度だけ含める |
| 採択・棄却 | 採択なら次回用の感度を更新し、棄却なら保持する |

> 脚注にない初期化と基準点の移動は実装上の判断。従来の同一反復方式も `:coupled` で比較できる。

<div class="refs">src/recursive/cycle.jl 30–83行　・　src/recursive/solve.jl 201–207行　・　test/recursive.jl 71行</div>

---

###### 03　/　循環境界の独立検算
# 同じ鞍点解に、前回感度で19回、同時連成で2回
独自の2相問題。全8変数の連立方程式から $w^*=(-1,1)/14,\ \lambda^*=(-4,-6),\ J^*=8$ を得た。

![w:1070](assets/cycle.svg)

> 前回感度を使う方式は18回採択し、KKT残差は $9.00\times10^{-9}$。この例では同時連成が速かった。

<div class="refs">examples/part2/cycle.jl　・　results/cycle-paper.csv　・　results/cycle-coupled.csv　・　判定回数は最終確認を含む。</div>

---

###### 04　/　実行前に選ぶ停止条件
# 有効にした条件をすべて満たすと停止する
無次元の線形二次問題の例。各値をモデルの単位に合わせ、使わない項目は省略するか `false` にする。

<div class="pair"><div>

```toml
[optimality]
expected_reduction = 1e-10
primal_feasibility = 1e-9
dual_feasibility = 1e-9
stationarity = 1e-9
complementarity = 1e-9
kkt_residual = 1e-9
minimum_reduced_eigenvalue = 0.0
```

</div><div>

**上限以下で合格する6項目**

予測変化の絶対値、主・双対実行可能性、停留性、相補性、KKT残差。KKT残差は予測変化を除く4項目の最大値。

**下限を厳密に超える1項目**

シフト前の局所縮約曲率。制御・静的変数は最小化、乗数は最大化のため符号を反転して調べる。

</div></div>

> 表を省略すると従来の判定を使う。閾値の比較には、更新を試す前の基準点で測った値を用いる。

<div class="refs">Part 1 §5.4.3　・　examples/part2/optimality.toml　・　src/recursive/optimality.jl 21–125行　・　test/paper_audit.jl 59行</div>

---

###### 05　/　PART 1 (34), (48), (52)　・　PART 2 (7a)〜(7c)
# 3種類の更新則を10個の係数として保存する
前進時は静的変数、乗数、制御の順に更新する。各係数を計算した基準点もTOMLに残す。

$$
\begin{aligned}
\delta w_+ &= A_w+B_w\delta x_-+C_w\delta w_-+D_w\delta\lambda_-\\
\delta\lambda_+ &= A_\lambda+C_\lambda\delta w_+\\
\delta u_k &= A_k+B_k\delta x_k+C_k\delta w+D_k\delta\lambda
\end{aligned}
$$

| Julia での参照先 | 係数 | 第2相を取り出す例 |
|---|---|---|
| `solution.policy.static` | A, B, C, D | `solution.policy.static.D[2]` |
| `solution.policy.multiplier` | A, C | `solution.policy.multiplier.C[2]` |
| `solution.policy.dynamic` | A, B, C, D | `solution.policy.dynamic.C[2]` |

> 動的 A・B・D が従来の α・β・γ に対応する。C は静的変数への感度で、固定時には列数がゼロになる。

<div class="refs">src/recursive/gains.jl　・　src/recursive/policy.jl　・　test/phase_laws.jl　・　results/lq-policy.toml</div>

---

###### 06　/　PART 2　§4　式 (14)〜(17)
# 10区間すべての制御と状態を解析解で検算した
線は解析解、点はHDDP、縦の破線は相境界。初期状態は全成分1で、制御と接続点の初期推定はゼロ。

![w:1080](assets/lq.svg)

> $u_k^*=(10-k)(-10,-12,-11)^\top/285$ より $J^*=365/285$。全状態の最大絶対誤差は $8.08\times10^{-14}$。

<div class="refs">Part 2 図3　・　examples/part2/linear_quadratic.jl　・　results/lq.csv　・　半径の制限を緩め、接続6成分と終端位置3成分を使用。</div>

---

###### 07　/　PART 2　§5　地球・火星ランデブー
# 598.642 kg に収束したのは惰行を固定した条件
348.79日、40区間、初期1000 kg、最大0.5 N、比推力2000秒。論文の終端質量は598.66 kg。

| 開始条件 | 採択 / 判定 | 等式残差 $f$ | 終了状態 |
|---|---:|---:|---|
| ゼロ推力、全区間可変 | 38 / 44 | $5.26\times10^{-2}$ | 信頼領域の内部反復で停止 |
| 既存解、18区間を惰行に固定 | 55 / 80 | $8.04\times10^{-11}$ | **局所解に収束** |

**局所解の終端誤差**　位置 2.87 m、速度 $7.51\times10^{-9}$ km/s。終端乗数の6成分を保存した。表3とは尺度が異なる。

**初期推定と換算の仮定**　局所例は以前の連続推力解とその乗数を使用した。各区間の力積は始端質量で割り、速度増分に換算した。

> 論文値との差は −18.44 g。初期推定や自由度が異なるため、ゼロ推力開始の再現は課題として残る。

<div class="refs">Part 2 表2・表3　・　examples/part2/orbits.jl 81行　・　examples/part2/verify.jl 62行　・　results/verification.toml</div>

---

###### 08　/　PART 2　§5　推力履歴
# 推力の大きさと3成分を同じ時間軸で確認する
区間始端のインパルスを等価推力で示す。灰色は惰行を固定した区間7〜8と18〜33。

![w:985](assets/mars.svg)

> 全40区間で推力上限と指数質量則を検査した。灰色の区間では推力と推進剤消費がともにゼロになる。

<div class="refs">Part 2 式 (18)〜(20)　・　results/mars.csv　・　慣性系の Fx, Fy, Fz を使用。連続推力の時刻歴とは異なる。</div>

---

###### 09　/　PART 2　§6　多周回
# 多周回4例はすべて信頼領域の計算で停止した
終端条件は長半径 1.95 AU と離心率の二乗ゼロ。脚注 d に合わせ、初期推力率は $10^{-5}$ と仮定した。

| 例 | 飛行日数 | 区間数 | 上限 N | 論文の最終質量 kg | 採択 / 判定 | 最終 $f$ |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 1165.65 | 40 | 0.200 | 655.65 | 12 / 15 | 1.4212 |
| 2 | 2325.30 | 80 | 0.140 | 655.65 | 13 / 16 | 1.3499 |
| 3 | 4650.60 | 160 | 0.050 | 654.75 | 22 / 23 | 0.9659 |
| 4 | 8719.88 | 300 | 0.015 | 651.70 | 13 / 25 | 1.3704 |

**停止理由　`max_lambda`**

信頼領域の二次部分問題で正則化シフトが上限に達した。外側反復の上限は300回。いずれも終端制約の許容値 $10^{-5}$ を満たしていない。

> 無推力での伝播・質量保存試験は通過した。未収束点の最終質量を論文の最適値と比較するのは避けた。

<div class="refs">Part 2 表4、式 (21)〜(22b)　・　examples/part2/orbits.jl 117行　・　test/paper_orbits.jl 28行</div>

---

###### 10　/　PART 2　§7　GTOC4
# 25相の境界126成分を検査し、表7の不整合を確認
表5の軌道要素と表7の時刻・質量を使用した。確認できた全飛行時間は3652.5日。

| 照合対象 | 確認した結果 |
|---|---|
| 天体状態 | 軌道要素からの直接計算と $f,g$ による伝播の最大差は $5.02\times10^{-14}$ |
| 式 (23) の入口 | 出発天体の状態と初期質量を使用。出発過剰速度をゼロと仮定 |
| 式 (24) の接続 | 24相の位置・時刻・質量と最終相の位置・速度で $24\times5+6=126$ |
| 表7の異常 | 全25行で $V_\infty$ の先頭2成分が出発・到着時刻と同じ数値 |
| 追試に必要な情報 | Lambert 初期推定、各相の区間配分と整合する出発速度 |

**境界を満たす値の代入と、飛行後の到達誤差は分けて評価した。** 無推力・過剰速度ゼロで伝播した場合、目標天体との距離は最小でも約5,604万 km 残った。

> 表6の 926.2642 kg は論文値。今回の検査で25相の最適軌道が得られたとは判断できない。

<div class="refs">Part 2 表5〜7、式 (23)〜(24)　・　examples/part2/gtoc4.jl　・　test/paper_orbits.jl 59行　・　results/gtoc4.csv</div>

---

###### 11　/　検証の再実行
# 条件と結果を対にして、未収束の原因を追う
Julia で新しい出力先を指定すると、収束判定、3種類の更新則、数値例の結果が残る。

```sh
julia --project=. examples/part2/verify.jl out-papers
node examples/part2/figures.mjs out-papers out-papers/assets
```

| 目的 | 見るファイル |
|---|---|
| 論文の各式から実装行と単体テストを追う | `equations.md` / `equations.csv` |
| 停止条件を調整する | `examples/part2/optimality.toml` |
| 終了状態、採択回数、残差と乗数を確認する | `out-papers/verification.toml` |
| 循環の感度とKKT残差を追う | `cycle-paper.toml` / `cycle-paper.csv` |
| 地球・火星の推力と状態を確認する | `mars.csv` / `mars-policy.toml` |

> 次の検証対象は、ゼロ推力での方向感度、有効上下限を考慮した信頼領域、多周回の負曲率と変数尺度。

<div class="refs">HDDP単独の計算では比較用ソルバーを読み込まない。表の出力ファイル名は上記コマンドに対応する。</div>
