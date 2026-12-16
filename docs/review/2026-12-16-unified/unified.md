---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPソルバーの統一と数値検証
style: |
  section td mjx-container {font-size:94%!important}
  section p:has(>img) {text-align:center}
  section h6 {margin:0 0 6px!important}
  section h1 {line-height:1.26;margin:0 0 13px!important}
  section h1+p {margin:0 0 13px!important}
  section pre {margin:0 0 14px!important;padding:9px 20px!important;line-height:1.3!important}
  section pre code {line-height:1.3!important}
  section th,section td {padding:5px 14px!important}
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

###### 01　／　実装の変更
# 単相と多相を同じ再帰HDDPで解く
組み込み5モデルのすべてが、相境界を扱う共通の後退計算を通る。

![w:1080](assets/flow.svg)

> 従来の単相ソルバーは `comparison/legacy_hddp` に移した。通常の `solve` から切り替わる経路はない。

<div class="refs">src/core/problem.jl　85–115行　　src/hddp/dispatch.jl　15–34行　　src/hddp/solve.jl　27行以降</div>

---

###### 02　／　入力と戻り値
# モデル入力は1相に変換し、従来の出力形式を保つ
単相の `Trajectory` と相ごとの解の両方で、`solution.method` は `:recursive_hddp` になる。

```julia
p = HDDP(model, iniguess)
status, history, solution = solve(p)

phase = HDDPPhase(p)
status, rows, result = solve(HDDP([phase]))
status, rows, result = solve(HDDP([phase1, phase2]))
```

| 比較する項目 | モデル入力 | 相配列 |
|---|---|---|
| 状態・制御・乗数 | `x_all, u_all, λ` | `phases[i].x, .u, .λ` |
| 履歴の費用・等式残差 | 採択を反映した点 | 試行前の点 |
| 保存するゲイン | 固定パラメータで静的項は空 | 各相の動的・静的・乗数の制御則 |

> 既定値は入力形式に依存する。両方の入口を比較するときは、変数のスケール・罰則・半径・許容値をそろえる。

<div class="refs">src/hddp/single.jl　4–34行、38–105行　　test/integration/unified.jl　6–106行</div>

---

###### 03　／　同じ設定で従来版と比較
# 両版が収束した代表4例では、目的関数差は最大 2.49 × 10⁻¹⁴
初期状態・初期制御・乗数・終端条件・信頼領域を共通にした。判定回数には棄却と停止判定も含む。

$$
J=\sum_{k=1}^N L_k+\phi(x_f),\qquad
\Delta x_f=\lVert x_{f,\mathrm{new}}-x_{f,\mathrm{old}}\rVert_\infty
$$

| ケース | 判定回数（旧 → 新） | 再帰版の $J$ | $\lvert\Delta J\rvert$ | $\Delta x_f$ |
|---|---:|---:|---:|---:|
| LQR | 2 → 3 | 14.3949617634 | 1.07 × 10⁻¹⁴ | 1.10 × 10⁻¹⁵ |
| 上限制約付きLQR | 44 → 40 | 14.8450768555 | 7.11 × 10⁻¹⁵ | 7.99 × 10⁻¹⁵ |
| DoubleIntegrator | 334 → 276 | 17.7140808486 | 2.49 × 10⁻¹⁴ | 2.22 × 10⁻¹⁵ |
| MSJL 3入力 | 53 → 53 | −0.0499996933 | 6.73 × 10⁻¹⁶ | 1.34 × 10⁻¹⁴ |

> 4例とも両版で `optimal`。状態差は各モデルの内部単位で比較した。制御履歴の最大成分差は 3.63 × 10⁻⁹ 以下。

<div class="refs">comparison/legacy_hddp/verify.jl　70–105行、134行以降　　results/runs.csv　　results/differences.csv</div>

---

###### 04　／　LQRの解析解
# 旧設定で費用が小さかった理由は、終端に残った誤差
39区間の位置・速度をともにゼロにする。速度増分は $0.25u_k$、位置の刻みは $0.15$。

$$
q_k=20-k,\quad \sum_k u_k=0,\quad 0.0375\sum_k q_k u_k=10
$$

$$
\min \sum_k u_k^2
\quad\Longrightarrow\quad u_k^*=\frac{10q_k}{0.0375\sum_j q_j^2}
$$

| 設定 | 終端許容値 | $\lVert\psi\rVert_\infty$ | 費用 |
|---|---:|---:|---:|
| 従来版の旧サンプル | 10⁻³ | 4.10 × 10⁻⁴ | 14.3930717625 |
| 従来版・比較条件 | 10⁻¹⁰ | 1.56 × 10⁻¹⁵ | 14.3949617634 |
| 再帰版・比較条件 | 10⁻¹⁰ | 4.61 × 10⁻¹⁶ | 14.3949617634 |

> 旧サンプルの乗数倍率 10⁻¹⁰ も比較時は 1 にそろえた。新サンプルでは制御39点を解析解と直接照合する。

<div class="refs">data/lqr_config001.toml　　comparison/legacy_hddp/lqr_config001.toml　　test/regression/original.jl　8–21行</div>

---

###### 05　／　制御則の比較
# LQRの軌道が一致しても、ゲインには差が残る
従来版の状態フィードバック制限 $b$ と再帰版の二乗罰則 $\sigma$ を個別に変えて調べた。

$$
\delta u_k=\alpha_k+\beta_k\delta x_k+C_k\delta w+\gamma_k\delta\lambda,
\qquad C_k\in\mathbb R^{1\times 0}\ \text{(LQR)}
$$

| 旧版の制限係数 $b$ | 再帰版の $\sigma$ | $\beta$ の最大成分差 | $\gamma$ の最大成分差 |
|---:|---:|---:|---:|
| 10³ | 1 | 23.35 | 1.14 × 10⁻³ |
| 10³ | 10⁻¹⁰ | 23.35 | 1.14 × 10⁻³ |
| 10³⁰ | 1 | 3.19 × 10⁻⁴ | 1.12 × 10⁻⁷ |
| 10³⁰ | 10⁻¹⁰ | 1.87 × 10⁻¹³ | 1.63 × 10⁻¹⁷ |

従来版は $\lVert\beta_k\delta x_k\rVert_2$ を $\alpha_k$ の大きさに応じて制限する。

> 制限を実質的に外した比較で差が縮んだ。下段の極端な設定は要因の切り分けにだけ使った。

<div class="refs">comparison/legacy_hddp/backward_sweep.jl　205–213行　　src/hddp/interphase.jl　　results/lqr-gains.csv</div>

---

###### 06　／　MSJL・4入力、マスリークなし
# 付属のスケールと罰則で44回目に一次収束
同じ初期推定から、推力率と方向を使う実時間モデルを直接解いた。終端許容値は 10⁻¹²。

| 条件 | 判定回数 | 終端残差 | 終了理由または品質 |
|---|---:|---:|---|
| 従来版・単位スケール | 29、29、30 | 3.13 × 10⁻⁷ | 数値分解に失敗 |
| 再帰版・単位スケール | 150 | 3.13 × 10⁻⁷ | 反復上限 |
| 再帰版・付属設定 | **44** | **5.01 × 10⁻¹³** | **一次収束** |

$$
S_u=\mathrm{diag}(0.1,1,1,1),\qquad S_\lambda=\mathrm{diag}(10^4 I_3,10 I_3),\qquad \sigma_0=10^5
$$

付属設定では停留性許容値も 10⁻⁵ から 10⁻¹⁰ に変更。KKT残差は 2.54 × 10⁻¹² だった。

> 30回の更新を採択。複数の設定を同時に変えており、個々の寄与は分離できない。二次条件は未確認。

<div class="refs">data/msjl/hddp-native001.toml　　src/hddp/single.jl　38–47行　　results/attempts.csv　　results/msjl4/hddp-result.toml</div>

---

###### 07　／　MSJLの出力検算
# 推力の大きさと各成分を、同じ時刻・同じ尺度で比較
ECLIPJ2000の慣性系成分を30分ずつ保持する。3入力と4入力では質量流量のモデルが異なる。

![w:1020](assets/thrust.svg)

> 1時間の消費質量は3入力で 6.134 g、4入力で 2.781 g。状態差と流量式の不一致は最大 5.0 × 10⁻¹⁴ kg。

<div class="refs">results/msjl3/thrust.csv　　results/msjl4/thrust.csv　　縦軸は mN。各区間で Fz はほぼゼロ。</div>

---

###### 08　／　固定角度モデル
# 4入力の惰行付近では、停止条件で結果が変わる
3区間、各 0.1 rad、初期推力率 1%。右欄は主制約 10⁻¹⁰・KKT残差 10⁻⁷ を停止条件に指定した。

| 再帰版のモデル | 既定の停止判定 | 指定した判定 | 指定時のKKT残差 |
|---|---|---|---:|
| TwoBodySundman・3入力 | 26回、局所最適 | 26回、局所最適 | 5.51 × 10⁻⁸ |
| TwoBodySundman・4入力 | 108回、半径下限 | 20回、一次収束 | 3.11 × 10⁻¹⁵ |
| DestinySpiral・3入力 | 3回、局所最適 | 3回、局所最適 | 4.99 × 10⁻⁸ |
| DestinySpiral・4入力 | 121回、半径下限 | 2回、一次収束 | 1.55 × 10⁻¹⁵ |

$$
F=T_{\max}\tau d,\qquad \frac{\partial F}{\partial d}=T_{\max}\tau I
$$

$\tau=0$ では方向への感度が消える。惰行付近で二次条件を課すには、この退化を考慮する必要がある。

> 既定の判定は維持した。検証は円軌道と傾斜楕円軌道の短い例に限られ、多周回の収束性は未検証。

<div class="refs">comparison/legacy_hddp/verify.jl　20–30行　　src/hddp/solve.jl　106–113行　　results/runs.csv の coast_ 系列</div>

---

###### 09　／　計算資源
# 4例のうち2例で高速化し、2例で遅くなった
再帰版 ÷ 従来版。1より左は減少、右は増加。各3回の中央値で、コンパイルとファイル出力は除く。

![w:1070](assets/performance.svg)

> MSJLの3入力は 22.82 → 43.88 ms、累積割当量は 87.32 → 117.85 MiB。ピークメモリは測定していない。

<div class="refs">Julia 1.12.6　Windows x64　Julia 4スレッド、BLAS 1スレッド　　results/attempts.csv　　results/runs.csv</div>

---

###### 10　／　2相の数値例
# 順逆の接続と、保存解を使った遷移最適化を検証
左は既知の推力で質量・時間などを復元。右は比較解に摂動を与え、惰行を17区間固定して再最適化。

![w:1020](assets/phases.svg)

順逆2相は10回で一次収束。順方向2相は5回で局所最適と判定し、終端質量は603.264131 kg。

> 順逆2相をRK4で再伝播した位置差は最大3.93 mm。別の燃料費用付き試行は100回で未収束だった。

<div class="refs">results/signed/thrust.csv　　results/transfer/thrust.csv　　results/missions.toml　　results/theory.toml</div>

---

###### 11　／　検証の範囲
# 収束の確認と、同じ計算を通ることの確認を分けた
比較スクリプトでは35条件を各3回実行した。未収束の試行も集計に残した。

| 検査 | 確認できたこと |
|---|---|
| 組み込み5モデル・8通りの入力 | 同じ設定の1反復で軌道・乗数・履歴の採否・保存ゲインが一致 |
| 2相の解析例 | 接続点 0.5、最小費用 0.5。旧APIの再帰計算とも履歴が一致 |
| 従来版との比較 | 数値例ごとに終端状態・費用・制約・係数・時間・メモリを記録 |
| 返却制御の再伝播 | 105試行で全節点の差が 10⁻⁹ 未満。同じ力学モデルを使用 |
| 4入力の残る課題 | スケールへの依存、惰行時の方向の退化、曲率判定の適用範囲 |

```sh
julia --project=. comparison/legacy_hddp/verify.jl new-results
```

> 全体テスト2,934件と比較スクリプト492件が合格。未収束の事例を正しく報告する試験も含む。

<div class="refs">test/integration/unified.jl　　test/comparison/legacy_hddp.jl　　comparison/legacy_hddp/verify.jl　　README.md</div>
