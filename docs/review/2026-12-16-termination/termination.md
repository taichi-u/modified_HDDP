---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの終了理由と解の品質
style: |
  section td mjx-container {font-size:94%!important}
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

###### 01　/　HDDPの終了判定　　Lantoine & Russell Part 2 §4

# 等式違反が 6 残る点を、収束から除外した

二相の線形二次問題で、双対実行可能性だけを停止条件に指定して再現した。

```julia
st, t, z = solve(paper_lq(); optimality = (; dual_feasibility = 0.))
```

| 検査項目 | 初期点の値 | 許容値 | 判定 |
|---|---:|---:|---|
| 不等式乗数の符号違反 | 0 | 0（停止条件） | 合格 |
| 等式制約の最大違反 | 6 | $10^{-9}$（品質判定） | **不合格** |

この例には不等式がない。符号違反は初期点でもゼロになる。
旧版の `solved` は、新版で `status = criteria_met`、`quality = infeasible` となる。

> 設定どおりに停止し、終端・接続条件が満たされていないことを結果に残す。

<div class="refs">test/paper_audit.jl 78–83行　　examples/part2/linear_quadratic.jl 5–14行　　results/status.csv　dual_only</div>

---

###### 02　/　標準判定　　モデルの座標系で評価

# 一次収束には、同じ点で5条件をすべて満たす

等式を $\psi=0$、不等式を $g\leq 0$、不等式乗数を $\mu$ とする。上下限も検査に含める。

| 検査 | 合格条件 | `[quality]` のキー |
|---|---|---|
| 等式の最大違反 | $\lVert\psi\rVert_\infty \le \epsilon_{\rm eq}$ | `equality_feasibility` |
| 不等式の最大違反 | $\lVert\max(g,0)\rVert_\infty \le \epsilon_{\rm ineq}$ | `inequality_feasibility` |
| 停留性 | $\lVert\nabla_{u,w}\mathcal L\rVert_\infty \le \epsilon_{\rm stat}$ | `stationarity` |
| 相補性 | $\lVert\mu\odot g\rVert_\infty \le \epsilon_{\rm comp}$ | `complementarity` |
| 乗数の符号 | $\mu_i \ge -\epsilon_{\rm dual}\quad(\forall i)$ | `dual_feasibility` |

標準停止には予測変化 $|ER|$ の上限も課す。再帰版は後退計算の停留性と曲率も調べる。

> 全相の最大違反を使う。相数で割った残差はフィルターとペナルティ更新に使う。

<div class="refs">src/recursive/optimality.jl 85–162行　　src/recursive/termination.jl 9–36、65–68行　　src/recursive/solve.jl 51–79、209–211行</div>

---

###### 03　/　戻り値　　上限・失敗の記録を優先

# 停止理由と返却点の品質を別々に読む

`st` は実行結果の要約。`z.termination_reason` と `z.quality` に判定の内訳が残る。

| `st` | 意味 | `is_converged(st)` |
|---|---|:---:|
| `optimal` | 一次条件と適用可能な局所二次条件を確認 | **true** |
| `first_order_converged` | 一次条件を確認。二次条件は未確認または不合格 | **true** |
| `feasible` | 主制約を満たし、一次条件は未達 | false |
| `criteria_met` | 指定条件で停止し、主制約に違反 | false |
| `max_iterations` | 反復上限に到達 | false |
| `trust_region_failed` | 信頼領域の最小半径で試行を棄却 | false |
| `numerical_failure` | 伝播・微分・部分問題などで計算に失敗 | false |

> 二相LQを1回で打ち切ると、終了は max_iterations、採択後の点の品質は optimal となる。

<div class="refs">src/recursive/termination.jl 1–53行　　src/HybridDifferentialDynamicProgramming.jl 299–364、456行　　results/status.csv　paper_cap</div>

---

###### 04　/　研究用の設定　　循環境界を持つ二相の検算問題

# 等式の上限を追加すると、21回目に一次収束した

遅延処理を使う `cyclic_boundary = :paper` で、品質判定を固定し、停止条件だけを変えた。

```toml
[optimality]
kkt_residual = 1e-8
minimum_reduced_eigenvalue = 0.0
equality_feasibility = 1e-9  # 2回目の実験で追加

[quality]
equality_feasibility = 1e-9
```

| 停止条件 | 判定回数 | 最大等式違反 | KKT残差 | 結果 |
|---|---:|---:|---:|---|
| KKT・曲率 | 19 | $3.00\times10^{-9}$ | $9.00\times10^{-9}$ | `criteria_met` |
| 上記に等式を追加 | 21 | $4.22\times10^{-10}$ | $1.27\times10^{-9}$ | `first_order_converged` |

> 遅延させた相間の交差項があるため、二次条件は unverified とした。

<div class="refs">test/recursive.jl 71–91行　　examples/part2/termination/run.jl 37–43行　　results/status.csv　cycle_loose、cycle_eq</div>

---

###### 05　/　標準判定の効果　　二重積分器

# 旧停止点の停留性残差は許容値の3.27倍だった

196回目は $|ER|=7.81\times10^{-12}$、最大等式違反 $7.04\times10^{-16}$。停留性だけが未達だった。

![w:1040](assets/integrator.svg)

> 197回目は等式違反が 1.40 × 10⁻⁷ に増加。198回目に全条件が同時に成立した。

<div class="refs">src/HybridDifferentialDynamicProgramming.jl 323–365行　　results/integrator.csv　判定192〜198回　　旧版 89bbeb4</div>

---

###### 06　/　二次条件　　局所的な曲率検査の適用範囲

# 二次条件を確認できた範囲だけを optimal とする

正則化前の各縮約ブロックについて、有限な最小固有値が設定下限を超えるかを調べる。

| 数値例 | 最大等式違反 | 二次判定 | 理由 |
|---|---:|---|---|
| 論文の二相LQ | $5.22\times10^{-14}$ | `passed` | 最小曲率 $2.00\times10^{-3}$ |
| MSJL 3変数 | $4.00\times10^{-10}$ | `failed` | $3.83\times10^{-12}$ が下限 $10^{-8}$ 以下 |
| MSJL 4変数 | $5.01\times10^{-13}$ | `unverified` | 方向制約が有効 |
| 双対だけで停止したLQ | $6$ | `not_checked` | 主制約に違反 |

有効な非線形制約の線形化だけでは $\mu_i\nabla^2 g_i$ の寄与が欠ける。
MSJLの両例は一次収束。軌道・制御・等式乗数は旧版と全要素が一致した。

> optimal は設定した許容値と局所モデルに依存する。大域最適性は保証しない。

<div class="refs">src/recursive/minimize.jl 89–103行　　src/recursive/termination.jl 40–53、70–77、106–113行　　results/status.csv</div>

---

###### 07　/　多周回4例　　推力率と方向3成分、マスリークなし

# 延長した4試行は、実行可能でも停留性が未達

片側判定の上限を300回から1,500回に延長。主制約は $10^{-10}$、KKT残差は $10^{-7}$ を上限とした。

![w:1040](assets/extended.svg)

> 4試行とも最小半径で停止し、終了理由は trust_region_failed、品質は feasible となった。

<div class="refs">examples/part2/acceptance/run.jl 100–112行　　results/extended.csv　　図の分母は各試行で指定した停止条件の上限</div>

---

###### 08　/　実行結果の利用　　Julia と MSJL

# 解析には返却点の残差と許容値を一緒に使う

最後の更新を採択して上限に達したときは、更新後の点で一度だけ再評価する。

```julia
st, trace, z = solve(prob)
@show st z.termination_reason z.failure_reason z.quality z.second_order
@show z.quality_tolerances z.optimality
@assert is_converged(st)   # 一次以上を要求する解析
```

| `hddp-result.toml` 内の表 | 記録する内容 |
|---|---|
| `diagnostics.criteria` | 明示した停止条件。標準設定では省略 |
| `diagnostics.quality_tolerances` | 実際に適用した品質判定の許容値 |
| `diagnostics.last_test` | 最後に検査した試行前の値 |
| `diagnostics.returned_point` | 出力軌道で評価できた指標 |

> 数値異常などで未評価の指標には、前の反復の値を転記しない。

<div class="refs">src/util/msjl.jl 316–356、374–380行　　scripts/run-msjl.jl 9–18、39–41行　　test/termination.jl 87–130行</div>
