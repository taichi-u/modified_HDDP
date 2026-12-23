---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDP の数値例と比較検証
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
  .grid {display:grid;grid-template-columns:1fr 1fr;gap:40px;margin-top:16px}
  .grid h2 {font-size:26px;font-weight:700;color:#006e6b;margin:0 0 12px}
  .grid p {font-size:22px;line-height:1.6}
  .flow {display:grid;grid-template-columns:1fr 90px 1fr;align-items:center;margin:15px 0 20px}
  .flow div:nth-child(2) {font-size:45px;text-align:center;color:#006e6b}
  .flow div:not(:nth-child(2)){border-left:5px solid #08746c;padding:15px 25px;background:#f0f6f7;line-height:1.6;font-size:22px}
  .flow b {color:#006e6b}
  .route {display:grid;grid-template-columns:320px 78px 355px 78px 1fr;align-items:center;margin:26px 0}
  .route .node {font-size:22px;line-height:1.65;padding:18px 17px;background:#edf5f6;border-left:5px solid #007673}
  .route .row {display:flex;flex-direction:column;gap:15px}
  .route .arrow {font-size:47px;text-align:center;color:#407786}
  .route b {display:block;color:#006763;font-size:24px}
  .route .compare {background:#f1f4f8;border-left-color:#627b92}
  .route .compare b {color:#29496a}
  .route .small {font:20px/1.65 Consolas,monospace}
  .route .answer {background:#fff;border-left:0;padding:0}
  .route .answer b {font-size:23px}
---

###### 01　／　HDDP の数値例　　　2026.12.16
# 一つの問題定義を、3つの解法で共有する
矢印はデータの流れを示す。LQR の入力を変えると、比較する全手法に同じ変更が届く。

<div class="route">
<div class="node"><b>問題の入力</b><span class="small">examples/analytical/lqr/</span><br><br>モデルと目標<br>初期状態と制御列<br>HDDP の計算設定</div>
<div class="arrow">→</div>
<div class="row">
<div class="node"><b>通常の実行　src/</b>再帰版 HDDP<br><span class="small">solve(c.problem)</span></div>
<div class="node compare"><b>比較時　comparison/</b>従来版 HDDP<br>多点シューティング</div>
</div>
<div class="arrow">→</div>
<div class="node answer"><b>共通の尺度で照合</b>目的関数と終端誤差<br>制御・状態の最大差<br><br><span class="small">test/comparison/</span></div>
</div>

> `test/hddp.jl` は HDDP 単独の検査、`test/runtests.jl` は比較を含む全体検査を実行する。

<div class="refs">入力　examples/analytical/cases.jl　　　実行　examples/analytical/run.jl　　　照合　comparison/analytical.jl</div>

---

###### 02　／　39区間の制御履歴　　　再帰版 HDDP
# 上限付きの2例では、両端の各8区間で入力が飽和する
初期状態は位置 −10、速度 0。全例で終端の位置と速度を 0 に固定し、全区間の初期入力を 0 とした。

![w:1125 3例の入力履歴](assets/controls.svg)

> 中央は入力を ±0.8 に制限。右は ±1 に制限し、費用を平滑化した絶対値の和に変更した。

<div class="refs">計算値　controls.csv　　　全例で同一の縦軸。左の入力上限 ±100 は表示範囲外。　　　解析解との照合　test/regression/original.jl</div>

---

###### 03　／　同じ入力での解法比較　　　Windows ・ Julia 1.12.6
# 3例とも、再帰版との目的関数差は 10⁻¹² 未満
従来版 HDDP と多点シューティングの結果を再帰版と比較し、各列に2手法のうち大きい差を示す。

| 問題 | 再帰版の目的関数 | 目的関数の差 | 制御の最大差 | 状態の最大差 |
| --- | ---: | ---: | ---: | ---: |
| 最小エネルギー | 14.39496176 | 8.79 × 10⁻¹³ | 7.39 × 10⁻¹³ | 3.95 × 10⁻¹³ |
| 入力上限付き | 14.84507686 | 7.11 × 10⁻¹⁵ | 7.77 × 10⁻¹⁶ | 2.20 × 10⁻¹⁵ |
| 平滑化最小燃料 | 17.71408085 | 2.49 × 10⁻¹⁴ | 3.62 × 10⁻⁹ | 9.06 × 10⁻¹⁰ |

<div class="grid"><div><h2>同じ指標で再計算</h2><p>各解の区間費用と終端費用を足し合わせる。制御は全39区間、状態は全40節点で成分ごとの絶対差を比較した。</p></div><div><h2>終端誤差も確認</h2><p>全9計算の終端誤差は最大 1.55 × 10⁻¹³。多点シューティングの solved は、その手法の終了判定を表す。</p></div></div>

> 入力移動前後で再帰版の全状態、入力、乗数、目的関数、判定回数は3例とも一致した。

<div class="refs">数値　comparison.csv　　差はモデル単位。終端誤差は最大絶対成分。　　検査　test/comparison/analytical.jl</div>

---

###### 04　／　実行手順と確認範囲
# 軌道例13件の入出力は、移動前後で一致した
MSJL 共通の設定・初期推定と HDDP 補足を使い、同じ実行環境で118ファイルを照合した。

| 実行結果 | 件数 | 内容 |
| --- | ---: | --- |
| optimal | 3 | 実行可能性と一次・二次条件を確認 |
| first_order_converged | 5 | 実行可能性と一次条件を確認 |
| 1反復の動作検査 | 4 | 赤道面の軌道条件、交点半径を各2例 |
| 100反復で未収束 | 1 | 順逆2相の燃料費用。最大残差 0.17046 |

```sh
julia --project=. examples/analytical/run.jl --example lqr lqr-run
julia --project=. scripts/run-msjl.jl --example two_arc_rendezvous_4 orbit-run
julia --project=. comparison/analytical.jl --all
```

> 解析例は線形モデル用の TOML、軌道例は MSJL 共通形式を使う。論文固有の例は examples/paper/ にある。

<div class="refs">検査　scripts/check-msjl-examples.jl　　　数値　docs/review/2026-12-16-msjl-cases/examples.csv　　　移動先　data/README.md</div>
