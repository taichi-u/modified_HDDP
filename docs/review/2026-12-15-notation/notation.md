---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの数式と実装の対応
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
---

###### modified_HDDP　／　実装ガイド　　2026.12.15

# 制御則の α・β・γ をコードで追う

1区間の制御増分を、基準点での増分と2つのフィードバック項に分ける。

$$\delta u_k=\alpha_k+\beta_k\,\delta x_i+\gamma_k\,\delta\lambda$$

| 記号 | Julia での格納先 | 1区間の形 | 意味 |
|:--|:--|:--|:--|
| $\alpha_k$ | `policy.α_all[:, k]` | nu | 基準点での制御増分 |
| $\beta_k$ | `policy.β_all[:, :, k]` | nu × nx | 状態偏差に対するゲイン |
| $\gamma_k$ | `policy.γ_all[:, :, k]` | nu × nc | 乗数変化に対するゲイン |

nx は状態次元、nu は制御次元、nc は等式数。順方向は $i=k$、逆方向は $i=k+1$。

> 前進計算は先に α と γ の項を足し、各節点で状態が求まった時点で β の項を足す。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/backward_sweep.jl#L88-L99">backward_sweep.jl 88–99行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/forward_sweep.jl#L33-L45">forward_sweep.jl 33–45行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/util/policy.jl#L87-L99">policy.jl 87–99行</a></div>

---

###### 02　／　多点シューティング

# 制約の重みは constraint_weights に統一

旧版で制約の重みにも使っていた γ を、乗数フィードバック専用にした。

```julia
δy, μ = shoot_step(
    prob, layout, y, traj.residual,
    G, g, λ, weight, constraint_weights, active_rows
)
```

| 引数・戻り値 | 次元 | 意味 |
|:--|:--|:--|
| `δy`, `μ` | ny, nc | 決定変数の増分と試行乗数 |
| `G`, `g` | nc × ny, ny | 制約ヤコビ行列と目的関数の勾配 |
| `constraint_weights` | nc | 制約の行ごとに掛ける重み |
| `active_rows` | nc 以下 | 感度がゼロでない等式の行番号 |

> 収束は全行の重み付け前の最大絶対残差と、射影勾配の大きさで判定する。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/shooting/optimizer.jl#L112-L120">optimizer.jl 112–120行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/shooting/optimizer.jl#L278-L308">optimizer.jl 278–308行</a></div>

---

###### 03　／　微分と配列

# 混合微分は添字の順で読み替える

論文の $f_{ux}$ と実装の `fxu` は、状態と制御の軸の並びが違う。出力成分はどちらも先頭に置く。

$$\mathrm{fxu}[i,j,\ell]=\frac{\partial^2 f_i}{\partial x_j\,\partial u_\ell}
=\mathrm{fux}[i,\ell,j]$$

| 記号 | 実装 | 1区間・1節点の形 |
|:--|:--|:--|
| `fx`, `fu` | `diffs.df.dx`, `diffs.df.du` | nx × nx, nx × nu |
| `fxu` | `diffs.df.dxu` | nx × nx × nu |
| `Vxλ` | `dv.dxλ` | nx × nc |
| `Quu` | `Quu` | nu × nu |

> 7状態・4制御なら fxu は 7 × 7 × 4。全区間を保存する配列では最後に区間軸が加わる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/util/util_diff.jl#L37-L57">util_diff.jl 37–57行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/model/low_thrust.jl#L158-L174">low_thrust.jl 158–174行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/util/policy.jl#L42-L83">policy.jl 42–83行</a></div>

---

###### 04　／　単位と入出力

# 二体問題では、境界値と弧の状態で単位が変わる

位置・速度・質量の基準量を確認する。逆伝播でも保存軌道の列は物理時刻の昇順になる。

| 変数 | 形 | 単位・順序 |
|:--|:--|:--|
| `traj.nodes` | 7 × 境界数 | km、km/s、kg |
| `traj.phases[i].x_all` | 7 × (N + 1) | モデル内の無次元状態 |
| `traj.phases[i].u_all` | 4 × N | 無次元のスロットルと方向 |
| `F` | 3 × N | 実推力の3成分 [N] |
| `h` | N | 推進剤の流量に対応する力 [N] |

$$F=T_{\max}\tau d,\qquad h=T_{\max}\tau,\qquad \lVert F\rVert=h\lVert d\rVert$$

> N は区間数。方向ベクトルの長さが 1 未満で噴射するときは、実推力の大きさと h が異なる。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/util/thrust_history.jl#L43-L66">thrust_history.jl 43–66行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/src/shooting/msjl_phases.jl#L171-L189">msjl_phases.jl 171–189行</a></div>

---

###### 05　／　回帰テスト

# 変更前と同じ入力で、制御則と出力を照合

比較元は `460bb6c`。Windows 上の Julia 1.12.6 で、4スレッド、BLAS 1スレッドで実行した。

| 検査 | 結果 | 確認した内容 |
|:--|--:|:--|
| パッケージ全体 | 1,545 / 1,545 | 収束判定、感度、境界条件、異常時の終了 |
| 数値例 | 210 / 210 | 単一弧、複数弧、順逆方向、再開 |
| 楕円軌道 | 84 / 84 | 保存量、解析解との位置差 |
| ファイル比較 | 30 / 30 | TOML 24件、CSV 6件。重複を除くと25種類 |

基準の2弧では、到着質量 **603.264131 kg**、最大無次元残差 **6.88 × 10⁻¹¹** を再現した。

> 改行をそろえて出力を比較した。Δλ のキーワードと、既存のTOMLのキーは維持した。

<div class="refs"><a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/test/policy.jl#L1-L36">policy.jl 1–36行</a>　　<a href="https://github.com/taichi-u/modified_HDDP/blob/405cff0e7babdd47ed8b47ca187e28cc6f6b58dd/docs/review/2026-12-12-phases/check-phases.jl#L329-L338">check-phases.jl 329–338行</a></div>
