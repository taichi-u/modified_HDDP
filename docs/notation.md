# 数式と実装の対応表 / Numerical notation

[新しいディレクトリ構成と順逆2相の例](review/2026-12-16-framework/README.md) ・ [MSJL 補足設定](../examples/missions/README.md) ・ [検証スライド](review/2026-12-16-framework/framework.pdf)

論文 Part 1・2 の[枝番ごとの式・実装・試験](review/2026-12-15-papers/equations.md)と[係数の次元・保存方法](review/2026-12-15-papers/README.md#policy)を参照してください。
自由な静的変数がある相では $C_k\delta w$ が寄与し、固定パラメータの単相では $C_k$ が空列になります。
旧形式の `γ` は引き続き乗数感度です。論文の $D_k$ に対応します。

[解説スライド PDF](review/2026-12-15-notation/notation.pdf) ・ [ブラウザー版](review/2026-12-15-notation/notation.html) ・ [Marp 原稿](review/2026-12-15-notation/notation.md)

[モデル入力](../src/hddp/dispatch.jl#L15) は [HDDPPhase](../src/core/problem.jl#L105) に変換され、相配列と同じ [solve](../src/hddp/solve.jl#L27) を呼び出します。[二次近似](../src/hddp/expansion.jl)・[相境界](../src/hddp/interphase.jl) → [後退](../src/hddp/backward_sweep.jl) → [前進](../src/hddp/forward_sweep.jl) の順に追えます。[従来版との数値比較](review/2026-12-16-unified/README.md)

## 1. 制御則 / Feedback law

$$
\delta u_k = \alpha_k + \beta_k\delta x_i + C_k\delta w + \gamma_k\delta\lambda,
\qquad i=\begin{cases} k & \text{forward} \\ k+1 & \text{backward}.\end{cases}
$$

| 記号・コード | 次元 | English | 日本語 |
| --- | --- | --- | --- |
| `traj.x_all` | nx × (N + 1) | state at each node | 各節点の状態 |
| `traj.u_all` | nu × N | control per interval | 各区間の制御 |
| `α` | nu | feedforward increment | 基準点での制御増分 |
| `β` | nu × nx | state feedback | 状態偏差に対するゲイン |
| `C` | nu × nw | static parameter feedback | 静的変数への感度。`δw` は自由な静的変数の増分 |
| `γ` | nu × nc | multiplier feedback | 乗数偏差に対するゲイン |
| `δλ` | nc | multiplier increment | 等式乗数の増分。公開キーワードと保存フィールドは `Δλ` |
| `δx`, `δu` | nx, nu | state and control increments | 状態・制御の増分。各変数と同じ単位 |

`N` は区間数。再帰計算では `nc` は各相の出口の等式数。`nw` はその相で後退計算に使う静的変数の数で、`:coupled` では持ち越した初相の成分も含みます。各ゲインの最後の軸は物理時刻順の区間番号で、後退弧でも順番を変えません。

- [後退計算 / Backward sweep](../src/hddp/backward_sweep.jl) で各区間の `α_k`、`β_k`、`C_k`、`γ_k` を求めます。`Quu` は制御で2回微分した局所費用です。
- [前進計算 / Forward sweep](../src/hddp/forward_sweep.jl) では、境界で `δw` と `δλ` を決め、各節点の `δx` を使って制御増分を求めます。
- [保存した制御則 / Saved policy](../src/io/single_policy.jl) の `policy_delta` は制限前の増分、`policy_control` は制限を反映した指令を返します。比較出力の `method = "linearized"` は静的変数を固定し、返却軌道で別途求めた局所制御則です。

## 2. 微分の添字 / Derivative indices

| 記号 | コード | 1区間または1節点の形 | 意味 / Meaning |
| --- | --- | --- | --- |
| `fx`, `fu` | `diffs.df.dx`, `diffs.df.du` | nx × nx, nx × nu | 状態・入力に対する遷移微分 / transition Jacobians |
| `fxx`, `fxu` | `diffs.df.dxx`, `diffs.df.dxu` | nx × nx × nx, nx × nx × nu | 出力成分が先頭 / output index first |
| `Vx`, `Vxx`, `Vxλ` | `dv.dx`, `dv.dxx`, `dv.dxλ` | nx, nx × nx, nx × nc | 価値関数の微分 / value derivatives |
| `Qx`, `Qu`, `Quu` | 後退計算の局所変数 | nx, nu, nu × nu | 局所費用の微分 / local cost derivatives |

論文が `fux` 順で書かれている場合、`fxu[i, j, l]` が `fux[i, l, j]` に対応します。既存配列の軸順を保持しています。[微分の型](../src/core/differentials.jl) と [低推力モデルへの格納](../src/dynamics/continuous_thrust.jl) で確認できます。

## 3. 比較専用の多点シューティング / Multiple shooting

[変数の配置](../comparison/multiple_shooting/problem.jl) → [伝播と微分](../comparison/multiple_shooting/rollout.jl) → [探索方向と採択](../comparison/multiple_shooting/optimizer.jl)

```julia
δy, μ = shoot_step(
    prob, layout, y, traj.residual,
    G, g, λ, weight, constraint_weights, active_rows
)
```

| 変数 | 次元 | English | 日本語 |
| --- | --- | --- | --- |
| `y`, `δy` | ny | decisions and full step | 静的変数と自由制御、およびその増分 |
| `r` | nc | equality residuals | 接続残差、続いて追加等式の残差 |
| `G` | nc × ny | constraint Jacobian | 制約ヤコビ行列 ∂r/∂y |
| `g` | ny | objective gradient | 目的関数の勾配 |
| `λ`, `μ` | nc | current and trial multipliers | 現在と試行点の乗数。単位は目的関数の単位を各残差の単位で割ったもの |
| `weight` | 1 | proximal curvature | 決定変数の増分に掛かる二次項の係数 |
| `constraint_weights` | nc | row scaling | 制約行の重み。収束判定には重みを掛ける前の残差を使用 |
| `active_rows` | ≤ nc | nonzero sensitivity rows | 感度がゼロでない等式の行番号。入力の上下限制約とは別 |
| `step_fraction` | 1 | applied step fraction | 探索方向に進む割合。無次元 |

`μ` は `shoot_step` が返す試行乗数です。運動方程式の `p.μ` は中心天体の重力パラメータで、ソルバーから独立したモデルのフィールドです。

## 4. 単位と順序 / Units and order

- [MSJL 入出力](../examples/missions/README.md) の位置・速度・質量・時刻・推力は km、km/s、kg、s、N です。二体モデル内の状態は位置を `lsf`、速度を `lsf / tsf`、質量を `msf` で割ります。
- [比較用の射影法](../comparison/projected/throttle_sweep.jl) では `(τ, τd)` で探索し、伝播と保存では `(τ, d)` を使います。スロットル `τ` と方向 `d` は無次元です。[推力履歴](../src/io/history.jl) の `F` は実推力、`h` は流量換算推力で、どちらも N です。
- [複数弧の入出力](../comparison/multiple_shooting/msjl_phases.jl) では `traj.nodes` が物理単位の境界、`traj.phases[i].x_all` が各弧でスケール済みの状態です。後退弧はMSJLとの受け渡し時だけ指令列を反転します。
- `traj` は基準軌道、`traj_new` は試行軌道、`options` は設定、`workspace` は再利用する作業領域です。`is_converged` の条件は手法ごとに異なります。

新しい関数でも、式の記号には短い名前、管理用の値には役割が分かる名前を使います。関数の先頭に、読者が推測しにくい次元・単位・添字順を英語と日本語で併記します。
