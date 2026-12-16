---
marp: true
theme: default
size: 16:9
paginate: true
math: mathjax
title: modified_HDDP コード調査
description: 該当行、数式、反例、影響と修正方針
footer: 'modified_HDDP / d4c3f39 / 2026-10-05'
style: |
  section { background: #fff; color: #163447; font-family: 'Yu Gothic', 'Meiryo', sans-serif; font-size: 25px; line-height: 1.48; padding: 48px 58px 48px; justify-content: start; }
  h1 { font-size: 39px; line-height: 1.3; color: #163447; margin: 0 0 25px; font-weight: 700; }
  h2 { font-size: 29px; color: #007f82; margin: 6px 0 16px; }
  h3 { font-size: 24px; color: #007f82; margin: 4px 0 14px; }
  p { margin: 10px 0; }
  strong { color: #007f82; }
  a { color: #007f82; text-decoration: none; }
  code { font-family: Consolas, 'Yu Gothic', monospace; font-size: .86em; }
  pre { background: #f0f4f6; border: 0; border-left: 5px solid #007f82; border-radius: 0; padding: 18px 20px; font-size: 20px; line-height: 1.5; }
  pre code { font-size: 1em; }
  table { font-size: 22px; width: 100%; margin: 12px 0; }
  th { background: #163447; color: white; }
  th, td { padding: 10px 14px; border-color: #dae2e6; }
  tr:nth-child(2n) { background: #f5f8f9; }
  .cols { display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 32px; align-items: start; }
  .wide-left { grid-template-columns: 1.06fr .94fr; }
  .cols img { width: 100%; height: 355px; object-fit: contain; }
  .source { font-size: 16px; color: #596d79; margin-top: 17px; line-height: 1.5; }
  .note { font-size: 20px; color: #596d79; }
  .finding { font-size: 20px; color: #ce4b41; margin-bottom: 14px; font-weight: 700; }
  .big { font-size: 33px; }
  .small { font-size: 22px; }
  .compact { font-size: 22px; }
  .compact table { font-size: 20px; }
  .compact pre { font-size: 18px; }
  .compact h1 { font-size: 36px; margin-bottom: 18px; }
  section.cover { background: #163447; color: white; justify-content: center; }
  section.cover h1 { font-size: 59px; color: white; margin: 0 0 35px; }
  section.cover h2 { color: #91d5cf; font-size: 32px; }
  section.cover p { color: #d1dfe7; font-size: 24px; }
  section.cover strong { color: white; }
  footer { font-size: 14px; color: #738590; bottom: 19px; }
  section::after { font-size: 15px; color: #738590; bottom: 19px; }
  .katex-display, mjx-container[display='true'] { margin: 16px 0 !important; }
---
<!-- _class: cover -->
<!-- _footer: '' -->
<!-- _paginate: false -->

# modified_HDDP<br>コード調査

## 該当行、数式、反例から見る9件の問題

対象コミット **d4c3f39**　2026年10月5日

ご指摘の状態差分と制約判定を起点に、<br>ソルバー・モデル・入出力の処理を確認

---
# 調査範囲と根拠の強さ

| 対象 | 確認内容 |
|---|---|
| ソルバー | 反復更新、前進・後退計算、信頼領域QP |
| モデル | LQR、DoubleIntegrator、TwoBody、Sundman、Destiny |
| 周辺処理 | 軌道データ入出力、既存テスト、依存関係・CI |

**静的確認**：元ソースの処理順・参照先・数式を照合。
**独立した数値検証**：Pythonで反例とソース条件を確認。
**Julia既存テスト**：DLLキャッシュを無効にして **41 / 41件成功**。

<p class="note">9件はソースから確認できる欠陥・入力条件つきの問題。実ミッション全体の収束率や性能への影響は未測定。ソルバー本体は変更していません。</p>

---
<!-- _class: compact -->
# 問題一覧

| ID | 優先度 | 問題 | 主な該当行 |
|---|---|---|---|
| F01 | P1 | 状態差分を計算する前に旧状態を上書き | HDDP本体 322–323 |
| F02 | P1 | 等式制約の符号つき和で実行可能性を判定 | HDDP本体 272 |
| F03 | P1 | LQRの推力上限と飽和処理の定義が不一致 | model_lqr 205 |
| F04 | P1 | 半正定値Hessianの信頼領域QPが失敗 | trustregion_quadprog 44–57 |
| F05 | P1 | 負曲率に沿うQP解を後退計算が捨てる | backward_sweep 86, 93–97, 129 |
| F06 | P2 | Sundman伝播が呼び出し元の初期配列を伸長 | TwoBodySundmanPropagator 240–242 |
| F07 | P2 | 軌道データ生成の既定引数に未定義変数 | util_io 53 |
| F08 | P2 | Destiny終端制約にゼロ除算・非滑らか点 | model_destiny_spiral 187 |
| F09 | P2 | 複数フェーズ入力を受けても第1フェーズだけ使用 | HDDP本体 75–100 |

<p class="note">P1：数値結果・収束判定に関わり先に修正。P2：特定入力やAPI操作で発現。行番号は対象コミットに固定。</p>

---
# HDDPの計算と今回の確認点

$$
\min_{u_0,\ldots,u_{N-1}} J=\sum_{k=0}^{N-1}\ell(x_k,u_k)+\phi(x_N)
$$
$$
x_{k+1}=f(x_k,u_k),\qquad g(x_k,u_k)\leq0,\qquad\psi(x_N)=0
$$

| 処理 | 実装 | 今回の問題 |
|---|---|---|
| 軌道の伝播・微分 | forward_sweep / dynamics | F06, F08 |
| 制御更新の計算 | backward_sweep / trustregion_quadprog | F04, F05 |
| 収束判定・更新の受理 | HybridDifferentialDynamicProgramming | F01, F02 |
| 制約・入出力の定義 | model / util / HDDPコンストラクタ | F03, F07, F09 |

<p class="note">本資料ではソースの「phase constraint」を終端等式制約として説明。LQRの実装は ψ = x_f − x_target。</p>

---
# F01　旧状態を上書きすると差分が消える
<div class="finding">P1　ご指摘の箇所　静的確認・数値反例</div>

<div class="cols">
<div>

```julia
# HDDP本体 322–323行
traj.x_all .= traj_new.x_all
Δx_all .= traj_new.x_all .- traj.x_all
```

本来必要な更新量は
$$\Delta X=X^{new}-X^{old}$$

上書き後は、有限な同じ値どうしを引くため
$$\Delta X=X^{new}-X^{new}=0$$

</div>
<div>

![状態差分の反例](assets/state_increment.svg)

<p class="note">例：旧状態 [2, 4]、新状態 [5, 2]。真の差分は [3, −2]、実装の差分は [0, 0]。</p>

</div>
</div>

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L318-L329">src/HybridDifferentialDynamicProgramming.jl:318–329</a></p>

---
# F01　後退計算のフィードバック制限が働かない

後退計算の135行目は、前回の状態変化を使って $\beta_k$ を縮小する。

$$
a=C\|\alpha_k+\varepsilon\mathbf{1}\|,\qquad
\widetilde\beta_k=\frac{a}{\max(a,\|\beta_k\Delta x_k\|)}\beta_k
$$

| 数値例 | 本来の差分を使う | 実装のゼロ差分を使う |
|---|---:|---:|
| $a=1,\ \beta_k=10$ | $\Delta x_k=3$ | $\Delta x_k=0$ |
| 分母 | $\max(1,30)=30$ | $\max(1,0)=1$ |
| $\beta_k$ に掛かる係数 | $1/30$ | $1$ |

**影響**：有限な $a>0$ では縮小係数が1になり、この保護処理が無効になる。
**修正**：差分を先に計算してから、受理した軌道をコピーする。

<p class="note">前進計算45行目の dx は別計算なので、前進フィードバックそのものが常にゼロになるわけではありません。</p>
<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L134-L138">src/backward_sweep.jl:135</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/forward_sweep.jl#L44-L48">src/forward_sweep.jl:45–48</a></p>

---
# F02　符号つき和は等式制約の誤差を表さない
<div class="finding">P1　ご指摘の式はソルバー本体272行目に存在</div>

```julia
abs(ΔJ_expected) < option.tol_optimal &&
sum(costs.ψ_constr) < option.tol_feasible &&
hddp_status == :backward_success
```

| 終端残差 $\psi$ | $\sum_i\psi_i$ | $\|\psi\|_\infty$ | 現在の実行可能性条件 |
|---|---:|---:|---|
| $[1,-1]$ | $0$ | $1$ | 通過：正負が相殺 |
| $[-10]$ | $-10$ | $10$ | 通過：負なら大きくても通る |
| $[0,0]$ | $0$ | $0$ | 通過：正しいケース |

**等式制約は各成分がゼロに近い必要がある。** $|\sum\psi_i|$ への置換だけでは相殺を防げない。

<p class="note">表は実行可能性の部分条件を評価したもの。solve全体が必ず :solved を返すことを示す実行テストではありません。</p>
<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L270-L278">HDDP本体:270–278</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L241-L244">model_lqr.jl:241–244</a></p>

---
# F02　許容領域をノルムで定義する
<div class="cols">
<div>

![制約残差の許容領域](assets/feasibility_region.svg)

</div>
<div>

現行条件は半平面
$$\psi_1+\psi_2<\tau$$

候補となる条件は
$$\max_i|\psi_i|\leq\tau$$

位置・速度などの尺度が異なる場合は
$$\max_i\left|\frac{\psi_i}{s_i}\right|\leq\tau$$

**収束判定と履歴表示を同じ指標に統一。** 現在の履歴も `sum(ψ)` を保存する。

</div>
</div>

<p class="note">図は ψ/τ で規格化。赤は現在の条件が許す領域、緑は各成分を制限する領域。非有限値の拒否も別途必要。</p>
<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L333-L356">HDDP本体:333, 339, 350, 356</a></p>

---
# F03　LQRの推力上限が二乗されていない
<div class="finding">P1　上限が1以外のとき、解く制約が変わる</div>
<div class="cols">
<div>

```julia
# model_lqr.jl:205
g_all = u_all .^ 2 .-
        model.params.max_thrust
```

$T=\texttt{max\_thrust}\geq0$ とすると
$$g=u^2-T\leq0\iff |u|\leq\sqrt T$$

前進計算の飽和は $|u|\leq T$。
同じ上限にするには $g=u^2-T^2$。

</div>
<div>

![推力上限の相違](assets/thrust_limit.svg)

<p class="note">T=0.8、u=0.85：現行 g=−0.0775、修正案 g=+0.0825。現行上限は約0.8944で約11.8%大きい。</p>

</div>
</div>

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_lqr.jl#L204-L206">model_lqr.jl:204–206</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/forward_sweep.jl#L50-L52">forward_sweep.jl:50–52</a></p>

---
# F03　既存テストは不一致を見逃しやすい

```julia
# test/runtests.jl:27–29
model = LQR(cxf=[1.0e-1, 1.0e-1], max_thrust=0.8)
# 以下は29行目のオプション抜粋
forward=(; is_saturated=false)
```

既存テストは `:solved`、反復数、目的値、終端残差の和を検査する。
**`maximum(abs.(results.u_all)) ≤ 0.8` を検査していない。**

| $T$ | 現行モデルの上限 $\sqrt T$ | 意図する上限 $T$ |
|---:|---:|---:|
| 0.8 | 約0.8944 | 0.8 |
| 1 | 1 | 1：この設定では差が見えない |
| 4 | 2 | 4：こちらは過度に厳しい |

<p class="note">DoubleIntegratorもLQRの制約関数を利用。既存の期待目的値は、制約定義を修正した後に再評価が必要。</p>
<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl#L25-L35">test/runtests.jl:25–35</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_double_integrator.jl#L103-L110">model_double_integrator.jl:107–108</a></p>

---
# F04　解がある線形問題でもCholeskyが失敗
<div class="finding">P1　Hessianが半正定値で最小固有値0のケース</div>
<div class="cols">
<div>

$$\min_{|s|\leq1}q(s)=s$$
$$H=0,\quad g=1,\quad s^*=-1$$

実装の正則化は
$$\lambda=-\lambda_{min}(H)(1+10^{-3})=0$$

`H + λI` は依然としてゼロ行列。
正定値にならず、53–57行で失敗を返す。

</div>
<div>

![ゼロ曲率の有効な解](assets/zero_curvature.svg)

<p class="note">コードの分岐条件と解析解から確認。問題が解けないのではなく、この正則化で正定値性を作れない。</p>

</div>
</div>

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L44-L57">src/trustregion_quadprog.jl:44–57</a></p>

---
# F05　負曲率の改善方向を後退計算が捨てる
<div class="finding">P1　信頼領域QPの戻り値と制御則の再構成が不整合</div>
<div class="cols">
<div>

$$\min_{|s|\leq1}q(s)=-\tfrac12s^2$$
$$H=-1,\quad g=0,\quad s^*=\pm1$$

QP側は境界上の解を作る。
しかし呼び出し側は解を `_` で捨て、正則化行列の逆行列から制御則を再構成する。

**結果：改善できるのに $\alpha=0$。**

</div>
<div>

![負曲率の改善方向](assets/negative_curvature.svg)

<p class="note">赤：再構成されたステップ0。緑：信頼領域内の最小値。モデル値の差は0.5。</p>

</div>
</div>

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/trustregion_quadprog.jl#L69-L85">trustregion_quadprog.jl:69–85</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L85-L97">backward_sweep.jl:85–97</a></p>

---
# F05　ゼロ固有値の切捨てでステップが消える

| 段階 | 反例 $H=-1,\ g=0,\ \Delta=1$ での値 |
|---|---|
| QPの境界解 | $\lvert s\rvert=1$、$q(s)=-0.5$ |
| hard case の正則化係数 | $\lambda=-\lambda_{min}(H)=1$ |
| 戻された正則化行列 | $H+\lambda I=0$ |
| 93–97行の固有値切捨て | 逆行列相当を $0$ とする |
| 制御則の再構成（129行） | $\alpha=-(H+\lambda I)^+g=0$ |

142行の予測変化 $g^T\alpha+\tfrac12\alpha^TH\alpha$ も、この段では0。

**修正方針**：負曲率ケースを明示的に扱い、QP解と制御則を整合させる。
活性制約がある分岐もあるため、単純に全ケースを `α=s` に変えるだけでは不十分。

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/backward_sweep.jl#L119-L147">src/backward_sweep.jl:119–147</a>。solve全体の誤収束は未実行、ここでは局所ステップ消失を確認。</p>

---
# F06　Sundman伝播が初期状態の配列を伸ばす
<div class="finding">P2　同じ伝播オブジェクトを再利用するとサイズが増える</div>
<div class="cols">
<div>

```julia
# 240–242行
x0_ = tbp.x0
append!(x0_, [vec(I10); zeros(1000, 1)])
```

<p class="note">I10 は元コードの10×10単位行列を省略表記。</p>

`x0_` はコピーではなく同じ配列への参照。
追加する要素数は $10^2+10^3=1100$。

$$n_{after}=10+1100\times\text{呼出回数}$$

</div>
<div>

![入力配列の伸長](assets/input_growth.svg)

<p class="note">配列操作の反例。ODEを2回実行した測定ではありません。呼び出し元の入力改変と余分な状態領域が問題。</p>

</div>
</div>

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/dynamics/TwoBodySundmanPropagator.jl#L237-L246">TwoBodySundmanPropagator.jl:240–242</a>。修正案：新しい配列に状態とSTM初期値を連結する。</p>

---
# F07　軌道データ生成の既定引数が未定義
<div class="finding">P2　titleを省略すると公開APIを呼べない</div>

```julia
# util_io.jl:53（改行のみ調整）
function generate_trjdata(results::Trajectory;
    title="HDDP solution: " * file_trjdata, comment="N/A")
```

`file_trjdata` は引数にも、`src/` 内の定義にも存在しない。
既定値の評価時に **`UndefVarError` となるコード**。

| 呼び出し | ソース上の挙動 |
|---|---|
| `generate_trjdata(results)` | 未定義の既定値を評価 |
| `generate_trjdata(results; title="run 1")` | この問題を回避 |
| `save_trjdata_to_toml(results, file_name)` | 内部でtitleを渡すため回避 |

**修正案**：既定値を `"HDDP solution"` とし、title省略のテストを追加。

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/util/util_io.jl#L53-L54">util_io.jl:53</a>、<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/util/util_io.jl#L87-L89">87–89</a>。既存テスト75行目はtitle指定。例外のJulia実行確認は未完了。</p>

---
# F08　赤道軌道でDestiny終端制約が0/0になる
<div class="finding">P2　正当な状態に対して特異な幾何式を使う</div>
<div class="cols">
<div>

$\mathbf h=\mathbf r\times\mathbf v$、$\mathbf n=\mathbf k\times\mathbf h$ とすると
$$\psi=\mu r_t\left(1-\frac{|\mathbf e\cdot\mathbf n|}{\|\mathbf n\|}\right)-\|\mathbf h\|^2$$

赤道軌道では $\mathbf h\parallel\mathbf k$。
したがって $\mathbf n=0$ で比は $0/0$。

例：$\mu=1$、$\mathbf r=(1,0,0)$、$\mathbf v=(0,1,0)$ で **NaN** に相当。

</div>
<div>

![終端制約の分母](assets/node_singularity.svg)

<p class="note">数学的な特異点の確認。近傍での実ソルバーの安定性は別途測定が必要。</p>

</div>
</div>

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_destiny_spiral.jl#L181-L188">src/model/model_destiny_spiral.jl:181–188</a></p>

---
# F08　自動微分は非滑らかさを解消しない

終端制約には $|z|$、$z=\mathbf e\cdot\mathbf n$ が含まれる。

$$
\frac{d|z|}{dz}=\begin{cases}-1&z<0\\+1&z>0\end{cases}
\qquad z=0\text{ では微分が一意に定まらない}
$$

201–209行はこの式を `ForwardDiff` で1階・2階微分する。
**DDPが使う滑らかな二次近似の前提を、特異点で満たさない。**

修正はモデル仕様と合わせて選ぶ。

- 適用範囲を限定するなら、節線の長さや特異条件を入口で検査する。
- 赤道軌道も扱うなら、特異でない幾何表現に制約を再定式化する。
- 平滑化する場合は、元の制約からの誤差と二次微分を検証する。

<p class="note">分母に小さい数を加えるだけでは、元の終端条件と同じ意味になるとは限らない。</p>
<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/model/model_destiny_spiral.jl#L201-L209">src/model/model_destiny_spiral.jl:201–209</a></p>

---
# F09　複数フェーズを受理して第1フェーズだけ読む
<div class="finding">P2　未対応入力を拒否せず、問題の一部を黙って無視する</div>

```julia
# HDDPコンストラクタ 77–80行の参照先
iniguess["phase"][1]["state_node"]
iniguess["phase"][1]["control_fwd"]
iniguess["phase"][1]["lagrange_multiplier"]
iniguess["phase"][1]["static_param"]
```

98行目は `length(iniguess["phase"])` を `m_phase` に保存するが、
その値を使ったフェーズ反復・接続条件の計算が存在しない。

| 入力 | 現行処理 | 必要な契約 |
|---|---|---|
| 1フェーズ | 第1フェーズを読む | 対応済み |
| 2フェーズ以上 | 後続を読み込まない | 全体を扱うか、明示的に拒否 |

<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L75-L102">HDDP本体:75–102</a>。修正案：単一フェーズ限定なら `length(phase) == 1` を検査する。</p>

---
<!-- _class: compact -->
# 既存テストが保証している範囲

| 既存の検査 | 該当行 | 今回不足している観点 |
|---|---|---|
| LQRの状態・目的値・反復数 | test 20–22, 31–34 | 制御上限を直接検査しない |
| DoubleIntegratorの再最適化 | test 82–89 | ゼロ差分以外の受理更新を検査しない |
| `trace[:phase_constraint]` | test 34, 80, 89 | ソルバーが残差の和を記録するため相殺を検知しない |
| TwoBody / Sundmanの解析微分 | test 92–301 | 信頼領域QPの半正定値・負曲率ケースとは別 |
| Destinyのステージ費用微分 | test 305–339 | 終端制約の赤道特異点を検査しない |
| 軌道データ生成 | test 75 | titleを指定し、既定引数を検査しない |

**既存テストの成功だけでは、今回の反例を排除できない。**

<p class="note">今回、既存テスト全体の成否は確定していません。上表はテストコードの静的なカバレッジ分析。</p>
<p class="source">出典：<a href="https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/test/runtests.jl">test/runtests.jl</a></p>

---
# 最初の2件に対する修正案
<div class="cols">
<div>

## F01　差分を先に計算

```julia
Δx_all .= traj_new.x_all .-
           traj.x_all
traj.x_all .= traj_new.x_all
```

確認する性質
$$\Delta X=X^{new}-X^{old}$$

異なる軌道を与えたとき、非ゼロの差分が保存されることを検査する。

</div>
<div>

## F02　成分の大きさで判定

```julia
ψ = costs.ψ_constr
feasible = all(isfinite, ψ) &&
    (isempty(ψ) ||
     norm(ψ, Inf) <= option.tol_feasible)
```

確認する性質
$$\text{feasible}\Rightarrow\forall i,\ |\psi_i|\leq\tau$$

履歴にも同じノルムを保存する。

</div>
</div>

<p class="note">修正案の例示。実コードには未適用。単位・尺度を統一できないモデルでは、制約ごとの規格化を先に設計する。</p>

---
<!-- _class: compact -->
# 修正後に追加する回帰テスト

| ID | 入力・条件 | 必ず確認する結果 |
|---|---|---|
| F01 | 旧状態と新状態が異なる受理更新 | 差分が保持され、保護係数に反映 |
| F02 | $[1,-1]$, $[-10]$, $[0,0]$, NaN | 前2者とNaNを拒否、ゼロを許可 |
| F03 | $T=0.5,0.8,1,4$、飽和ON/OFF | モデルと伝播が同じ上限を使う |
| F04 | $H=0,g=1,\Delta=1$、半正定値行列 | 境界解とKKT残差を確認 |
| F05 | $H=-1,g=0,\Delta=1$ | 改善ステップが制御則まで残る |
| F06 | 同じtbpで伝播を2回 | 入力配列が不変、結果が再現 |
| F07 | title省略でデータ生成 | 既定タイトルを持つデータが返る |
| F08 | 赤道・赤道近傍・$\mathbf e\cdot\mathbf n=0$ | 明確な入力拒否か妥当な有限値 |
| F09 | 2フェーズ入力 | 全フェーズを処理、または明示的拒否 |

<p class="note">数値許容誤差は量のスケールに合わせる。F04/F05では「statusがoptimal」だけでなく、制約・停留性・モデル値を照合。</p>

---
# 修正の順序

## 1　更新と判定の基礎を直す
F01、F02、F03を修正。状態差分、終端残差、制御上限を直接測る。

## 2　信頼領域QPの数理的な契約を直す
F04、F05を修正。正定値・半正定値・不定値を分けて検証し、
QP解と制御更新の対応を確認する。

## 3　入力とAPIの境界を明示する
F06〜F09を修正。入力不変性、既定引数、幾何的特異点、
単一フェーズ限定の扱いをテストする。

<p class="note">その後、LQR・DoubleIntegrator・軌道モデルで統合実行。評価値だけでなく、制約ノルムとステップ量の履歴を比較する。</p>

---
# 付録　信頼領域QPの検証条件

$$\min_{\|s\|\leq\Delta}g^Ts+\tfrac12s^THs$$

対称 $H$ の大域的な解は、適切な $\lambda$ について次の条件を満たす。

$$
(H+\lambda I)s=-g,\quad H+\lambda I\succeq0
$$
$$
\lambda\geq0,\quad\|s\|\leq\Delta,\quad
\lambda(\|s\|-\Delta)=0
$$

| 反例 | 条件を満たす解 |
|---|---|
| F04：$H=0,g=1,\Delta=1$ | $s=-1,\lambda=1$ |
| F05：$H=-1,g=0,\Delta=1$ | $s=\pm1,\lambda=1$ |

<p class="note">逆行列が存在しない場合も、境界上に解は存在する。Cholesky成功や疑似逆行列による停留点だけを判定基準にしない。</p>

---
# 付録　Windows上のJulia実行結果

通常起動ではパッケージDLLが拒否されたが、Julia **1.12.6** で
次の設定を使い、**既存テスト41件すべて成功**。保護設定は変更していない。

```text
--startup-file=no --compiled-modules=no --pkgimages=no
```

LQR **7件**、Double Integrator等 **34件**。読み込みを含め約 **171秒**。
二体・Sundmanの微分、Destinyのコスト微分も既存テストに含む。

| 完了した検証 | 未完了の検証 |
|---|---|
| ソース確認・Julia既存テスト | 9件の欠陥に対するJulia回帰テスト |
| 9群の独立数値反例・ソース条件確認 | 実軌道の収束・性能比較 |
| 数式からの反例と修正方針 | 修正案のJulia統合テスト |

<p class="source">実行：2026-10-05 11:21–11:24 JST、乱数seed 20261005、終了コード0。ログ：julia-windows-tests.log。参考：<a href="https://docs.julialang.org/en/v1/manual/command-line-interface/">Julia公式：起動オプション</a>。既存テストの成功は、指摘した欠陥がないことを意味しない。</p>

---
<!-- _class: compact -->
# 付録　成果物と追跡方法

| ファイル | 内容 |
|---|---|
| `hddp-code-review.md` | 編集可能なMarp原稿。各問題にコミット固定のソースリンク |
| `hddp-code-review.html` | ブラウザーで読むスライド。数式・図を内包 |
| `hddp-code-review.pdf` | 配布・印刷用スライド |
| `numerical_checks.py` | 標準Pythonだけで動く反例・ソース照合スクリプト |
| `evidence.json` | 数値結果、引用箇所、ソースのSHA-256 |
| `assets/` | 数値グラフのSVG・PNG |

対象コミット
`d4c3f39b46ebbae1fe200df75eb555cbf0e2043c`

```text
python docs/review/2026-10-05/numerical_checks.py
```

<p class="note">このスクリプトのPASSは反例の確認を意味し、Juliaソルバーや修正案の正常動作を証明するものではありません。</p>
