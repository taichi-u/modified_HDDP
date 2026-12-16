# 4変数推力での最大原理と惰行の検算

このページの4例は `impulse_kepler` で計算した。推力 [N] は区間先頭の力積に対応する等価値である。[連続推力に切り替えた場合の再伝播と再最適化](../2026-12-16-propagation/README.md) は別に記録した。

[Marp PDF 全9ページ](four.pdf) ・ [HTML](four.html) ・ [原稿](four.md) ・ [実行コード](../../../examples/paper/four_control/run.jl) ・ [数値結果](results/solutions.csv) ・ [比較と各段の記録](results/path.csv) ・ [テスト集計](results/test-summary.txt)

**全580区間のうち噴射した279区間では、方向ベクトルの長さがすべて1になった。** 惰行した301区間は質量変化が厳密にゼロ。噴射時の推力率は263区間で1、残り16区間で0と1の間にある。方向の長さと推力率は別々に検査した。数値例の7,771件と既存の2,041件のテストはすべて合格した。

## 最大原理から何が決まるか

既存の [4変数モデルの推力・消費則](../../../src/dynamics/TwoBodyPropagator.jl#L79-L103) と [許容範囲](../../../src/controls/throttle_direction.jl#L33-L35) を用いる。推力率を $\tau$、方向ベクトルを $d$ とする。

$$
0\le\tau\le1,\quad \|d\|\le1,\quad q=\tau d,\quad
F=T_{\max}q,\qquad \dot m=-\frac{T_{\max}\tau}{g_0 I_{\rm sp}}.
$$

連続時間で燃料を最小化し、方向への追加費用や向きの制限がない場合を考える。最小化の規約でハミルトニアンの制御依存項を $H_u=\tau(b+g^\top d)$ と書く。$g$ は無次元推力 $q$ の係数、$b$ は消費側の係数。終端質量のみを目的関数とする二体問題なら速度と質量の随伴変数 $p_v,p_m$ を使って $g=T_{\max}p_v/m,\ b=-T_{\max}p_m/(g_0 I_{\rm sp})$ となる。

$$
\min_{\|d\|\le1} H_u=\tau(b-\|g\|),\qquad
d^*=-g/\|g\| \quad (\tau>0,\ g\ne0).
$$

内積の下限が $-\|g\|$ なので、噴射時はこの条件下で $\|d\|=1$ となる。各成分は連続値を取る。$\tau=0$ ではどの $d$ も同じ推力・同じ消費を与える。$g=0$ のときもこの式は向きを選ばない。従って噴射時に方向の長さが不足して推力と消費が釣り合わない現象は、非退化な最適解では消えると期待できる。最適化の途中でも消える保証はない。

方向を消去した後の $S=b-\|g\|$ が正なら $\tau=0$、負なら $\tau=1$。ゼロの点ではこの最小化だけで推力率は決まらない。区間にわたってゼロになる特異弧の判定には追加の条件が必要になる。[Liberzon, Calculus of Variations and Optimal Control, p.113](https://liberzon.csl.illinois.edu/teaching/cvoc.pdf#page=123)

## 離散化した問題での検査

[Lantoine & Russell, Part 2](https://doi.org/10.1007/s10957-012-0038-1) の §6、式 (20)–(22) と表4を基にした多周回4例を扱う。[前回と同じ終端条件](../2026-12-15-scaling/README.md) は $\psi=(a/a_*-1,e\cos\nu,e\sin\nu)=0$。地球出発、長半径 $a_*=1.95$ au の円軌道、到着位相と軌道面は自由。初期質量 $M=1000$ kg、比推力 2000 s。初期状態と飛行時間は [orbits.jl 10–16行](../../../examples/paper/orbits.jl#L10-L16) を参照。

4変数での [状態更新](../../../examples/paper/four_control/model.jl#L21-L36) は、[区間先頭で速度を変え、Kepler 伝播する離散近似](../../../examples/paper/scaling/model.jl#L47) である。単位系を SI に揃えると

$$
\Delta v_k=\frac{T_{\max}\Delta t}{m_k}\,\tau_k d_k,\qquad
m_{k+1}=m_k\exp\left[-\frac{T_{\max}\Delta t}{m_k g_0I_{\rm sp}}\,\tau_k\right].
$$

この写像は $\tau$ に対して非線形である。区間一定の制御に、連続時間での二値性をそのまま課す根拠はない。ここでは [離散随伴の計算](../../../examples/paper/four_control/verify.jl#L4-L50) で各区間の $q_k,\tau_k$ を一時的に別変数とみなし、$\mathcal L=1-m_f/M+\lambda^\top\psi$ の偏微分 $g_k=\partial_{q_k}\mathcal L,\ b_k=\partial_{\tau_k}\mathcal L|_{q_k}$ を求めた。$S_k=b_k-\|g_k\|$ は最適方向に沿った局所的な傾きである。

| 判定対象 | 観測した値 | 意味 |
|---|---:|---|
| 全580区間 | $\min\Vert g_k\Vert =1.23\times10^{-3}$ | 方向の係数は全点で非ゼロ |
| 噴射279区間 | $\max\lvert\Vert d_k\Vert -1\rvert=1.11\times10^{-16}$ | 方向の長さは上限 |
| 噴射279区間 | $\max\Vert d_k+g_k/\Vert g_k\Vert \Vert =5.63\times10^{-7}$ | 方向が負の勾配と一致する精度 |
| 惰行301区間 | $\min S_k=+1.18\times10^{-7}$ | 最も有利な向きでも微小噴射は一次で不利 |
| 最大推力263区間 | $\max S_k=-1.04\times10^{-7}$ | 推力率を下げると一次で不利 |
| 中間推力16区間 | $\max \lvert S_k\rvert=8.68\times10^{-9}$ | 推力率の一次条件を満たす |

![ケース1の推力率と傾き](assets/switching.svg)

[ケース1の第28区間](results/case1-direction.csv#L29) は $\tau=0.230219$、$d\simeq(0.146890,0.989153,0)$、$\|d\|=1$。200 mN の上限に対して [実際の等価推力](results/case1.csv#L29) は46.044 mN。$S=-1.39\times10^{-12}$ で、離散解の停留条件と整合する。これだけで連続時間の特異弧とは判定できない。

惰行時には方向を任意に表示できるが、計算用の初期推定に一律 $d=0$ を使うと $\partial_\tau q=d=0,\ \partial_d q=\tau I=0$ となり、推力を通じた一次感度が両方失われる。保存した方向での $b+g^\top d$ が正でも、別の方向に改善の余地が残りうる。そこで全方向を調べる $b-\|g\|$ を使い、[慣性系の7状態でも最急方向への片側差分と照合](../../../examples/paper/scaling/replay.jl#L55-L100) した。差は全惰行区間で $10^{-8}$ 未満だった。

## 最適化の手順と比較

今回加えたのは [多周回の数値例](../../../examples/paper/four_control/model.jl) と検証用コードであり、連続時間ソルバーの既定値は変更していない。射影法・SQP への切り替えはない。[全段のログ](results/path.csv) にあるラベルの意味は次の通り。

| ラベル | 初期値と手順 | 判定結果 |
|---|---|---|
| `direct` | 一定推力率・接線方向から $(\tau,d_R,d_T,d_N)$ で直接計算 | 0/4。ケース1・3は `max_lambda`、2・4は `max_minor_iter` |
| `polar_direct` | 同じ初期値から $(\tau,\theta,\phi,\rho)$ で直接計算 | 0/4。ケース2は `max_iter`、他は `max_lambda` |
| `prepare` | 推力率の初期値からの偏差に一時的な費用を付けて段階計算 | 準備74段中46段が収束。残り28段も返却点を次段の初期値に使用 |
| `finish` | 補助費用をゼロに戻して最終計算 | 4/4。全例で解を更新 |
| `recheck` | 新しい解を方向3成分に戻し、同じ点を再評価 | 4/4。更新なし |
| `previous` | 比較専用。前回の3変数解・乗数から4変数で再評価 | 4/4。更新なし。新しい解の初期値には不使用 |

**各段で質量則を固定した。** [初期推力率](../../../examples/paper/scaling/model.jl#L39-L45) は円軌道間の速度差から概算した一定値。方向を接線方向、$\rho=1$、終端乗数をゼロに初期化した。方向3成分の球制約は、角度と長さを使えば $0\le\rho\le1$ の境界制約で表せる。方向を固定したり事後的に単位長に直したりする操作はない。

$$
d=\rho(\sin\theta\cos\phi,\cos\theta\cos\phi,\sin\phi),\qquad
J_w=1-m_f/M+\frac{w}{N}\sum_{k=1}^N(\tau_k-\tau_0)^2.
$$

[段階計算](../../../examples/paper/four_control/model.jl#L61-L74) の $w=2^{-j}$ はケース1・2で $j=0,\ldots,16$、3・4で $j=0,\ldots,19$。各準備段の反復上限は100、最終段は350。前段の制御と終端乗数だけを引き継ぐ。補助費用を外した $w=0$ の最終段だけを新規の収束解と数えた。準備段の未収束内訳は `max_lambda` 15段、`max_minor_iter` 11段、`active_set_failed` 2段。

- 各段で $\sigma=1$ から開始、最大信頼領域半径は0.1。角度座標の制御スケールは $(1,1,1,0.01)$。直接計算は初期半径0.01、反復上限300。段階計算の初期半径と段数は予備試験で選んだため、座標や補助費用の単独効果は特定できない。
- 準備段の期待改善量・主実行可能性・KKT 残差の上限は順に $10^{-10},10^{-8},10^{-7}$。最終段・直接計算・再評価では [既存の厳しい判定値](../../../examples/paper/relaxation/orbits.jl#L7) $10^{-11},10^{-10},10^{-7}$ を全て満たすことを要求。最小固有値は停止条件に含めず別に調べた。

| ケース | 初期半径 | 準備段の収束 | 準備＋最終の判定数 | 最終段の採択数 / 判定数 | 終端質量 kg | 前回との差 kg | 方向3成分での KKT 残差 |
|---|---:|---:|---:|---:|---:|---:|---:|
| [1](assets/case1.svg) | 0.010 | 16/17 | 565 | 15/16 | 655.901203 | −0.000000015 | 2.49×10⁻¹¹ |
| [2](assets/case2.svg) | 0.010 | 12/17 | 661 | 34/59 | 656.095699 | +0.017691 | 4.30×10⁻¹⁰ |
| [3](assets/case3.svg) | 0.003 | 11/20 | 618 | 116/134 | 654.559866 | −0.116927 | 9.45×10⁻¹⁰ |
| [4](assets/case4.svg) | 0.008 | 7/20 | 1297 | 147/148 | 651.491223 | −0.247204 | 8.68×10⁻⁹ |

前回は [推力率と方向角の3変数](../2026-12-15-scaling/results/solutions.csv) で、準備段に質量平滑化を用い最終段で外した。今回は全段で平滑化を使わない。どちらも最終段の物理的な推力・消費則は一致する。終端質量の差は正負があり、4変数の方が燃料を節約できるとは結論できない。

### 二次条件の扱い

[保存した各指標](results/solutions.csv) のうち、HDDP 内部の `minimum_reduced_eigenvalue` は角度座標で全例ゼロ、方向3成分での再評価 `cartesian_curvature` は全例負。惰行中には方向の自由度が残る。また [局所二次モデル](../../../src/hddp/active_set.jl#L64-L94) は方向球を一次の制約行として処理し、球面制約の乗数付き二階微分をここで加えていない。この指標を、軌道全体の物理的に有効な方向に沿う曲率と同一視できない。

[別計算](../../../examples/paper/scaling/curvature.jl) では噴射時の $\rho=1$ を確認後、惰行を固定し、最大推力で2角、中間推力で2角と推力率を動かす。終端等式の接空間上でラグランジアンの最小固有値 `min_face` は順に $3.74\times10^{-4},6.32\times10^{-5},2.21\times10^{-5},6.71\times10^{-5}$。各最小固有ベクトルに沿った中心差分と絶対誤差 $10^{-8}$ 以内で一致した。検査範囲はこの活動制約面に限られ、大域最適性や連続時間での最適性は保証しない。

## 再実行

依存関係を準備したリポジトリのルートで、未使用の出力先を指定する。計算は Julia、独立な慣性系再伝播は Python 標準ライブラリ、作図は Node.js で実行できる。

```sh
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 examples/paper/four_control/run.jl four-results
python examples/paper/scaling/verify_csv.py four-results
node examples/paper/four_control/switching.mjs four-results four-assets
node examples/paper/scaling/figures.mjs four-results four-assets --thrust-only
```

[出力先](results) には全段を記録した `path.csv` と最終結果の `solutions.csv` に加え、各ケースごとに以下の5ファイルを保存した。

| ケース1の例 | 内容 |
|---|---|
| [case1.csv](results/case1.csv) | 区間の開始・終了日、慣性系推力の各成分と大きさ（N）、前後の質量（kg） |
| [case1-direction.csv](results/case1-direction.csv) | 推力率、局所 RTN 方向、長さ、離散随伴による傾き、方向誤差、消費量。惰行中の方向誤差は未定義 |
| [case1-slopes.csv](results/case1-slopes.csv) | 慣性系の独立な随伴計算、惰行での片側差分、一次条件の誤差 |
| [case1-policy.toml](results/case1-policy.toml) | 角度と長さを使った基準軌道、制御、終端乗数、HDDP 制御則 |
| [case1-cartesian-policy.toml](results/case1-cartesian-policy.toml) | 同じ解を方向3成分で再評価した基準軌道と制御則 |

この例には静的パラメータがない。動的制御則の A・B・D はそれぞれ α・β・γ に対応し、静的変数に掛かる C と静的制御則は空配列になる。
