# 再帰HDDPの構成と順逆2相の検証

[Marp PDF](framework.pdf) ・ [ブラウザー版](framework.html) ・ [原稿](framework.md) ・ [MSJL 入力例](../../../examples/missions/case001) ・ [実測値](results/verification.toml)

組み込み5モデルの再帰計算を `solve(RecursiveHDDP(p))` から呼べるようにした。MSJL の2相例では、既知の推力履歴に対して質量と飛行時間を復元し、一次条件を確認した。燃料費用を課した別試行は未収束。多周回4例は保存済みの解で再検査した。

## 1. 処理を追う順番

| 作業 | 入口 | 確認できること |
| --- | --- | --- |
| 問題を定義する | [core/problem.jl](../../../src/core/problem.jl#L91) ・ [phase.jl](../../../src/core/phase.jl#L1) | 状態・制御、入口写像、自由変数、変数の上下限、伝播方向 |
| 力学と制御を選ぶ | [二体](../../../src/dynamics/two_body.jl#L4) ・ [固定角度](../../../src/dynamics/fixed_angle.jl#L9) ・ [方向](../../../src/controls/throttle_direction.jl) ・ [角度](../../../src/controls/throttle_angles.jl) | 符号付き時間、時間の混合微分、3成分と4成分の変換。角度指令の変換は局所座標の定義と併せて使う |
| 反復と境界処理を追う | [solve](../../../src/hddp/solve.jl#L26) ・ [二次近似](../../../src/hddp/expansion.jl#L42) ・ [相境界](../../../src/hddp/interphase.jl#L24) ・ [循環境界](../../../src/hddp/cyclic_boundary.jl) | 予測変化、採択、棄却、信頼領域、相の接続。既定の循環処理は `:paper` |
| 制御則を追う | [後退計算](../../../src/hddp/backward_sweep.jl#L16) ・ [前進計算](../../../src/hddp/forward_sweep.jl#L8) ・ [ゲイン](../../../src/core/gains.jl#L6) | 式 (34) の $A,B,C,D$ は $\alpha,\beta,C,\gamma$。静的変数4係数と乗数2係数を含め、基準点とともに保存 |
| 返却点を検査する | [実行可能性](../../../src/diagnostics/feasibility.jl#L15) ・ [KKT](../../../src/diagnostics/kkt.jl#L52) ・ [曲率](../../../src/diagnostics/curvature.jl#L4) | 反復を止めた理由、元のラグランジアンの一次条件、二次判定の適用範囲 |
| ファイルを読み書きする | [入力の振り分け](../../../src/io/msjl.jl#L195) ・ [複数相](../../../src/io/msjl_phases.jl#L187) ・ [出力](../../../src/io/msjl_result.jl#L109) | 設定から再帰問題を組み立て、再開用ファイル、制御則、CSV を出力 |

従来の `solve(p::HDDP)` は [互換用の入口](../../../src/hddp/dispatch.jl#L52) を維持した。4入力の `TwoBodyProblem` は再帰版、その他は `hddp/legacy` の単相計算を使う。`LQR`、`DoubleIntegrator`、`TwoBodyProblem`、`TwoBodySundman`、`DestinySpiral` で明示的に再帰版を使うには `RecursiveHDDP(p)` に変換する。固定角度2モデルの今回の確認範囲は3入力・4入力各1区間の写像、費用、1回の後退計算である。

射影法と多点シューティングは [comparison](../../../comparison/README.md) に隔離した。継続法の段階設定は既存の [論文の実験](../../../examples/paper/four_control/model.jl) の中に限定し、公開APIに追加していない。旧 `examples/part2` は [examples/paper](../../../examples/paper)、解析例は [examples/analytical](../../../examples/analytical)、MSJL 例は [examples/missions](../../../examples/missions) に置いた。論文の[式・コード・試験の対応表](../2026-12-15-papers/equations.md)と[CSV](../2026-12-15-papers/equations.csv)の参照を新しいパスに合わせた。過去のPDFに記した旧パスは[変更前の版](https://github.com/taichi-u/modified_HDDP/tree/4b53a0d16dcf7fe2081292201045747272cfdec9)で確認できる。

## 2. 順弧と逆弧をTOMLで指定する

[共通設定](../../../examples/missions/case001/config001.toml)、[初期推定](../../../examples/missions/case001/iniguess001.toml)、[補足設定](../../../examples/missions/case001/hddp001.toml) を使う。[設定項目](../../../data/msjl/README.md) を参照。二体・慣性系・各相1本の等分割弧を対象とする。相は時間順、接続は隣り合う相に限る。両方向の指令を1相に詰めたファイル、非一様な分割、分岐するリンク、任意の多体重力には対応していない。

![2相の接続と自由変数](assets/link.svg)

正の $T_1,T_2$ を内部で使い、逆弧の外部形式は `tof_back = -T₂` とする。順弧から得る終点を $x_F$、逆弧から得る時間的に早い側の状態を $x_B$ とする。接続する7成分を $y$ とし、物理単位で書くと今回の変数と等式は次のようになる。

$$
w_1=(T_1,m_0),\quad w_2=(T_2,m_f,y),\qquad
\psi_1=\begin{bmatrix}S^{-1}(x_F-y)\\(t_1+T_1-t_2+T_2)/s_t\end{bmatrix},
\quad \psi_2=S^{-1}(x_B-y).
$$

実装の $w$ は時間・位置・速度・質量の基準量で割った成分を持つ。$S$ の対角は位置・速度・質量の残差に指定した尺度であり、信頼領域に指定する `w_scale` と独立である。順弧と逆弧の接続は [attach_match](../../../src/io/msjl_phases.jl#L115) と [link_residual](../../../src/io/msjl_phases.jl#L142) で構成する。初期推定は逆伝播から作り、再開時には保存した `match_state` を使う。

### 固定推力で既知解を復元する

4区間の指令を両相とも `optimize_controls = false` で固定した。出発・到着時刻、両端の位置・速度も固定した。目的関数は $J=((m_0-1000)/1000)^2+((T_1-3600)/10^6)^2$ とした。質量は kg、時間は s。初期質量と第1相の飛行時間に既知の目標を与えた検証である。

| 検査 | 初期値 | 返却点 |
| --- | ---: | ---: |
| 出発質量 [kg] | 999.98 | 1000.000000 |
| 到着質量 [kg] | 999.9343019664 | 999.9043019664 |
| $T_1,T_2$ [s] | 3580, 3590 | 3600, 3600 |
| 目的関数 | 8.00 × 10⁻¹⁰ | 2.89 × 10⁻²⁷ |
| 最大主制約違反 | 4.96 × 10⁻⁵ | 1.31 × 10⁻¹¹ |
| KKT 残差 | 4.96 × 10⁻⁵ | 3.95 × 10⁻¹¹ |

10回の判定、採択1回で `first_order_converged`。`second_order = "unverified"`。各相から接続変数 $y$ への x 方向の残差は約 1.31 m。位置の基準量が $10^8$ km のため、無次元の許容値 $10^{-10}$ は各成分で10 mに相当する。直接の $\|r_F-r_B\|_2$ は 3.9261 mm、速度差は 1.4142 × 10⁻¹² km/s、質量差は 2.27 × 10⁻¹³ kg。時刻条件は丸め前の飛行時間から求めると約 1.08 × 10⁻⁷ s の差で、CSV の絶対時刻では同じ浮動小数点値になる。

![各成分と推力の大きさ](assets/thrust.svg)

区間ごとに推力は慣性系で一定。4変数は $F=T_{\max}\tau d$、$\dot m=-T_{\max}\tau/(g_0 I_{\rm sp})$ とし、ゼロ推力率で消費しない。この例で $\|d\|=1$ を確認後、[別の RK4](../../../examples/missions/rk4.jl) で CSV から各区間を240分割して出発点から積分した。接続点で積分をリセットせず、両相の節点と比較した。最大差は位置 3.926 mm、速度 1.415 × 10⁻¹² km/s、質量 7.50 × 10⁻¹² kg。消費量 0.0956980 kg に対し質量収支の誤差は 1.63 × 10⁻¹³ kg。方向の大きさが1未満の場合は `flow_equivalent_N` を消費の計算に使う。

[更新推定](results/result/iniguess001.toml) ・ [結果と再開条件](results/result/hddp-result.toml) ・ [制御則](results/result/hddp-policy.toml) ・ [状態](results/result/states.csv) ・ [推力](results/result/thrust.csv) ・ [収束履歴](results/result/convergence.csv) ・ [推力の大きさ](results/result/figures/thrust-magnitude.pdf) ・ [XYZ各成分](results/result/figures/thrust-components.pdf) ・ [4段の推力図](results/result/figures/thrust-history.pdf)

### 燃料費用の試行と制約の独立性

[別の設定](../../../examples/missions/case001/fuel.toml) では目標項を外し、$0.05\sum_i(m_{i,\mathrm{early}}-m_{i,\mathrm{late}})$ を最小化した。位置、速度、質量、時間の基準量を 10⁴ km、0.001 km/s、1 kg、100 s に変更し、変数の尺度も変えた。推力は固定。100回のうち76回を採択し、`max_iterations` で終了した。[最終点](results/fuel/hddp-result.toml) は `infeasible`。主制約違反 0.17046、停留性残差 3.16 × 10⁸。$T_1=3000$ s、$T_2=4200$ s、$m_0=1050$ kg で3変数が上下限に達した。[反復履歴](results/fuel/convergence.csv)

独立に [接続ヤコビアン](../../../examples/missions/link_rank.jl) を調べた。初期推定の $T_1,m_0,T_2,m_f$ を中心差分、共有状態の7列を解析式で求め、各列に `w_scale` を掛けた行列を特異値分解した。最大特異値の $10^{-10}$ 倍を閾値とした。差分幅を3通りに変えた[結果](results/rank.csv)は両例とも15行11列、階数11で一致した。条件数は復元例で約 3.61 × 10⁵、燃料費用の例で約 5.10 × 10³。列の独立性は保たれるが、行には少なくとも4次元の従属関係があり、制約の一次変化をゼロに保つ自由方向も残らない。

この試行だけで未収束の原因を一つに特定できない。燃料最小化の検証には制御を自由にし、等式の独立性、推力上限、質量収支、返却点のKKT条件を再確認する必要がある。今回の復元結果から燃料最適性は主張しない。

## 3. メモリと回帰検査

[作業領域](../../../src/core/workspace.jl) を1回の計算ごとに用意し、同時実行時には共有しない。`empty!(workspace)` で保持している区間微分と作業行列への参照を解放する。境界の微分はいずれの方式でも保持する。

```julia
using HybridDifferentialDynamicProgramming
workspace = HDDPWorkspace(storage = :recompute)
status, trace, solution = solve(problem; workspace)
empty!(workspace)
```

区間の非線形写像の入力を $(x,w,u)$ に絞り、乗数と持ち越す初相変数の恒等写像は一次微分に残した。二階の縮約は $D^\mathsf{T}V_{zz}D+\sum_j V_j\nabla^2F_j$ に含める。更新前後の両方で必要な交差項を保つ。[実装](../../../src/hddp/expansion.jl#L28) ・ [制御則と履歴の一致試験](../../../test/unit/workspace.jl)

![解析例のメモリ比較](assets/memory.svg)

状態7、制御4、静的変数0、終端乗数6、1万区間。解析解がゼロ入力となる[二次費用の問題](../../../examples/analytical/memory.jl)を使った。全方式で1判定、`:optimal`、目的関数・主制約違反・KKT残差はゼロ。旧版は `4b53a0d`。固定乱数の全体試験とは別に、各方式を個別のプロセスで測定した。Julia 1.12.6、4スレッド、BLAS 1スレッド。16区間で準備後、各回の前に GC を実行し、制御則の記録を無効化。時間と累積割り当ては3回の中央値で、最大 RSS は起動・コンパイル・測定準備を含むプロセス全体の値。実行環境は他の処理と共用した。[測定値](results/memory.csv)

| 方式 | 区間の二階微分保持 [MiB] | 展開全体 [MiB] | 最大RSS [MiB] | 累積割り当て [MiB] | 時間 [s] |
| --- | ---: | ---: | ---: | ---: | ---: |
| 変更前 | 154.34 | 197.46 | 1483.7 | 2274.6 | 0.842 |
| `:store`（既定） | 64.62 | 109.03 | 1381.2 | 2054.9 | 0.730 |
| `:recompute` | 0 | 1.76 | 1220.2 | 3812.9 | 1.185 |

`:recompute` の0は全区間分のテンソルを保持しないことを表す。各区間の作業メモリと再計算は必要になる。`:store` の二階微分保持量は $7(7+4)^2\cdot10^4\cdot8$ バイトで、変更前より58.1%減った。最大 RSS の減少は同じ比較で6.9%だった。

## 4. 再現手順と確認範囲

プロジェクト直下で実行する。新しい出力先を使う。Windows のパッケージイメージが制限される環境では、各コマンドの `julia` の直後に `--startup-file=no --compiled-modules=no --pkgimages=no` を加える。

```sh
julia --project=. --threads=4 scripts/test-windows.jl
julia --project=. --threads=4 scripts/run-msjl.jl examples/missions/case001/config001.toml examples/missions/case001/iniguess001.toml examples/missions/case001/hddp001.toml result --plot
julia --project=. --threads=4 examples/missions/verify.jl .
julia --project=. --threads=4 examples/missions/link_rank.jl rank.csv
julia --project=. --threads=4 examples/analytical/memory.jl store 10000
julia --project=. --threads=4 examples/analytical/memory.jl recompute 10000
node docs/review/2026-12-16-framework/figures.mjs
```

旧版の `src` を別の場所に展開した場合、`examples/analytical/memory.jl before 10000 PATH_TO_OLD_SRC` として比較する。図の生成スクリプトはこの文書と同じディレクトリの `results` を読む。描画だけを再試行する場合は `julia --project=. scripts/plot-thrust.jl result/thrust.csv result/figures` を使う。

- [全体試験](../../../test/runtests.jl) は単体、結合、回帰、物理、比較用の5群。Windows、Julia 1.12.6 で2,651件すべて合格した（パッケージ読み込みを除く8分41秒）。単相CSVは後退計算失敗時に欠測した指標を反復番号で照合し、該当行に `NaN` を残す。[欠測・順逆2相・再開の試験](../../../test/integration/msjl_recursive.jl)
- [数値検算](../../../examples/missions/verify.jl) は28項目。復元例で `:store` と `:recompute` の採択列とKKT残差が一致し、再開時の全節点状態の最大差は無次元でゼロ。燃料費用の試行は終了状態の保存も検査した。
- 保存済みの離散力積・多周回4例では制御と乗数の読み込み後に各1回判定し、4例すべてで更新なしの一次収束を確認した。全状態の差はゼロ。初期推定からの直接収束はこの検査の対象外。[各例の質量とKKT残差](results/verification.toml)
- 348.79日例は[比較用の初期推定](../2026-12-12-phases/results/transfer/iniguess.toml)を[補足設定](../../../examples/missions/transfer.toml)で読み、再帰HDDPで再伝播した。終端質量 603.26413073 kg は入力値であり、接続位置の差は 9.64 mm。`max_minor_iter = 0` のため、最適化もKKT評価も行っていない。
