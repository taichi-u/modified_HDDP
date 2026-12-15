# HDDP の終了理由と返却点の品質

[PDF・8枚](termination.pdf) ｜ [Marp 原稿](termination.md) ｜ [単独で開ける HTML](termination.html) ｜ [残差と許容値の一覧](results/status.csv)

**HDDP の `solve` から `:solved` を廃止した。** 一次以上の収束を求める処理は `is_converged(st)`、局所二次条件の確認まで必要な処理は `st == :optimal` を使う。比較用の独立ソルバーと以前の保存結果は従来の表記を維持している。

## 指摘された例を再現する

```julia
using HybridDifferentialDynamicProgramming
include("examples/part2/linear_quadratic.jl")

st, t, z = solve(paper_lq(); optimality = (; dual_feasibility = 0.))
@assert st == z.termination_reason == :criteria_met
@assert z.quality == :infeasible && !is_converged(st)
@assert z.optimality.equality_feasibility == 6.
@assert z.optimality.dual_feasibility == 0.
```

[二相LQ](../../../examples/part2/linear_quadratic.jl#L5) には不等式がないので、初期点の双対符号違反はゼロになる。第1相は各軸で初期位置・速度がともに1、ゼロ入力で5区間進む。位置は $1+5\times1=6$ となり、接続先の初期値0とのずれが残る。[回帰テスト](../../../test/paper_audit.jl#L78) は返却値、残差、履歴、制御則を同時に確認する。

| 同じ問題での設定 | 判定回数 | `st` | `z.termination_reason` | `z.quality` | 等式違反 |
|---|---:|---|---|---|---:|
| 双対符号だけ | 1 | `criteria_met` | `criteria_met` | `infeasible` | 6 |
| 標準停止 | 2 | `optimal` | `criteria_met` | `optimal` | 5.22e-14 |
| 標準停止、上限1回 | 1 | `max_iterations` | `max_iterations` | `optimal` | 5.22e-14 |

後二者は `σ = 0.001, Δ_ini = 1e4`。1回目に解を採択している。上限1回では最後の採択後に評価のみ行い、制御則・反復回数・半径・軌道を更新しない。目的値はいずれも $365/285$ と絶対誤差 $10^{-11}$ 以内で一致した。

## 判定の読み方

| `st` または `z.status` | 判定 | `is_converged(st)` |
|---|---|:---:|
| `:optimal` | 一次条件を満たし、適用可能な局所二次検査に合格 | true |
| `:first_order_converged` | 一次条件に合格。二次検査は不合格または未確認 | true |
| `:feasible` | 主制約に合格、一次条件を満たさず停止 | false |
| `:criteria_met` | 指定された条件で停止。主制約が未達 | false |
| `:max_iterations` | 反復上限に到達 | false |
| `:trust_region_failed` | 最小半径で棄却 | false |
| `:numerical_failure` | 伝播、非有限値、行列分解、部分問題などの計算失敗 | false |

- `termination_reason` は標準または指定の停止条件を満たしたとき `:criteria_met`。残りは上限・失敗の3種類。上限・失敗は `status` にも優先して残す。
- `quality` は `:optimal`、`:first_order_converged`、`:feasible`、`:infeasible`、`:unknown` のいずれか。主制約を評価できても微分できない場合は、確認した実行可能性までを示す。初期伝播が成立しない場合は `:unknown`。
- `failure_reason` は `:max_lambda`、`:max_iter`、`:below_band` などの詳細。`:max_iter` は信頼領域の**部分問題**の反復上限。HDDP全体の上限と区別する。詳細がなければ `:none`。
- `optimality` は返却点の指標。微分できない場合や伝播だけの `max_minor_iter = 0` では `nothing`。設定や次元の誤りは例外で知らせる。
- `policy.outcome` は係数を得た後退計算の履歴。一次以上で停止した回は `:converged`、それ以外の条件停止は `:criteria_met`。上限や失敗時には直前に採択した `:accepted` の制御則が残り得る。

## 5条件と二次判定

等式を $\psi=0$、不等式を $g\le0$、不等式乗数を $\mu$ とする。等式乗数 $\lambda$ の符号は自由。すべての上限判定に等号を含める。

| `[quality]` のキー | 返却点で評価する量 | 既定の上限 |
|---|---|---|
| `equality_feasibility` | $\lVert\psi\rVert_\infty$ | `tol_feasible` |
| `inequality_feasibility` | $\lVert\max(g,0)\rVert_\infty$ と制御・静的変数の上下限超過の最大値 | `tol_feasible` |
| `stationarity` | $\lVert\nabla_{u,w}\mathcal L\rVert_\infty$ | `tol_stationarity` |
| `complementarity` | $\lVert\mu\odot g\rVert_\infty$ | `tol_feasible` |
| `dual_feasibility` | $\lVert\max(-\mu,0)\rVert_\infty$ | `tol_feasible` |

`primal_feasibility` は上2項の最大値、`kkt_residual` は5項の最大値。各相の最大違反を取り、相数による希釈を防ぐ。$f=\lVert\psi\rVert_2/M$ は引き続きフィルターとペナルティ更新に使う。単相の直交入力では二乗差に加えて推力ノルム自体の超過を調べ、小さな上限でも従来の物理的な検査を保つ。

停留性はペナルティや信頼領域シフトを含めず、離散随伴で状態遷移と入口条件を消去した後、モデル座標の自由な制御 $u$ と静的変数 $w$ で測る。上下限が一致する固定成分を除く。再帰版は混合制約の状態・静的変数微分と上下限の乗数を含める。単相従来版の不等式乗数は有効行から最小二乗で推定するため、従属する行では乗数が一意でないことがある。異なる単位を混ぜた最大値は座標や目的関数の倍率に依存する。

### 標準設定

標準停止は5条件と $|ER|\leq$ `tol_optimal` をすべて要求する。再帰版は後退計算のスケーリング後の停留性と局所曲率の下限も確認する。

| 設定を省略した場合 | `tol_feasible` | `tol_optimal` | 停留性上限 | 曲率下限 |
|---|---:|---:|---:|---:|
| `RecursiveHDDP` | 1e-9 | 1e-10 | 1e-5 | 1e-13 |
| `HDDP` 単相従来版 | 1e-10 | 1e-10 | 1e-5 | 1e-8 |
| `HDDP` 4変数の再帰アダプター | 1e-10 | 1e-10 | 1e-10 | 1e-13 |

上2行の停留性の既定値は `sqrt(tol_optimal)`、4変数アダプターは `recursive.tol_stationarity`。曲率下限は信頼領域の固有値閾値を既定値とする。入力ファイルの指定があればその値を使う。例えば付属LQRは `tol_feasible = 1e-3` で、残差4.10e-4を許す。MSJL例の等式許容値は3変数が1e-7、4変数が1e-12。研究結果には `quality_tolerances` と実測残差を併記する。

### 二次判定の範囲

一次合格後に、後退計算の正則化前の局所ブロックを有効行の接空間に縮約する。乗数を最大化するブロックは符号を反転する。収集した最小固有値が有限で `minimum_reduced_eigenvalue` の下限を**厳密に超える**ときに `second_order = :passed` とする。下限以下は `:failed` で、正でも小さ過ぎる場合を含む。一次未確認なら `:not_checked`。

遅延循環の交差項が残る場合、明示的な不等式が有効または許容内で境界に近い場合、全ブロックで自由方向がなく最小値が `+Inf` の場合は `:unverified` とする。単相LQR・二重積分器のスカラー推力上限には有効面に自由方向がないため例外にしている。一般の有効な非線形不等式では線形化した局所モデルに $\mu_i\nabla^2g_i$ が欠け得る。`:optimal` はこの条件下での局所判定であり、全時刻をまとめた厳密な二次十分条件や大域最適性の証明は行わない。

## 停止条件と品質の許容値を変える

```toml
[optimality]
kkt_residual = 1e-8
equality_feasibility = 1e-9
minimum_reduced_eigenvalue = 0.0

[quality]
equality_feasibility = 1e-9
inequality_feasibility = 1e-9
stationarity = 1e-8
complementarity = 1e-9
dual_feasibility = 1e-9
minimum_reduced_eigenvalue = 1e-13
```

- `[optimality]` を明示すると、その数値項目をすべて満たした時点で停止する。5条件、曲率、`expected_reduction`、`primal_feasibility`、`kkt_residual` から選べる。個別の省略・`false` は無効。少なくとも1項目は数値にする。
- `[quality]` は標準停止と返却点品質の許容値を上書きする。個別の省略は既定値を採用し、無効化はできない。各表の数値は有限・非負。研究用の停止条件を緩めても品質の許容値は変わらない。
- Julia では `solve(prob; optimality = (; dual_feasibility = 0.), quality = "examples/part2/termination/quality.toml")` のように、各引数に名前付きタプル、辞書、対応する表の入ったファイルを指定できる。同一ファイルに両表があるときは両引数にそのパスを渡す。
- MSJL は補足ファイルのトップレベルから各表を読む。`hddp-result.toml` は `[diagnostics]` に判定結果、`quality_tolerances` に実効値、`criteria` に明示した停止条件、`returned_point` に返却点の指標、`last_test` に試行前の最終検査を保存する。未評価の指標の表は出力しない。CLIは `is_converged(st)` が真なら終了コード0、他の終了ステータスでは2。初期伝播が成立しなければ軌道は保存しない。

## 数値比較

旧版 [89bbeb4](https://github.com/taichi-u/modified_HDDP/commit/89bbeb4b2f3fca00a06444c2d0fb57a8fa46b125) と同じ入力で照合した。Windows、Julia 1.12.6、Julia 4スレッド、BLAS 1スレッド。数値検査に合格した件数と最適化の収束数は分けて集計した。

### 二重積分器

| 判定回 | 予測変化の絶対値 | 最大等式違反 | 停留性残差 | 未達項目 |
|---:|---:|---:|---:|---|
| 196 | 7.81e-12 | 7.04e-16 | 3.27e-5 | 停留性 |
| 197 | 4.33e-13 | 1.40e-7 | 1.46e-6 | 等式 |
| 198 | 3.50e-19 | 4.54e-16 | 1.53e-11 | なし |

![二重積分器の停留性残差](assets/integrator.svg)

[判定履歴](results/integrator.csv) の上限は予測変化と等式が1e-10、停留性が1e-5。3回とも不等式・乗数の符号・相補性の違反はゼロ。旧版から目的値は17.714080848623546から17.71408084861532に変わり、最大制御差は5.51e-7。通常LQR、推力上限付きLQR、MSJLの3変数・4変数の各例は状態・制御・等式乗数と目的値が旧版に完全一致した。

### 論文例と多周回

| 計算 | 確認できたこと |
|---|---|
| [二相LQ・循環境界](results/status.csv) | LQの状態最大誤差8.08e-14、制御最大誤差9.05e-15。循環境界の検算例ではKKT上限1e-8と曲率下限0に等式上限1e-9を追加。19回から21回に進み、等式違反は3.00e-9から4.22e-10に低下 |
| [論文例の検証](results/verification.toml) | 地球・火星は18区間の惰行を固定した局所例で598.64156 kg。ゼロ推力初期値は部分問題の反復上限、多周回の元の4例はシフト上限で停止。GTOC4は境界検査のみ |
| [MSJL 許容値・半径・マスリークの試行](results/msjl.csv) と [再開試験](results/msjl-recheck.csv) | 合計24試行で一次収束16、反復上限2、数値失敗2、最小半径4。標準入力の3変数は曲率3.83e-12が下限1e-8以下、4変数は方向制約のため二次未確認 |
| [4変数で直接計算した48試行](results/summary.csv) | 一次収束3件はすべて例1の極座標表現。曲率ゼロのため二次未達。反復上限16件、数値失敗29件。後者の詳細は `max_lambda` が21件、`max_iter` が8件 |
| [片側判定の延長4試行](results/extended.csv) | 4件とも主制約を満たしたまま信頼領域の最小半径に到達。停留性は1.28e-4〜7.91e-4 |
| [段階的初期化を使った4変数例](results/four-control.csv) | 補助重みをゼロにした `finish` の4件とも一次収束、最小曲率ゼロ。慣性系の独立再伝播で軌道長半径の差は最大2.22 mm |

![延長4試行の主制約違反と停留性残差](assets/extended.svg)

延長例の分母は指定した停止条件の主制約上限1e-10、KKT上限1e-7。品質判定に使った停留性上限1e-5も全例で超過した。旧版の [通常8,110行](../2026-12-15-acceptance/results/iterations.csv) と [延長3,313行](../2026-12-15-acceptance/results/extended-iterations.csv) に対し、各列を全行照合して一致した。返却点を追加評価したため、上限に達した一部の集計欄には旧版で未評価だった値が入る。

## 実装と検査

| 対象 | 実装 | 代表的なテスト |
|---|---|---|
| 停止と品質の分類、数値失敗 | [termination.jl](../../../src/recursive/termination.jl#L32) | [5項目の許容値ちょうどと1刻み超過](../../../test/termination.jl#L11) |
| 残差と随伴 | [optimality.jl](../../../src/recursive/optimality.jl#L85) | [混合制約と乗数の符号](../../../test/paper_audit.jl#L85) |
| 再帰版の返却点 | [solve.jl](../../../src/recursive/solve.jl#L185) | [反復上限、固定成分、非有限値](../../../test/termination.jl#L41) |
| 単相従来版の返却点 | [HybridDifferentialDynamicProgramming.jl](../../../src/HybridDifferentialDynamicProgramming.jl#L302) | [最終採択と制御則](../../../test/policy.jl#L8) |
| 4変数・MSJL出力 | [single.jl](../../../src/recursive/single.jl#L53) 、[msjl.jl](../../../src/util/msjl.jl#L317) | [再読込と誤ったステータスの拒否](../../../test/termination.jl#L91) |

リポジトリ直下から空の出力先へ実行する。以下はパッケージキャッシュを使わない Windows での例。図を描くときは `extended.csv` と `integrator.csv` を同じ入力ディレクトリに置く。

```powershell
$env:OPENBLAS_NUM_THREADS = "1"
julia --project=. --startup-file=no --pkgimages=no --compiled-modules=no --threads=4 scripts/test-windows.jl
julia --project=. examples/part2/termination/run.jl out-status
julia --project=. examples/part2/verify.jl out-paper
julia --project=. examples/part2/relaxation/msjl.jl out-msjl
julia --project=. examples/part2/acceptance/run.jl out-acceptance
python -B examples/part2/acceptance/verify.py out-acceptance
julia --project=. examples/part2/four_control/run.jl out-four
python -B examples/part2/scaling/verify_csv.py out-four
Copy-Item out-acceptance/extended.csv out-status
node examples/part2/termination/figures.mjs out-status out-assets
```

全体テスト2,406件、終了判定例36件、MSJLの推進系と再伝播203件、直接試行・延長・再伝播70,612件、段階的初期化7,620件が各検査群で合格した。別に論文例・終了判定例・CLIを同じプロセスで検査した140件には前述の36件が含まれる。
