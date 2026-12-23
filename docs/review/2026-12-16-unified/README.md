# 単相・多相のHDDPソルバー統一

[Marp PDF](unified.pdf) ・ [ブラウザー版](unified.html) ・ [編集用原稿](unified.md) ・ [比較CSV](results/runs.csv) ・ [3回分の全試行](results/attempts.csv) ・ [旧版との差](results/differences.csv) ・ [終端状態](results/endpoints.csv)

5つの組み込みモデルをすべて `HDDPPhase` に変換し、[共通の再帰計算](../../../src/hddp/solve.jl#L27)で解く。従来の単相ソルバーは[比較用](../../../comparison/legacy_hddp/solve.jl)に移した。通常のパッケージ読込では従来版、OSQPを使う旧後退計算、射影法、多点シューティングを読み込まない。継続法や他のソルバーへの切替も追加していない。

![入力と共通の計算経路](assets/flow.svg)

## 1. どこを変えたか

| 処理 | 該当コード | 動作 |
|---|---|---|
| 問題の構築 | [problem.jl](../../../src/core/problem.jl#L85-L116) | `HDDP` は共通の抽象型。モデルと初期推定から `ModelHDDP`、相配列から `RecursiveHDDP` を構築する。どちらも `isa HDDP` |
| 単相の変換 | [dispatch.jl](../../../src/hddp/dispatch.jl#L15-L34) ・ [single.jl](../../../src/hddp/single.jl#L38) | 数値設定を正規化して `solve(HDDP(phase))` を1回呼ぶ。モデル別のソルバー選択を削除 |
| 力学と制御 | [線形](../../../src/core/problem.jl#L105) ・ [低推力](../../../src/dynamics/two_body.jl#L84) ・ [固定角度](../../../src/dynamics/fixed_angle.jl) | LQR、DoubleIntegrator、TwoBodyProblem、TwoBodySundman、DestinySpiral。低推力は3入力・4入力の両方を確認 |
| 反復 | [二次近似](../../../src/hddp/expansion.jl) ・ [後退](../../../src/hddp/backward_sweep.jl#L1) ・ [境界](../../../src/hddp/interphase.jl) ・ [前進](../../../src/hddp/forward_sweep.jl#L1) | 1相でも境界で乗数を更新する。静的変数が空ならその更新は空になる |
| 停止と品質 | [solve.jl](../../../src/hddp/solve.jl#L88-L150) ・ [KKT](../../../src/diagnostics/kkt.jl) ・ [曲率](../../../src/diagnostics/curvature.jl) | 既定の採択は両側判定。終了理由、返却点の品質、二次条件を分ける。`on_iteration` は各判定後の点を通知 |
| 結果 | [履歴と係数](../../../src/hddp/single.jl#L4-L34) ・ [制御則の再生](../../../src/io/single_policy.jl#L13) ・ [MSJL](../../../src/io/msjl.jl#L358) | 単相の状態・制御・乗数と `MVHistory` を維持。`solution.method` とMSJLの `diagnostics.method` に `recursive_hddp` を明記 |

```julia
using HybridDifferentialDynamicProgramming

guess = load_trjdata_from_toml("examples/analytical/lqr/iniguess001.toml")
p = HDDP(LQR(), guess)
opts = (; Δ_ini = 1e5, max_minor_iter = 1000, tol_feasible = 1e-10)
st, history, solution = solve(p; opts..., is_silent = true)
phase = HDDPPhase(p)
st2, rows, result = solve(HDDP([phase]); opts...)
@assert st == st2 == :optimal
@assert solution.u_all == only(result.phases).u
@assert solution.policy.dynamic.B == result.policy.dynamic.B
```

複数相では `solve(HDDP([phase1, phase2]))` を使う。[接続条件と解析解](../../../test/integration/unified.jl#L97)を参照。従来の `RecursiveHDDP(p)` も使える。`typeof(p) == HDDP` のように具象型を直接検査する外部コードは `p isa HDDP` に変更する。モデル固有のフィールドを参照する場合は `p isa HybridDifferentialDynamicProgramming.ModelHDDP` とする。独自の力学は微分可能な `HDDPPhase` のコールバックで指定する。

### 入力による既定値の違い

| 入力 | 初期半径 | 外側判定幅 | 初期罰則 | 停留性許容値 | 等式・不等式許容値 | 反復上限 |
|---|---:|---:|---:|---:|---:|---:|
| 明示的な相配列 | 1 | 0.1 | 1 | $10^{-5}$ | $10^{-9}$ | 500 |
| モデルと初期推定 | 0.1 | 0.1 | 1 | $10^{-5}$ | $10^{-10}$ | 300 |
| 上記のうち4入力の TwoBodyProblem | 0.2 | 0.5 | $10^5$ | $10^{-10}$ | $10^{-10}$ | 300 |

通常の停留性許容値は `sqrt(tol_optimal)`。4入力の TwoBodyProblem だけは $S_u = \operatorname{diag}(0.1,1,1,1)$、$S_\lambda = \operatorname{diag}(10^4 I_3,10 I_3)$ も使用する。付属の [3入力](../../../examples/missions/two_arc_rendezvous/hddp001.toml)・[4入力](../../../examples/missions/two_arc_rendezvous/hddp-native001.toml) は等式・不等式許容値と反復上限をさらに上書きする。明示的な相では `HDDPPhase(p; u_scale, λ_scale)`、モデル入力では `recursive = (; u_scale, lambda_scale, sigma)` で設定する。旧 `trust_region.scaling_for_λ` は全乗数共通のスケールに変換し、ベクトルとの重複指定は拒否する。再帰計算ではスケールが固有値の判定にも影響する。旧版の半径倍率だけを変える操作とは効果が異なる。

`forward.is_saturated=false` を含む既存入力も読み込める。物理上限は常に守る。入力超過の直交推力と線形モデルの初期制御は元データを変更せず上限内に収める。`forward.safe_guard_param` と `backward.safe_guard_param` はそれぞれ Part 2 の制御増分制限と状態フィードバック制限を有効化する。OSQP固有の設定は比較版で使用する。

### 戻り値の読み方

- モデル入力は `(status, MVHistory, Trajectory)`。費用と等式残差は判定後、最適性の履歴は試行前。最終点の判定値は `solution.optimality` にある。
- 相配列は `(status, rows, result)`。各行は試行前の基準点を表す。各相の `x, u, w, λ` は `result.phases[i]` にある。
- 両方で `policy.dynamic.A/B/C/D`、`policy.static.A/B/C/D`、`policy.multiplier.A/C` を取得できる。固定 `p` は自由な `w` に数えない。固定単相の `C` は列数ゼロ。単相ファイルは `hddp-policy-v2`、相配列ファイルは `hddp-recursive-policy-v2` を維持した。単相の `policy.method = :hddp` は保存する制御則の種別を表す。

## 2. 従来版と同じ入力で比較

[比較スクリプト](../../../comparison/legacy_hddp/verify.jl#L118)は、同じ状態・初期制御・乗数・終端条件・物理上限・信頼領域で両版を実行する。`matched` は単位スケール、再帰版の初期罰則1、停留性許容値 $10^{-5}$。半径の下限は $10^{-12}$、上限は $10^6$。固有値の閾値は $10^{-13}$。旧版には再帰版の二乗罰則の自動更新がなく、ゲイン制限、制約の表現、後退時の行列処理も異なる。

| 入力 | 判定回数（旧 → 新） | 再帰版の目的関数 | 目的関数の絶対差 | 終端状態の最大成分差 | 再帰版の等式残差 | 再帰版のKKT残差 |
|---|---:|---:|---:|---:|---:|---:|
| LQR | 2 → 3 | 14.3949617634 | 1.07e−14 | 1.10e−15 | 4.61e−16 | 2.96e−12 |
| 上限制約付きLQR | 44 → 40 | 14.8450768555 | 7.11e−15 | 7.99e−15 | 7.52e−16 | 2.66e−15 |
| DoubleIntegrator | 334 → 276 | 17.7140808486 | 2.49e−14 | 2.22e−15 | 8.88e−16 | 3.28e−8 |
| MSJL 3入力 | 53 → 53 | −0.0499996933 | 6.73e−16 | 1.34e−14 | 9.33e−10 | 6.52e−7 |

上表は4例とも両版で `optimal`。目的関数は元の区間費用と終端費用の和。等式残差は $\lVert\psi\rVert_\infty$。状態と判定値はモデル単位。`differences.csv` の `*_inf` は全要素の最大絶対差、`equality_abs` は両残差ノルムの絶対差。`endpoints.csv` の未使用成分と計算できなかった指標には `NaN` を記録した。`optimal` は局所曲率を含む本実装の判定で、大域最適性を保証しない。

### 解析解とゲインを別々に確認

[旧LQR設定](../../../comparison/legacy_hddp/lqr_config001.toml)は終端許容値 $10^{-3}$ と乗数倍率 $10^{-10}$ を使い、費用14.3930717625、等式残差 $4.10\times10^{-4}$ で停止する。[新設定](../../../examples/analytical/lqr/hddp001.toml)と同じ厳しい終端条件では、両版が[39区間の解析解](../../../test/regression/original.jl#L8)を再現した。

$$
u_k^*=\frac{10(20-k)}{0.15\cdot0.25\sum_{j=1}^{39}(20-j)^2},
\qquad \delta u_k=\alpha_k+\beta_k\delta x_k+C_k\delta w+\gamma_k\delta\lambda .
$$

同じ軌道でも従来版は[直前の状態変化でゲインを制限](../../../comparison/legacy_hddp/backward_sweep.jl#L205)する。LQRで $\beta$ の最大成分差は23.35。旧制限係数だけを $10^3$ から $10^{30}$ に変えると $3.19\times10^{-4}$ まで下がる。さらに再帰版の初期罰則を $10^{-10}$ に下げた場合、$\beta$ は $1.87\times10^{-13}$、$\gamma$ は $1.63\times10^{-17}$ まで一致した。[4条件の結果](results/lqr-gains.csv)は差の要因を調べる専用試験。通常設定には適用していない。

### MSJLの4入力とマスリーク

単位スケールでは旧版は29、29、30判定の後に分解失敗。再帰版は150回で反復上限に達した。両版の等式残差は $3.13\times10^{-7}$ で許容値 $10^{-12}$ を満たさない。`preset` は4入力の付属設定で、同じ初期推定から44判定・30採択で `first_order_converged`。等式残差 $5.01\times10^{-13}$、KKT残差 $2.54\times10^{-12}$、二次条件は `unverified`。複数の数値設定を同時に変更している。推力上限は全試行共通。

#### 反復上限を増やすと収束するか

[追試コード](iteration_limits.jl)と[20条件の結果](results/iteration_limits.csv)。毎回同じ初期推定から開始し、外側の `max_minor_iter` だけを変えた。信頼領域の内部反復上限は150、終端許容値は $10^{-12}$、初期半径は0.2、採択は両側判定のまま。4入力・マスリークなし、制御・乗数の単位スケールと初期罰則1を使った。

| 外側の上限 | 採択数 | 終端残差の最大絶対値 | 乗数の最大絶対値 |
|---:|---:|---:|---:|
| 2 | 2 | 3.13e−7 | 0.183 |
| 150 | 150 | 3.13e−7 | 6.70e7 |
| 500 | 500 | 3.13e−7 | 3.47e8 |
| 1,000 | 1,000 | 3.13e−7 | 7.47e8 |
| 5,000 | 5,000 | 3.13e−7 | 3.94e9 |
| 10,000 | 10,000 | 3.13e−7 | 7.94e9 |

2回目の更新で両区間が $\tau=0$ となり、以降9,998回の状態変化はすべてゼロ。終端位置差の2ノルムは37.67 m、速度差は0.03918 m/s。状態と費用が変わらない場合、[拡張ラグランジアンの実変化](../../../src/hddp/forward_sweep.jl#L63)は $\Delta L=\delta\lambda^\mathsf{T}\psi$ となる。3回目は実変化と予測変化がともに $+9.80\times 10^{-8}$。比 $\rho=1$ で[採択・拡大](../../../src/hddp/acceptance.jl#L15)され、主制約は改善しなかった。推力率ゼロのままでは方向を変えても推力は変わらない。

別に、外側上限150・停留性許容値 $10^{-5}$ で $S_\tau\in\{1,0.1\}$、$S_\lambda\in\{I,\operatorname{diag}(10^4 I_3,10 I_3)\}$、$\sigma_0\in\{1,10^5\}$ の8通りを比較。一次収束したのは3項目をすべて[付属設定](../../../data/msjl/hddp-native001.toml)にした場合で、停留性許容値を $10^{-10}$ に厳しくしても同じ44判定だった。二次条件は未確認。推力率だけを0.1にスケールすると上限延長で残差は1.16e−8から1.61e−10まで改善したが、629判定で半径下限に達した。さらに初期罰則だけを $10^5$ にすると1,193判定後に内部反復上限で数値計算が停止した。

惰行の2例も上限150と10,000を比較した。どちらも下表と同じ108判定・121判定で半径下限に達した。これらの追試でソルバーの既定値は変更していない。

![慣性系の各成分と大きさ](assets/thrust.svg)

[3入力出力](results/msjl3)は質量流量を平滑化したモデル、[4入力出力](results/msjl4)は $\dot m=-T_{\max}\tau/(g_0 I_{\rm sp})$ で惰行時のマスリークなし。1時間の消費量はそれぞれ6.134 gと2.781 g。モデルと終端許容値が異なるため、消費量だけで解法の優劣は判断できない。

### 固定角度の二体問題とスパイラル

[sundman3/4、spiral3/4](../../../scripts/msjl-examples.jl#L23)は1区間・1反復で通過経路を検査した。別に [coast_ 系列](../../../scripts/msjl-examples.jl#L21)で $\mu=1$、角度刻み0.1 rad、3区間、初期推力率1%の短い円軌道・傾斜楕円軌道を解いた。下表は再帰版の結果。 新しい名前と入出力は[軌道例の一覧](../2026-12-16-msjl-cases/README.md)を参照。

| モデル | 既定の停止判定 | 主制約 ≤ 1e−10、KKT ≤ 1e−7 を指定 | 指定時のKKT残差 |
|---|---|---|---:|
| TwoBodySundman 3入力 | 26回、局所最適 | 26回、局所最適 | 5.51e−8 |
| TwoBodySundman 4入力 | 108回、半径下限 | 20回、一次収束 | 3.11e−15 |
| DestinySpiral 3入力 | 3回、局所最適 | 3回、局所最適 | 4.99e−8 |
| DestinySpiral 4入力 | 121回、半径下限 | 2回、一次収束 | 1.55e−15 |

4入力では $\tau=0$ で $\partial F/\partial d=T_{\max}\tau I=0$。方向の退化があるため、一次条件と局所曲率を含む既定の判定を区別した。`kkt` の試行は最初から停止条件を明示した独立実行で、既定値の変更や未収束時の自動再試行はない。代表的な長期遷移の初期推定からの収束性はこの試験では分からない。

## 3. 多相の再検証

![順逆2相と順方向2相の推力履歴](assets/phases.svg)

- [MSJLの順逆2相](results/signed)は、既知の推力を固定し、両相の時間と初期・終端質量を復元した。10回で一次収束、KKT残差 $3.95\times10^{-11}$、接続位置差3.93 mm。独立したRK4再伝播との最大位置差は3.93 mm、再開時の状態差はゼロ。燃料費用を加えた別試行は100回で未収束、主な等式残差は0.17046。[燃料費用の試行と多周回4例の保存解再検査](results/missions.toml)
- [348.79日の遷移](results/transfer)は比較用Multiple Shootingの保存解に摂動を与え、17区間の惰行を固定した。両相を順方向で最適化し、2相目は逆向きにも再伝播して確認した。5判定で `optimal`、終端質量603.264130724 kg、最終KKT残差 $9.34\times10^{-9}$。この値は初期推定から直接求めた結果とは区別する。[再開・初期方向の検査](results/theory.toml)
- 多周回4例は保存済みの制御と乗数から再検査し、4例とも更新0回で一次収束を確認した。新たに未解決の初期推定から解いた件数には含めない。

## 4. 計算時間とメモリ

![共通条件での時間・累積割当量の比](assets/performance.svg)

| ケース | 時間 [ms] 旧 → 新 | Julia累積割当量 [MiB] 旧 → 新 | 履歴と解の保持量 [B] 旧 → 新 |
|---|---:|---:|---:|
| LQR | 1.58 → 2.21 | 1.83 → 3.24 | 9,022 → 9,508 |
| 上限制約付きLQR | 29.58 → 12.53 | 40.29 → 24.83 | 52,755 → 59,349 |
| DoubleIntegrator | 240.27 → 151.80 | 310.94 → 264.40 | 199,080 → 223,039 |
| MSJL 3入力 | 22.82 → 43.88 | 87.32 → 117.85 | 51,086 → 57,830 |

Windows x64、Julia 1.12.6、CPU znver4、Julia 4スレッド、BLAS 1スレッド。各条件で1回準備し、毎回GC後に `@timed` で3回測定。数値は1回目、資源量は3回の中央値を掲載した。保持量は `Base.summarysize((history, solution))`。ネイティブライブラリの割当量やプロセスのピークメモリは含めていない。実行環境をほかの処理と共有しており、絶対時間は環境依存。

## 5. 再現方法

リポジトリのルートで実行する。出力先は毎回新しい場所を指定する。Windowsでは必要に応じて `julia --project=.` に `--startup-file=no --compiled-modules=no --pkgimages=no --threads=4` を追加する。

```sh
julia --project=. scripts/test-windows.jl
julia --project=. comparison/legacy_hddp/verify.jl check-comparison
julia --project=. docs/review/2026-12-16-unified/iteration_limits.jl check-limits
julia --project=. docs/review/2026-12-15-theory/verify.jl check-theory
julia --project=. scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp001.toml check-msjl3
julia --project=. scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp-native001.toml check-msjl4
mkdir check-signed
julia --project=. scripts/run-msjl.jl examples/missions/case001/config001.toml examples/missions/case001/iniguess001.toml examples/missions/case001/hddp001.toml check-signed/result
julia --project=. examples/missions/verify.jl check-signed
python docs/review/2026-12-16-unified/figures.py
```

[全体試験](../../../test/runtests.jl)は2,934件合格、[同条件の比較](../../../comparison/legacy_hddp/verify.jl)は492件合格。比較表の35条件 × 3試行すべてで、返却制御を同一モデルで再伝播した状態と保存状態の最大成分差は $10^{-9}$ 未満。別途、単相・2相検証24件と121件、ミッション検証28件を実行した。試験には未収束や異常終了を正しく記録する確認も含む。図は同梱の `results` を[標準ライブラリのスクリプト](figures.py)で再描画する。
