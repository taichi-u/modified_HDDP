# 論文の式と多相 HDDP の実装

> このページは [6504dc6 時点](https://github.com/taichi-u/modified_HDDP/tree/6504dc6618d392d43f5d808e8fd45ad187e22165) の記録です。行番号・循環境界の既定値・保存形式が変わりました。現行版の [Part 1・2 対応表](../2026-12-15-papers/equations.md)と[実行結果](../2026-12-15-papers/README.md)をご覧ください。

[スライド PDF](theory.pdf) ・ [ブラウザー版](theory.html) ・ [Marp 原稿](theory.md) ・ [実装](../../../src/hddp) ・ [式別の対応表](#equations)

G. Lantoine & R. P. Russell, [A Hybrid Differential Dynamic Programming Algorithm for Constrained Optimal Control Problems, Part 1: Theory](https://doi.org/10.1007/s10957-012-0039-0), JOTA 154, 382–417 (2012)。ページは提供された採択稿の通し番号です。

## 検証当時の使い分け

現行版では[全モデルを共通の再帰計算に統一](../2026-12-16-unified/README.md)しています。

| 入力 | 実行される計算 | 保存される制御則 |
|---|---|---|
| `solve(::HDDP)`、実時間二体・4入力 | [単相の再帰版](../../../src/hddp/single.jl#L38) | `hddp-policy-v1`、静的変数は空、α・β・γ |
| `solve(::HDDP)`、その他の従来モデル | [従来の単相 HDDP](../../../comparison/legacy_hddp/solve.jl#L2) | 同上 |
| `solve(::RecursiveHDDP)` | [相境界を越える二次の後退計算](../../../src/hddp/active_set.jl#L99) | `hddp-recursive-policy-v1`、全相の α・β・C・γ と境界則 |

本体には射影法・SQP・多点シューティングへの切替経路がありません。[入口](../../../src/hddp/dispatch.jl#L15)で旧指定を拒否します。HDDP の区間ごとの二次問題と推力上限の補正は維持します。[比較専用のコード](../../../comparison/README.md)はテストや過去の実験で明示的に読み込みます。本ページの計算例には不要です。

## 検証結果

| 検証の種類 | 通過した件数 | 対象 |
|---|---:|---|
| [全体テスト](../../../test/runtests.jl) | 1,768 | 従来版、再帰版、比較専用モジュール、異常系、入出力 |
| [HDDP 単独での再実行](verify.jl) | 143 | 順逆2相 24 件、単相・長期遷移・集計の再読込 119 件 |
| [MSJL 参照実装との照合](../2026-12-12-phases/check-reference.jl) | 266 | `f978752` の読込と推力モデル 234 件、比較用の順逆2相の再開ファイル 2 種類 各16件 |
| [旧数値例](../2026-12-12-phases/check-phases.jl) | 210 | 旧 API に相当する計算を明示的に再現 |
| [保存量と境界](../2026-12-12-phases/check-orbit.jl) | 84 | エネルギー、角運動量、自由境界 |
| [過去の出力と再開](../2026-12-12-phases/check-restart.jl) | 276 | 保存済みの再伝播 182 件、2種類の再開と制御則評価 各47件 |
| [長期遷移の局所検算](compare.jl) | 98 | 接続・到着、質量収支、指令、逆伝播、制御則 |

検証ごとに一部の試験が重複します。全体テストには収束失敗や積分打切りを意図して起こす試験を含みます。旧数値例の TOML 24 件と CSV 6 件は、重複を含め改行をそろえたうえでコミット `460bb6c` と一致しました。比較モジュールを読み込まずに別プロセスで再計算した単相・二相の TOML と CSV 計8ファイルは、このディレクトリの値とバイト単位で一致しました。[再開計算](verification.toml) は最初の収束判定を通過し、更新は0回でした。

## 4入力で旧版と同じ初期推定を使う

[モデル](../../../examples/missions/two_arc_rendezvous/config-native001.toml)・[初期推定](../../../examples/missions/two_arc_rendezvous/iniguess001.toml)・[HDDP 補足](../../../examples/missions/two_arc_rendezvous/hddp-native001.toml)を使います。1時間を2等分し、推力上限は 0.5 N、初期質量は 1,000 kg、終端等式は位置・速度の6成分です。表の最大絶対残差は無次元です。

| 手法 | 判定を含む反復 | 採択数 | 最大絶対残差 | 結果 |
|---|---:|---:|---:|---|
| [旧 HDDP](../2026-12-12-thrust/results/methods.toml) | 250 | 248 | 3.133 × 10⁻⁷ | 上限到達 |
| [再帰 HDDP](native/hddp-result.toml) | 44 | 30 | 5.009 × 10⁻¹³ | 収束 |
| [比較用の射影法](../2026-12-12-phases/results/result-native/hddp-result.toml) | 5 | 4 | 2.168 × 10⁻¹⁹ | 比較値 |

旧 HDDP の未収束も同一環境で再現しました。新しい初期値に過去の解を使っていません。許容値は 10⁻¹² で、再帰版は等式の2ノルム 5.059 × 10⁻¹³ でも判定を通ります。スケール、二次近似、信頼領域と判定を一緒に変更しました。各変更の寄与を単独で測った実験ではありません。

- 推力は $F=F_{max}\tau d$、$0\leq\tau\leq1$、$\lVert d\rVert_2\leq1$ です。流量は $-\dot m=F_{max}\tau/(g_0 I_{sp})$。上限の内側では推力と流量の換算値に差が出ます。本例では差に相当する質量は 0 kg、質量収支誤差は 4.99 × 10⁻¹⁴ kg です。消費量は 2.780663 g、終端質量は 999.997219337 kg でした。[全44回の推移](assets/native.svg)は[作図スクリプト](convergence.jl)で再生成できます。
- [補足ファイル](../../../examples/missions/two_arc_rendezvous/hddp-native001.toml#L11)は $S_u=\mathrm{diag}(0.1,1,1,1)$、位置・速度の乗数のスケールをそれぞれ 10⁴、10、初期ペナルティを 10⁵ とします。信頼領域は $\lVert S^{-1}\delta z\rVert_2\leq\Delta$。初期半径は 0.2 です。この短時間例で検証した設定です。
- [初期値感度](../../../test/integration/msjl_thrust.jl#L234)も確認しました。全区間で τ と d が同時にゼロだと推力の一次感度が消えます。方向ゼロ、τ = 0.005 なら収束しました。τ = 0.1 では残差だけが許容値に達し、停留性は基準に届きませんでした。実装は初期値を自動で置き換えません。
- [更新後の推定](native/iniguess001.toml)・[再開用補足](native/hddp-result.toml)・[係数](native/hddp-policy.toml)・[CSV](native/thrust.csv)・[推力の大きさ](native/figures/thrust-magnitude.pdf)・[3成分](native/figures/thrust-components.pdf)・[X](native/figures/thrust-x.pdf)・[Y](native/figures/thrust-y.pdf)・[Z](native/figures/thrust-z.pdf)

## 境界も含めて検算する

| 検算 | 比較する量 | 結果 |
|---|---|---|
| [単相・従来例](../../../test/integration/recursive.jl#L7) | LQR、上限制約あり、二重積分器の目的値 | 14.3949617634、14.8450768555、17.7140808486 |
| [3相の解析解](../../../test/comparison/recursive.jl#L3) | $u_1^2+2u_2^2+4u_3^2$、制御和 1 | ゼロ初期値から $u=(4,2,1)/7$、$J=4/7$。別計算の多点シューティングとも一致 |
| [2相の循環境界](../../../test/integration/recursive.jl#L46) | 8未知量を一括で解いた KKT 系 | $w=(-1,1)/14$、$\lambda=(-4,-6)$、$J=8$。初相への交差項と係数の保存・再生も確認 |
| [飛行時間の混合微分](../../../test/integration/recursive_time.jl#L1) | 順・逆方向の中心差分と質量の解析式 | 無重力で自由時間 4.375 s、上限ありで 4.1 s。質量は $m_i=2T, m_f=1.5T$ として消去 |
| [順逆2相・両端自由](../../../test/integration/recursive_pair.jl#L10) | 各相3区間、12個の静的変数を独立に持つ解析例 | 出発 100 s、到着 103 s、各相 1.5 s。初期・接続・終端質量 10、9.25、8.5 kg |

順逆2相では $w_1=(t_0,T_1,r_0,v_0,m_0)$、$w_2=(T_2,r_f,v_f,m_f,r_m,v_m,m_m)$ です。物理状態は7次元で運動は1軸に限定します。両相の積分出口を同じ接続点に拘束し、推力率、出発条件、到着時刻と飛行時間に二乗費用を課します。方向は各区間で符号が変わります。単位排気速度、推力率 0.5 の解析式で全6区間を検算します。$m'=m-0.5\Delta t$、$\Delta v=d\log(m/m')$、$r'=r+v\Delta t+d\Delta t-2m'\Delta v$。逆伝播でも推力の向きはそのままです。

## 348.79日の二体遷移で確認した範囲

[保存済みの比較解](../2026-12-12-phases/results/transfer/hddp-result.toml) から状態、推力、乗数を読み、[接続点と推力を摂動](compare.jl#L32) しました。飛行時間と40区間中17の惰行区間を固定し、両相を順時間で解きました。残り23区間は推力率と単位球の接平面の2座標を変数にします。力学には4成分を渡します。第2相の再検算は到着状態から逆時間で行います。

| 指標 | 値 |
|---|---:|
| 採択ごとの $f$ | 1.09844 × 10⁻³ → 1.07904 × 10⁻⁷ → 2.16918 × 10⁻⁹ → 6.56212 × 10⁻¹¹ |
| 採択比 ρ | 1.000082、1.000030、0.979233 |
| HDDP の終端質量 / 比較解 | 603.264130582 kg / 603.264130730 kg |
| HDDP の目的値 / 比較解 | 19.8367934706 / 19.8367934635 |
| 接続点・到着点の位置誤差のノルム | 0.9590 m / 0.7548 m |
| 再伝播時の最大状態差（モデル単位） | 7.96 × 10⁻¹³ |

これは初期解近傍の検証です。自由な噴射区間の選択、ゼロ推力からの長期遷移の収束、大域最適性は未確認です。382.807日の自由境界例は引き続き比較計算です。多相用の既存の TOML 全仕様を自動変換する機能はありません。本例の [読込処理](compare.jl#L12) は保存済みの2弧に限定しています。

[全状態・残差・反復履歴](results/hddp-result.toml) ・ [係数](results/hddp-policy.toml) ・ [状態 CSV](results/states.csv) ・ [推力 CSV](results/thrust.csv) ・ [軌道](assets/orbit.pdf) ・ [大きさ](assets/magnitude.pdf) ・ [3成分](assets/components.pdf) ・ [4段の推力履歴](assets/thrust.pdf)

![二相で再計算した推力の大きさと三成分](assets/thrust.png)

## 再現手順

[HDDP 単独の検証スクリプト](verify.jl) は旧 HDDP と再帰版を同一入力で比較し、初期値感度、順逆2相、長期遷移、微分の保持量を確認します。[検証の集計](verification.toml) も出力します。リポジトリ直下で実行します。出力には新しいフォルダーを使います。Windows 上の Julia 1.12.6 では次のオプションでパッケージキャッシュを使わずに実行しました。OS の保護設定に変更はありません。

```powershell
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 docs/review/2026-12-15-theory/verify.jl out-check
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 scripts/test-windows.jl
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml examples/missions/two_arc_rendezvous/iniguess001.toml examples/missions/two_arc_rendezvous/hddp-native001.toml out-native --plot
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 scripts/run-msjl.jl examples/missions/two_arc_rendezvous/config-native001.toml out-native/iniguess001.toml out-native/hddp-result.toml out-restart
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 docs/review/2026-12-15-theory/compare.jl out-two/results
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 docs/review/2026-12-15-theory/figures.jl out-two/results
```

[全体テスト](../../../test/runtests.jl#L11)では比較専用コードも読み込みます。通常のパッケージ読込、単相 CLI と [二相実験](compare.jl#L119) はそれぞれ独立しています。再開には新しい推定と補足を使います。係数を再生する場合は同じ問題定義と `replay_policy(prob, load_policy_from_toml(path))` を使います。任意の Julia コールバックや方向の局所座標系は係数ファイルに含みません。

## 実装上の選択

- 旧版の [差分更新](../../../comparison/legacy_hddp/solve.jl#L27) は上書きの前に差分を保存し、[制約判定](../../../comparison/legacy_hddp/solve.jl#L164) は最大絶対値を使います。再帰版は基準点を保持したまま試行し、採択時だけ置き換えます。[履歴の変換](../../../src/hddp/single.jl#L4) では更新前の停留性と更新後の残差を区別します。
- 再帰の変数順は $[x,w,w_1,\lambda,u]$ で、初相は $w_1$ を重複させません。最終境界の初相依存を同じ反復で微分します。式 (34) の $C$ と式 (48) の $C_\lambda$ は、第2相以降で局所変数の後ろに初相の列を持ちます。[保存形式](../../../src/io/policy.jl#L3) は列優先で、制御則と境界則の基準点を保持します。採択時は更新前、収束時は判定点の係数です。
- 実時間の二体問題は変分方程式に $F_t=f, F_{ty}=f_y\Phi, F_{tt}=f_y f$ を加え、符号付き時間を合成します。自作の写像や費用は ForwardDiff で二階微分できる必要があります。自律系で出発時刻を動かす場合は時刻に依存する条件を与えます。
- 区間制約は一次近似で、信頼領域のシフト後に有効集合を扱います。式 (46) の法線成分に半径を課すため、補正後の全成分のノルムが常に半径内とは限りません。従属した有効行では失敗を返します。非線形の物理上限は前進計算で再適用します。
- §5.4.3 に合わせて、シフト前の縮約曲率と乗数方向の負定性を検査します。さらに $|ER|$、停留性、相補性、不等式違反も判定します。予測変化と予測誤差の両方が丸め幅に収まり、等式指標と不等式違反の大きい方が半分未満になった場合に限り、相殺の救済として比率を 1 とします。収束判定のみの行の実変化・比率は `NaN` です。
- [微分の再利用](../../../src/hddp/expansion.jl#L100) は棄却後の同じ基準点に限定します。恒等写像の二次テンソルは作らず、保存する制御則は直近の1組です。初期展開を Julia の `Base.summarysize` で測ると、単相2区間で 48,408 B、二相40区間で 1,315,152 B でした。これは微分を保持するオブジェクトのサイズです。プロセスのピークメモリや累積割当量は含みません。

<a id="equations"></a>

## 式別の対応表

番号ごとに代表行をリンクします。式を同じブロック演算で評価する場合は参照先を共通にしています。式 (8)〜(12) は動的計画法の導入であり、値関数は軌道近傍で二次近似します。

| 式 | PDF 頁 | 対応する処理 | 実装 |
|---|---:|---|---|
| (1) | 6 | 全相の区間費用と境界費用を合計する | [feasibility.jl#L15](../../../src/diagnostics/feasibility.jl#L15) |
| (2) | 6 | 入口状態を Γ(w) で生成する | [forward_sweep.jl#L17](../../../src/hddp/forward_sweep.jl#L17) |
| (3) | 6 | 離散写像 F で次の節点を求める | [forward_sweep.jl#L29](../../../src/hddp/forward_sweep.jl#L29) |
| (4) | 6 | 区間不等式 g とそのヤコビアンを評価する | [expansion.jl#L93](../../../src/hddp/expansion.jl#L93) |
| (5) | 6 | 出口と次相入口の等式 ψ を連結し、最終相は初相に接続する | [feasibility.jl#L36](../../../src/diagnostics/feasibility.jl#L36) |
| (6) | 6 | 制御と静的変数の成分上下限を検査する | [phase.jl#L57](../../../src/core/phase.jl#L57) |
| (7) | 7 | 二体運動を区間積分して離散写像を作る | [two_body.jl#L31](../../../src/dynamics/two_body.jl#L31) |
| (8) | 9 | 残り区間の価値を終端から初期化する | [backward_sweep.jl#L3](../../../src/hddp/backward_sweep.jl#L3) |
| (9) | 9 | 最小化後の局所価値に置き換える | [backward_sweep.jl#L32](../../../src/hddp/backward_sweep.jl#L32) |
| (10) | 9 | 区間を逆順に処理して次の価値を引き継ぐ | [backward_sweep.jl#L16](../../../src/hddp/backward_sweep.jl#L16) |
| (11) | 9 | 区間費用と写像を介した次の価値を合成する | [backward_sweep.jl#L18](../../../src/hddp/backward_sweep.jl#L18) |
| (12) | 10 | 局所的な二次近似で Bellman 再帰を解く | [expansion.jl#L42](../../../src/hddp/expansion.jl#L42) |
| (13) | 16 | 境界に λᵀψ と σ‖ψ‖² を加える | [interphase.jl#L1](../../../src/hddp/interphase.jl#L1) |
| (14) | 16 | 乗数の最大化と静的変数・制御の最小化を組み合わせる | [backward_sweep.jl#L41](../../../src/hddp/backward_sweep.jl#L41) |
| (15) | 17 | 基準点からの状態・制御・静的変数・乗数の増分を使う | [forward_sweep.jl#L8](../../../src/hddp/forward_sweep.jl#L8) |
| (16) | 18 | 局所変数を x, w, 持ち越す w₁, λ, u の順に並べる | [expansion.jl#L75](../../../src/hddp/expansion.jl#L75) |
| (17) | 18 | 区間費用の勾配・ヘッセ行列を自動微分する | [expansion.jl#L96](../../../src/hddp/expansion.jl#L96) |
| (18) | 18 | 次の価値を定数・勾配・ヘッセ行列で保持する | [expansion.jl#L3](../../../src/hddp/expansion.jl#L3) |
| (19) | 18 | F の一次・二次微分を求める | [expansion.jl#L70](../../../src/hddp/expansion.jl#L70) |
| (20) | 19 | 非線形部分と恒等写像から拡大遷移を構成する | [expansion.jl#L86](../../../src/hddp/expansion.jl#L86) |
| (21) | 19 | 変分方程式で Φ と二次テンソルを積分する | [TwoBodyPropagator.jl#L158](../../../src/dynamics/TwoBodyPropagator.jl#L158) |
| (22) | 20 | 一次項と曲率項を含めて次の価値を現在の変数へ戻す | [expansion.jl#L42](../../../src/hddp/expansion.jl#L42) |
| (23) | 20 | 乗数を恒等写像で渡し λ, λλ の項を維持する | [expansion.jl#L90](../../../src/hddp/expansion.jl#L90) |
| (24) | 20 | λ との交差項は拡大写像のヤコビアンで伝播する | [expansion.jl#L90](../../../src/hddp/expansion.jl#L90) |
| (25) | 21 | 前相出口と次相入口を含む境界の二次形式を作る | [interphase.jl#L24](../../../src/hddp/interphase.jl#L24) |
| (26) | 22 | 前相の境界費用と次相の価値から境界の偏微分を集める | [interphase.jl#L42](../../../src/hddp/interphase.jl#L42) |
| (27) | 22 | Γ(w) を二次まで微分する | [interphase.jl#L32](../../../src/hddp/interphase.jl#L32) |
| (28) | 22 | 次相の入口状態を消去した二次形式に変換する | [backward_sweep.jl#L41](../../../src/hddp/backward_sweep.jl#L41) |
| (29) | 23 | Γ の曲率と w との交差項を合成する | [expansion.jl#L46](../../../src/hddp/expansion.jl#L46) |
| (30) | 23 | 局所目的の勾配・ヘッセ行列を抽出する | [active_set.jl#L67](../../../src/hddp/active_set.jl#L67) |
| (31) | 24 | 対角スケール S で変数を変換し半径 Δ を課す | [active_set.jl#L66](../../../src/hddp/active_set.jl#L66) |
| (32) | 24 | 正定値なら Cholesky、特異・不定の場合は固有値で解く | [trust_region.jl#L29](../../../src/hddp/trust_region.jl#L29) |
| (33) | 25 | シフト後の行列で感度列を求める | [active_set.jl#L76](../../../src/hddp/active_set.jl#L76) |
| (34) | 25 | α, β, C, γ の4項を適用する | [policy.jl#L28](../../../src/core/policy.jl#L28) |
| (35) | 25 | 定数項・状態・静的変数・乗数の係数を分ける | [backward_sweep.jl#L23](../../../src/hddp/backward_sweep.jl#L23) |
| (36) | 25 | スケール変換後の対称行列を固有値分解する | [trust_region.jl#L76](../../../src/hddp/trust_region.jl#L76) |
| (37) | 25 | 最小固有値と半径から対角シフトを決める | [trust_region.jl#L79](../../../src/hddp/trust_region.jl#L79) |
| (38) | 25 | 縮約空間で逆演算を行う | [active_set.jl#L34](../../../src/hddp/active_set.jl#L34) |
| (39) | 26 | 閾値以下の固有方向を切り捨てる | [active_set.jl#L38](../../../src/hddp/active_set.jl#L38) |
| (40) | 27 | 線形化不等式と上下限を同じ行形式にそろえる | [active_set.jl#L7](../../../src/hddp/active_set.jl#L7) |
| (41) | 27 | 有効制約に対して区間乗数 ν を導入する | [active_set.jl#L17](../../../src/hddp/active_set.jl#L17) |
| (42) | 27 | 零空間で KKT 系を解く。従属行は失敗として返す | [active_set.jl#L20](../../../src/hddp/active_set.jl#L20) |
| (43) | 28 | 接空間成分と法線成分を足して制御則を決める | [active_set.jl#L28](../../../src/hddp/active_set.jl#L28) |
| (44) | 28 | ν の定数項・各感度をまとめて求める | [active_set.jl#L30](../../../src/hddp/active_set.jl#L30) |
| (45) | 28 | 零空間で感度列と制約補正を計算する | [active_set.jl#L24](../../../src/hddp/active_set.jl#L24) |
| (46) | 29 | 法線補正のノルムを半径で制限する | [active_set.jl#L27](../../../src/hddp/active_set.jl#L27) |
| (47) | 30 | シフト前の二次形式に制御則を代入し価値と予測変化を更新する | [expansion.jl#L53](../../../src/hddp/expansion.jl#L53) |
| (48) | 31 | 乗数の更新則を静的増分から評価する | [forward_sweep.jl#L13](../../../src/hddp/forward_sweep.jl#L13) |
| (49) | 31 | 符号を反転して乗数ブロックを最大化する | [backward_sweep.jl#L42](../../../src/hddp/backward_sweep.jl#L42) |
| (50) | 32 | 乗数消去後の二次形式を静的変数の最小化に渡す | [backward_sweep.jl#L47](../../../src/hddp/backward_sweep.jl#L47) |
| (51) | 32 | 乗数則を代入し定数・勾配・ヘッセ行列を更新する | [expansion.jl#L53](../../../src/hddp/expansion.jl#L53) |
| (52) | 32 | 前相の出口変動から次相の静的増分を決める | [forward_sweep.jl#L10](../../../src/hddp/forward_sweep.jl#L10) |
| (53) | 33 | 静的変数の係数 Aw, Bw, Cw, Dw を分割して残す | [backward_sweep.jl#L69](../../../src/hddp/backward_sweep.jl#L69) |
| (54) | 33 | 静的変数消去後の価値を前相の後退計算に渡す | [backward_sweep.jl#L49](../../../src/hddp/backward_sweep.jl#L49) |
| (55) | 34 | 拡張目的の実変化を予測変化 ER で割る | [forward_sweep.jl#L75](../../../src/hddp/forward_sweep.jl#L75) |
| (56) | 34 | 比率の内帯で拡大、外帯で維持、それ以外で縮小する | [acceptance.jl#L16](../../../src/hddp/acceptance.jl#L16) |
| (57) | 35 | 採択時に実行可能性が悪化した場合だけ σ を引き上げる | [solve.jl#L1](../../../src/hddp/solve.jl#L1) |
| (58) | 35 | 全相の生の平均費用 h と連結等式の指標 f を計算する | [feasibility.jl#L43](../../../src/diagnostics/feasibility.jl#L43) |
