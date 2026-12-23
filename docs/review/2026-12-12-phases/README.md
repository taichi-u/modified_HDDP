# 軌道を両側から解き、保存した指令で再現する

> このページは過去の比較実験です。4入力の射影法と多点シューティングは [比較専用](../../../comparison/README.md) に移しました。現行の [HDDP の計算結果](../2026-12-15-theory/README.md) を参照してください。

[MarpのPDF](hddp-phases.pdf) ・ [ブラウザー用スライド](hddp-phases.html) ・ [編集用Markdown](hddp-phases.md) ・ [単一弧の入出力](../../../examples/missions/README.md) ・ [複数弧の設定例](../../../examples/missions/phases/README.md)

太陽中心の二体問題を、出発から20区間、到着から20区間に分けた。全区間の推力をゼロから最適化すると、飛行時間は348.79日、終端質量は603.264131 kgとなった。接続位置の最大成分差は **6.72 mm**。出力を読み直して再開すると、最初の判定で収束し、更新は0回、全節点の状態差は0だった。

![出発から到着までの推力の大きさと3成分。前半と最後に噴射し、途中の長い惰性飛行では全成分がゼロ](assets/thrust-history.png)

## 再計算に使うファイル

[MSJLの共通設定](../../../examples/missions/two_arc_rendezvous/config001.toml) を維持し、[初期推定](../../../examples/missions/two_arc_rendezvous/iniguess001.toml) と [HDDP専用設定](../../../examples/missions/two_arc_rendezvous/hddp001.toml) を前回の出力に差し替える。入力を残すため、出力には新しいフォルダーを指定する。

| 例 | MSJLに渡すファイル | HDDPの再開・診断 | α・β・γ | 推力 |
| --- | --- | --- | --- | --- |
| 単一弧・3変数 | [iniguess001.toml](results/result/iniguess001.toml) | [hddp-result.toml](results/result/hddp-result.toml) | [HDDP](results/result/hddp-policy.toml) | [CSV](results/result/thrust.csv) |
| 単一弧・4変数 | [iniguess001.toml](results/result-native/iniguess001.toml) | [hddp-result.toml](results/result-native/hddp-result.toml) | [線形化](results/result-native/hddp-policy.toml) | [CSV](results/result-native/thrust.csv) |
| 順方向と逆方向・4変数 | [iniguess.toml](results/transfer/iniguess.toml) | [hddp-result.toml](results/transfer/hddp-result.toml) | [前半](results/transfer/hddp-policy-1.toml) ・ [後半](results/transfer/hddp-policy-2.toml) | [CSV](results/transfer/thrust.csv) |

- 初期推定は入力と同名。4変数では [4変数設定](../../../examples/missions/two_arc_rendezvous/config-native001.toml)、複数弧では [複数弧設定](../../../examples/missions/phases/config.toml) を使う。MSJL側には推力を N で渡す。後退弧はMSJLでは積分順、HDDPの軌道・CSVでは物理時刻順となる。
- `hddp-result.toml` は対象弧の全節点、物理単位の状態、最終乗数、残差、反復履歴、補足設定を含む。単一弧では `diagnostics.policy_file`、複数弧では各 `trajectory` の `policy_file` から係数をたどれる。再開には係数やCSVを読み込む必要がない。
- `--plot` でPDFとPNGが加わる。係数を使わない場合は `[solver]` に `record_policy = false` を指定する。`status` と物理単位の残差を確かめてから初期推定を使う。保存自体は収束を意味しない。

### 制御則の基準点

$$
\Delta u_k=\alpha_k+\beta_k(x-x_i^{\mathrm{ref}})+\gamma_k\Delta\lambda ,
\qquad i=k\ \text{(forward)},\quad i=k+1\ \text{(backward)} .
$$

HDDPでは最後の採択前、または収束の判定時に計算した制御則と基準点を保存する。[線形二次問題の保存例](results/lqr-policy.toml) で、最初に採択した更新を全39区間で再生した。状態・制御の最大差は0だった。

射影法と多点シューティング法では、返却軌道で線形化し静的変数を固定した補助制御則に `method = "linearized"` と明記する。更新は $(\tau,\tau d)$ で計算し、入力上限へ射影した後に $(\tau,d)$ に戻す。最適化中の探索方向や活性集合の変化は復元しない。基準の2弧では1ファイルあたり α が4×20、β が4×7×20、γ が4×16×20。[読込・評価の例](../../../README.md#reusing-a-feedback-policy) と [実装](../../../src/io/single_policy.jl) を参照。

## 修正点と確認方法

旧版の行番号は該当コミットに固定した。スライド下部からも対応するコードを開ける。

| 問題の箇所 | 原因と変更 | 検証 |
| --- | --- | --- |
| [原版 322–323行](https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L322-L323) | 上書き後の差は常に0になる。基準状態を更新する前に $\Delta x=x_{\rm trial}-x_{\rm ref}$ を保存する。[修正 113–117行](https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/HybridDifferentialDynamicProgramming.jl#L113-L117) | [更新量と後退計算](../../../test/regression/regressions.jl) |
| [原版 270–278行](https://github.com/taichi-u/modified_HDDP/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L270-L278) | HDDP本体で符号付き和を使うと $[1,-1]$ が相殺される。判定・履歴に最大絶対値を使う。[修正 289–304行](https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/HybridDifferentialDynamicProgramming.jl#L289-L304) | [正・負・相殺の試験](../../../test/regression/regressions.jl) |
| [低推力 119–134行](https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/model/low_thrust.jl#L119-L134) と [螺旋 72–75行](https://github.com/taichi-u/modified_HDDP/blob/97865e9a8ab04b26534241d85ae363943a72b5e7/src/model/model_destiny_spiral.jl#L72-L75) | 先頭列だけを処理するバッチ計算と、終点も数える区間費用を修正。N個の指令とN+1個の状態を区別する。 | [単独計算と一括計算](../../../test/physics/physics.jl) |
| [質量・積分の検査](../../../src/model/low_thrust.jl) | 実時間で区間末質量が0以下になる候補を積分前に除外する。感度も同じ条件で判定する。 | [質量枯渇と積分失敗](../../../test/comparison/guards.jl) |
| [逆時間の感度](../../../comparison/multiple_shooting/rollout.jl) | 飛行時間は正値。後退では積分刻みと指令の参照順を逆転する。推力符号は保存し、燃料費を早い時刻の質量から遅い時刻の質量を引いて計算する。 | [中心差分との比較](../../../test/comparison/shooting_derivatives.jl) ・ [解析解](../../../test/comparison/reverse_time.jl) |
| [逆伝播の旧スケーリング](https://github.com/taichi-u/modified_HDDP/blob/ba9f306f996a752d1da1449d75780e9f87b52ea0/src/shooting/optimizer.jl#L255-L267) | 楕円の端点で小さくなる行感度が積分誤差を増幅した。射影、制約回復、採択判定で同じ重みを使い、分母に下限を置く。[修正 253–271行](https://github.com/taichi-u/modified_HDDP/blob/f92a54ef00705df479b6ad86474462e5246940fc/src/shooting/optimizer.jl#L253-L271) | [小さな摂動・矛盾の試験](../../../test/comparison/static_parameters.jl) ・ [楕円軌道](check-orbit.jl) |
| [二重積分器](../../../comparison/multiple_shooting/optimizer.jl) | $c_u\sqrt{u^2+\varepsilon}$ の曲率はゼロ付近で大きい。局所問題で単調方程式を解き、飽和を処理する。 | [独立な二分法](../../../test/comparison/smooth_controls.jl) |

## 解をどう確かめたか

### 端点と時刻が分かる問題

| 試験 | 設定と結果 |
| --- | --- |
| [速度・質量・飛行時間](results/analytic.toml) | 境界速度を自由にした線形系は初速0.5、終速1.5。初速を0.2以下にすると0.2と1.4になった。無重力・一定流量では $J(T)=0.5T+(T-4)^2+(T-5)^2$ となり、解は4.375 s、両端の質量は8.75 kgと6.5625 kg。上限4.1 sではその上限に達した。[目的関数の図](results/transfer/figures/duration.pdf) |
| [3フェーズの離散系](check-phases.jl) | 各弧の重みを1、2、4とし、順・逆・順の3弧で速度を1増やした。解析解 $u=(4,2,1)/7$、費用 $4/7$ と一致した。 |
| [元のHDDPと比較](results/analytic.toml) | 39区間の線形二次問題で、境界精度をそろえたときの制御の最大成分差は $1.14\times10^{-12}$ 未満。滑らかな燃料費を持つ二重積分器では、従来法216回に対し、順・逆・両者接続の各ケースは6回の判定で収束。費用差は $8.1\times10^{-11}$ 未満。反復回数は実行時間とは異なる。 |

### 楕円軌道で全節点を検査

[検査コード](check-orbit.jl) ・ [数値結果](results/orbit.toml) ・ [位置誤差 PDF](results/orbit.pdf) ・ [PNG](results/orbit.png)

長半径10,000 km、離心率0.2、軌道傾斜角36.87°、質量765 kg、推力ゼロ。離心近点角 $E$ と平均近点角 $M$ の関係 $E-e\sin E=M$ を解き、数値積分器を使わずに基準位置を計算する。実時間の等分割と真近点角の等分割では、比較する時刻を変えた。

- **1周** は実時間、Sundman、螺旋の各モデルを40・120区間で確認した。全節点での最大位置差は2.80 µm未満、時刻差は $1.10\times10^{-11}$ s未満。比エネルギーの相対誤差は $4.67\times10^{-14}$ 未満、比角運動量ベクトルは $1.48\times10^{-14}$ 未満。質量は不変だった。
- **半周** は実時間40区間。出発位置のx成分、出発速度のy成分、到着位置のy成分、到着速度のx成分、両端質量、出発時刻、所要時間の計8変数を動かした。出発時刻と初期質量に等式を課し、残りを両端の一致条件から求めた。順・逆の最大位置差は0.0746 mm。解析解との差は順方向0.0265 mm、逆方向0.0769 mmだった。
- **逆方向での停止を修正** する前は最大残差 $2.27\times10^{-10}$ で `no_progress` になった。無次元のヤコビ行列 $G$ の行重みに $w_i=1/\max(\lVert G_i\rVert_2,\sqrt[3]{\epsilon_{64}})$ を使うと $3.13\times10^{-12}$ に下がった。最終判定は全行の重み付け前の最大絶対値で、許容値は同じ $10^{-10}$。矛盾する制約を含む対照例は未収束になる。

![楕円半周の41節点における解析解との位置差。順方向と逆方向を同じ経過時刻で比較](assets/orbit.png)

### 太陽中心の低推力軌道

[2弧の集計](results/transfer.toml) ・ [方向と初期推定を変えた12例](results/directions.toml) ・ [全節点のCSV](results/transfer/states.csv) ・ [最適性の独立計算](results/stationarity.toml)

- **170変数** は40区間の制御160成分、接続点の位置・速度・質量7成分、終端質量、先頭時刻、第1弧の時間。16本の等式は各弧7本と時刻2本。出発・到着時刻と第2弧の時間を指定したため、この例の第1弧の時間は時刻条件で決まる。
- **30回の判定** で29回更新。質量は1,000 → 733.354972 → 603.264131 kg。接続点で2本の弧を直接比較した最大成分差は位置6.7204 mm、速度 $8.46\times10^{-13}$ km/s、質量 $9.34\times10^{-11}$ kg。CSVは接続点を前半の値で1回だけ表示し、補足TOMLは両側を別々に保存する。
- **推力上限は0.5 N**。スロットルがゼロの17区間は消費0 kg。区間ごとに質量差と指令から求めた消費量を引き、符号付きで合計した差は $7.08\times10^{-14}$ kg。4変数の流量は $T_{\max}\tau/(g_0 I_{\rm sp})$ であり、方向のノルムが1未満なら実推力のノルムから求めた値と異なる。
- **独立な検算** ではCSVの物理推力を固定刻みRK4で再積分した。各区間256分割で、保存した終点との位置の距離は17.3 mm。別に、全170変数のラグランジアンを複素ステップ法で微分した。射影勾配の最大絶対値は $2.463785\times10^{-9}$、保存値との差は約 $1.03\times10^{-14}$。これは離散化した問題の一次条件の確認である。
- **方向と初期推定** を変えた12例では、単一弧の基準解との終端質量差は $2.60\times10^{-9}$ kg未満、推力の最大成分差は $1.71\times10^{-7}$ N未満。保存推定から再計算しても、反復が減るとは限らない。

| 図 | PDF | PNG |
| --- | --- | --- |
| 軌道と推力ベクトル | [XY投影](results/transfer/figures/transfer.pdf) | [XY投影](results/transfer/figures/transfer.png) |
| 推力の大きさ | [ノルム](results/transfer/figures/thrust-magnitude.pdf) | [ノルム](results/transfer/figures/thrust-magnitude.png) |
| 推力の成分 | [3成分](results/transfer/figures/thrust-components.pdf) ・ [X](results/transfer/figures/thrust-x.pdf) ・ [Y](results/transfer/figures/thrust-y.pdf) ・ [Z](results/transfer/figures/thrust-z.pdf) | [3成分](results/transfer/figures/thrust-components.png) ・ [X](results/transfer/figures/thrust-x.png) ・ [Y](results/transfer/figures/thrust-y.png) ・ [Z](results/transfer/figures/thrust-z.png) |
| 大きさと3成分を同時表示 | [4段図](results/transfer/figures/thrust-history.pdf) | [4段図](results/transfer/figures/thrust-history.png) |
| その他の履歴と検算 | [質量](results/transfer/figures/mass.pdf) ・ [収束](results/transfer/figures/convergence.pdf) ・ [RK4](results/transfer/figures/rk4.pdf) | [質量](results/transfer/figures/mass.png) ・ [収束](results/transfer/figures/convergence.png) ・ [RK4](results/transfer/figures/rk4.png) |

### 両方の飛行時間を動かしたときに効く境界

[補足TOML](../../../examples/missions/phases/hddp-free.toml) ・ [7通りの数値結果](results/boundaries.toml) ・ [実行・再読込](check-boundaries.jl) ・ [174変数の独立検算](results/stationarity-free.toml)

同じ共通設定と初期推定を使い、境界の自由度だけを変えた。表は太陽中心の例。時刻条件を1本外すと、乗数は16個から15個になる。到着位置と時刻が天体暦で連動するモデルは使っていない。

| 自由にした追加条件 | 飛行日数 | 消費 [kg] | 終端質量 [kg] | 判定回数 |
| --- | ---: | ---: | ---: | ---: |
| 基準の順逆2弧 | 348.790 | 396.736 | 603.264 | 30 |
| 初期質量 | 348.790 | 372.943 | 577.057 | 18 |
| 初期質量・出発速度のx成分 | 348.790 | 370.842 | 579.158 | 20 |
| 初期質量・出発速度のx成分・到着速度のy成分 | 348.790 | 367.590 | 582.410 | 26 |
| 直上の条件に加え、到着時刻を自由に | 366.230 | 307.049 | 642.951 | 19 |
| 到着時刻のみ | 366.230 | 330.363 | 669.637 | 22 |
| 到着時刻・第2弧の時間 | 382.807 | 284.171 | 715.829 | 33 |
| 初期質量・両端速度各1成分・到着時刻・第2弧の時間 | 382.807 | 264.635 | 685.365 | 56 |

最下段では出発質量が下限950 kg、両弧の飛行時間が上限、速度2成分も上限に達した。ラグランジアンの勾配は下限の変数で正、上限の変数で負。複素ステップ法で求めた全174変数の射影勾配の最大絶対値は $3.67\times10^{-9}$ だった。異なる初期質量、出発・到着条件での消費差を、同一ミッションの効率改善とは解釈できない。

最下段の [初期推定](results/free/iniguess.toml) ・ [全状態と診断](results/free/hddp-result.toml) ・ [前半の係数](results/free/hddp-policy-1.toml) ・ [後半の係数](results/free/hddp-policy-2.toml) ・ [推力CSV](results/free/thrust.csv) ・ [大きさ](results/free/figures/thrust-magnitude.pdf) ・ [各成分](results/free/figures/thrust-components.pdf) ・ [4段図](results/free/figures/thrust-history.pdf)

### 読み直す場合と最適化を続ける場合

[単一弧の集計](results/single.toml) ・ [保存値の検査](check-restart.jl)

3変数・4変数とも、保存した指令を更新せずに再伝播すると状態差は0だった。再最適化では乗数を読み込み、信頼領域と反復数を初期化する。3変数例は初回41回、再開でさらに16回の判定をし、位置の最大成分誤差は39.95 mから0.0111 mmに減った。終端質量は約0.458 g減少。初回から `tol_feasible = 1e-11` にすると74回で同等の精度を得た。位置尺度が $10^8$ kmなので、許容差1 mは無次元で $10^{-11}$ になる。

4変数例は初回5回、再開後は1回の判定で更新0回だった。従来の3変数と4変数とでは流量、更新方法、既定の許容値が異なる。推力ゼロに固定して1時間伝播する比較では、平滑化した3変数は5.802344 gを消費し、4変数は消費0だった。[流量のみの比較](../2026-12-12-thrust/results/limits.toml)

## 40区間の2例が止まる理由

[半径上限の計算](check-angular-bounds.jl) ・ [上限と伝播例](results/radius-bounds.toml) ・ [比較図 PDF](results/radius-bounds.pdf) ・ [PNG](results/radius-bounds.png)

[短いSundman例](../../../data/twobodysundman_traj_iniguess001.toml) と [短い螺旋例](../../../data/destiny_spiral_iniguess001.toml) は、既定の角度刻み $2\pi/100$ を40回、合計144°だけ進む。4変数方式で初期状態、重力、推力上限、角度幅を固定し、推力の方向にかかわらず成立する半径の上限を求めた。

| ケース | 数値計算で得た上限 | 結果 |
| --- | --- | --- |
| Sundman 001、上限3.5 N | 40区間後の半径は28,557 km以下 | 目標42,165 kmに届かず、無次元の半径二乗の差は0.0962以上。 |
| 螺旋001、上限0.04 N | 34区間後の半径は10,962 km以下 | 35番目の区間費用が参照する半径。しきい値26,378.1366 kmに対し、指数は1,541以上となる。倍精度では約710で `exp` があふれるため、費用が有限にならない。 |

![Sundmanと螺旋での区間数に対する半径の上限。前者は目標半径に届かず、後者はペナルティのしきい値を割り込む](assets/radius-bounds.png)

### 上限の導出

半径を $r$、比角運動量の大きさを $H$、横方向速度を $s=H/r$、動径速度を $u=\dot r$ と書く。[Sundman変換](../../../src/dynamics/TwoBodySundmanPropagator.jl) は $D=dt/d\nu=r^2/H$ である。推力加速度の横方向成分と動径成分を $a_t,a_r$ と置くと、

$
s'=-u+Da_t,\qquad u'=s-\mu/H+Da_r,\qquad H'=Dra_t .
$

無推力での横方向速度は $s_c=\mu/H_0+(s_0-\mu/H_0)\cos\nu-u_0\sin\nu$。$(s,u)$ の線形同次部は回転なので誤差の2ノルムを変えない。$H\ge H_{\min}$、$m\ge m_{\min}$、区間内で $r\le R$ を仮定し、許容加速度の上限を $A$ とする。角度幅 $\delta$ の1小区間で、時間、角運動量の変化の上限 $B$、速度誤差の上限 $E$ を次の順に更新する。

$
\Delta t\le\delta R^2/H_{\min},\quad
B_+=B+RA\,\Delta t,\quad
E_+=E+\delta\,\mu B_+/(H_0H_{\min})+A\,\Delta t .
$

ここで右辺の $\Delta t$ には上限値を使う。中点での $s_c$ から最大傾きと半区間幅の積を引いたものを $s_{\min}$ とする。$(H_0+B_+)/(s_{\min}-E_+)<R$ と、質量・角運動量の下限を同時に検査する。区間内で最初にどれかの仮定が破れるとすれば、その点でも3条件とも厳密に内側にあることになり矛盾する。成立しなければ計算を打ち切る。

計算では $H_{\min}=0.975H_0$、$m_{\min}=0.98m_0$ とした。1区間を1・2・4分割し、多倍長の256 bitと384 bitで比較した。表は4分割の上限値をkm単位で切り上げた値。無推力、速度方向、逆速度方向、乱数で選んだ指令の各軌道が範囲内にあることも確認した。外向き丸めを用いた厳密な区間演算ではない。

40区間の例は、反復回数を増やすだけでは条件を満たせない。既存入力は異常系試験として維持した。長い螺旋203は別の問題であり、速度方向の初期推定で収束する。[別の初期推定からの結果](../2026-12-12-thrust/results/initial-checks.toml)

## メモリ管理

[修正前](results/memory/before.toml) ・ [伝播の修正後](results/memory/after.toml) ・ [今回の実測](results/memory/final.toml) ・ [比較図](results/memory/allocation.pdf) ・ [測定コード](bench.jl) ・ [検算](compare-memory.jl)

Juliaでウォームアップ後に3回測定した累積割り当て量の中央値。1 MB = 1,000,000 B。修正前は `97865e9`、伝播の修正後は `593eea0`、今回のソルバーは `f92a54e`。11条件すべてで各測定の比較対象となる数値が一致した。割り当て量は実行中のピーク使用量を表さない。

| 1回の処理 | 修正前 [MB] | 今回 [MB] | 減少率 |
| --- | ---: | ---: | ---: |
| 螺旋 12,000区間の再伝播 | 573.22 | 191.48 | 66.6% |
| Sundman 10,000区間の再伝播 | 461.73 | 158.26 | 65.7% |
| 二体問題 40区間の2反復 | 8.57 | 4.88 | 43.1% |
| 12,000区間の射影計算 | 21.01 | 1.15 | 94.5% |

- 必要な区間末だけを保存し、角度刻みのモデルの感度や終端費用で重複していた計算を共通化した。出力時にTOML全文の文字列を複製しない。
- 12,000区間の模擬感度を使う [制御則の計測](bench-policy.jl) では、隣接する段の計算領域と行列分解を再利用し、[100.13 MB](results/memory/law-before.toml) から [6.44 MB](results/memory/law-after.toml) になった。保持する基準点と係数は両方とも6,432,656 B。[長区間の保存試験](results/memory/long-policy.toml) は2反復で打ち切り、保存の有無による結果の差とファイルの再読込を検査した。
- [OSQPを呼び出す箇所](../../../comparison/legacy_hddp/backward_sweep.jl) で、各回の判定結果を取り出した後に `finally` でネイティブ領域を解放する。Windows x64で24,960回実行した前後のプロセス全体のPrivate Bytes増分は [71,417,856 B](results/memory/native-before-long.toml) と [98,304 B](results/memory/native-after-long.toml)。同じ係数集計値を確認した。OSや割り当て器の状態に依存する実測値である。

## 再現手順

リポジトリ直下から実行する。Windows上のJulia 1.12.6で、保護設定は変えずにパッケージキャッシュとネイティブパッケージイメージを無効にした。4スレッド、BLAS 1スレッド、パッケージ試験の乱数シードは20261005。主なパッケージは CairoMakie 0.15.14、DifferentialEquations 8.1.1、OrdinaryDiffEq 7.8.1、ForwardDiff 1.4.6、OSQP 0.8.1、TensorOperations 5.8.1。`Project.toml` の依存を初回に準備する。解決した版や実行環境によって末尾の桁、割り当て量、所要時間は変動する。

```powershell
$D = 'docs/review/2026-12-12-phases'
$J = @('--project=.', '--startup-file=no', '--compiled-modules=no', '--pkgimages=no', '--threads=4')
$env:OPENBLAS_NUM_THREADS = '1'
julia @J -e 'using Pkg; Pkg.instantiate(;allow_autoprecomp=false)'
julia @J scripts/test-windows.jl

# 同梱された保存結果だけを検査
julia @J "$D/check-restart.jl"
julia @J "$D/compare-memory.jl"

# verify は新しい出力先。再実行時は別の名前にする
$V = 'verify'
julia @J "$D/check-phases.jl" $V
julia @J "$D/check-orbit.jl" "$V/orbit.toml"
julia @J "$D/check-boundaries.jl" $V
julia @J "$D/check-angular-bounds.jl" "$V/radius-bounds.toml"
julia @J "$D/check-restart.jl" $V
julia @J "$D/check-stationarity.jl" "$V/transfer" "$V/stationarity.toml"
julia @J "$D/check-stationarity.jl" "$V/free" "$V/stationarity-free.toml"
julia @J "$D/figures.jl" $V
```

| 検査 | 通過数 | 確認したこと |
| --- | ---: | --- |
| [パッケージ全体](../../../test/runtests.jl) | 1,545 / 1,545 | 従来法、入力検査、微分、射影、再開、異常時の終了を含む |
| [MSJL参照版](check-reference.jl) | 266 / 266 | 共通読込・制御の変換234、2弧の読込16×2 |
| [数値例](check-phases.jl) | 210 / 210 | 解析解、方向、境界、制御、出力 |
| [楕円軌道](check-orbit.jl) | 84 / 84 | 1周の保存量・時刻・位置、半周の自由境界 |
| [短い角度刻みの2例](check-angular-bounds.jl) | 57 / 57 | 半径上限、分割数、精度、4種類の指令の照合 |
| [自由境界](check-boundaries.jl) | 182 / 182 | 7通りの解と制御則、保存後の再開 |
| [保存後の再伝播](check-restart.jl) | 182 / 182 | 単一弧と順逆の2弧を各2通り、制御則、CSV |
| [独立微分](check-stationarity.jl) | 29 / 29 | 170成分と174成分の勾配、乗数の符号、刻み依存性 |
| [メモリ記録の比較](compare-memory.jl) | 65 / 65 | 計算値、割り当て量、保持量、プロセスの増分 |
| [従来の低推力例](../2026-12-12-thrust/run-checks.jl) | 612 / 612 | 長区間の例、再積分、意図した未収束の検出を含む |

```powershell
# 任意の追加検証。上の verify 作成後に実行
julia @J "$D/bench.jl" "$V/bench.toml"
julia @J "$D/check-policy.jl" "$V/policies"
julia @J "$D/bench-policy.jl" "$V/policy-memory.toml"
julia @J "$D/native-memory.jl" "$V/native.toml"  # Windows x64
Copy-Item -LiteralPath "$D/results/memory" -Destination "$V/memory" -Recurse
julia @J "$D/memory-figure.jl" "$V/memory" "$V/assets"
julia @J "$D/../2026-12-12-thrust/run-checks.jl" "$V/legacy"
julia @J "$D/../2026-12-12-thrust/check-stationarity.jl" "$V/legacy"
```

MSJL参照版 `f978752` が手元にある場合は、そのルートを引数として `julia @J "$D/check-reference.jl" $MSJL` を実行できる。参照する2ファイルはダイジェストを照合する。MSJLによるミッション全体の最適化は検証範囲外。HDDPで使う目的・制約は補足設定で指定する。

4例について、コマンド実行とJulia APIからの出力を66ファイル分比較した。TOML 14件とCSV 4件は改行をそろえた内容、PNG 24件は画像ファイル、PDF 24件はページ寸法と展開後の描画命令が一致した。従来の低推力例も110ファイルを照合し、保存日時、追加した制御則とその参照先、PDFのメタデータを除いて一致した。

## 適用範囲と残る制限

- [多点シューティング法](../../../comparison/multiple_shooting/optimizer.jl) は各弧の一次感度を使う。従来の単一弧 `solve(::HDDP)` も利用できる。線形離散系は固定刻み。宇宙機は共通の慣性系・中心天体の実時間二体問題で、7状態が連続する。天体暦による境界移動、摂動、多段分離による質量の跳び、フライバイの状態変換は含まない。時刻に依存する条件を与えない自律系では、出発時刻の平行移動は軌道を変えない。
- [長区間の検証と図](../2026-12-12-thrust/README.md) ではSundman 103、螺旋203が保存解などから収束した。一方、全区間推力ゼロで同梱設定を使った螺旋203と短いSundman 001は `trust_region_failed`、螺旋001は初期の半径ペナルティが無限大となり `nonfinite_model` で終了する。[停止条件](../2026-12-12-thrust/results/limits.toml) に記録した。積分回数の上限に故意に達する異常系テストでは警告が表示される。
- 比較値は同じ二体モデルと離散化のもとでの数値整合性を表す。実機の航法精度や大域的最適性は保証しない。

[元コードのレビュー](../2026-12-12/hddp-code-review.pdf) ・ [修正の記録](../2026-12-12-fixes/README.md) ・ [MSJL連携](../2026-12-12-msjl/README.md) ・ [推力モデルの比較](../2026-12-12-thrust/README.md)
