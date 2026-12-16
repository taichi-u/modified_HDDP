# 信頼領域の採択規則と多周回4例の直接計算

[Marp PDF・全8ページ](acceptance.pdf) ・ [HTML](acceptance.html) ・ [原稿](acceptance.md) ・ [設定例](../../../examples/paper/acceptance/trust-region.toml) ・ [48試行の集計](results/summary.csv) ・ [全8,110回の履歴](results/iterations.csv) ・ [テスト結果](results/test-summary.txt)

**前回条件の方向3成分で、改善した試行が比の上限で大量に棄却された形跡はなかった。** 4例の両側判定は1,059回中854回を採択し、205回を下限側で棄却した。上限側は0回。片側判定で最初に変わったのは、採択した後の半径だった。方向を角度と長さで表すと、ケース1で片側判定とFilter付き判定が直接収束した。

## 実行前の指定

```toml
[trust_region]
acceptance_rule = "symmetric"
epsilon_1 = 0.01
epsilon_2 = 0.1
kappa = 0.25
```

```julia
using HybridDifferentialDynamicProgramming

# prob は HDDP または RecursiveHDDP
file = "examples/paper/acceptance/trust-region.toml"
status, trace, result = solve(prob; trust_region = file)
status, trace, result = solve(prob; acceptance_rule = :one_sided)
status, trace, result = solve(prob; trust_region = (
    acceptance_rule = "symmetric_filter", epsilon_1 = .01, epsilon_2 = .1, kappa = .25))
```

- `HDDP` と `RecursiveHDDP` の既定は `symmetric`。**変更前の従来版の判定を再現するには `one_sided` を指定する。** 4変数の `TwoBodyProblem` を `HDDP` 経由で解くアダプターの外側の幅は従来どおり0.5、他は0.1。設定表で変更できる。
- [設定読込](../../../src/core/options.jl#L21-L74) は表、辞書、TOMLパスに対応。旧表記 `ϵ1`、`ϵ2`、`κ` も有効。$0\le\epsilon_1<\epsilon_2<1,\ 0<\kappa<1$。未知の規則、同じ項目を別名で二重指定した表、異なる値の直接指定と表の併用はエラー。既存の再帰版 `use_filter=true` は `symmetric_filter` と同じ意味を持つ。
- [MSJL補足設定](../../../examples/missions/README.md) は `[trust_region]` と既存の `[solver.trust_region]` のどちらか一方を使う。既存の `hddp-native001.toml` の幅0.5を維持するときは、後者に `acceptance_rule` だけを追記すればよい。
- MSJLの `hddp-result.toml` には `diagnostics.acceptance_rule` と、`history` 以下に `ratio`、`decision`、`update`、`dj_exp`、`dj_act`、`trust_radius_before`、`trust_radius_after`、`ratio_cancelled` が残る。履歴のない0反復では実行規則の記録もない。設定をコマンドから一時的に上書きした場合、再開時の入力表は元の補足設定を引き継ぐ。

## どの判定を選ぶか

[Part 1 採択稿 p.34 式 (55)–(56)、p.37 Step 5](https://doi.org/10.1007/s10957-012-0039-0) と [Part 2 採択稿 pp.9–10 §3.4](https://doi.org/10.1007/s10957-012-0038-1) を参照した。Ozaki 版の判定は [原版 d4c3f39 の298–306行](https://github.com/naoyaozaki/HybridDifferentialDynamicProgramming.jl/blob/d4c3f39b46ebbae1fe200df75eb555cbf0e2043c/src/HybridDifferentialDynamicProgramming.jl#L298-L306) に合わせた。上限側を外した理由はここからは判断できない。

$$
\rho=\frac{J_{\mathrm{new}}-\bar J}{ER},\qquad
\Delta_\mathrm{grow}=\min((1+\kappa)\Delta,\Delta_{\max}),\qquad
\Delta_\mathrm{shrink}=\max((1-\kappa)\Delta,\Delta_{\min}).
$$

| 設定 | 採択して拡大 | 採択して維持 | 棄却して縮小 |
|---|---|---|---|
| `symmetric` | $1-\epsilon_1\le\rho\le1+\epsilon_1$ | 内側を除く $[1-\epsilon_2,1+\epsilon_2]$ | 外れた場合 |
| `symmetric_filter` | 上と同じ | 同じ外帯でFilterに通る場合 | 範囲外か外帯で支配された場合 |
| `one_sided` | $\rho\ge1-\epsilon_1$ | $1-\epsilon_2\le\rho<1-\epsilon_1$ | $\rho<1-\epsilon_2$ |

[共通の採否と半径更新](../../../src/hddp/acceptance.jl#L1-L35) は境界を含む上下限で比較する。例えば $\epsilon_2=0.1$ で浮動小数点の `abs(1.1 - 1)` は0.1をわずかに上回るため、差を使うと上端を落とし得る。各端点とその隣の浮動小数点数を [単体テスト](../../../test/unit/acceptance.jl#L7-L39) で確認した。

[Filter](../../../src/hddp/variants.jl#L24-L33) には初期点から、拡張項を除いた相平均の費用 $h$ と、連結した境界等式の2ノルムを相数で割った $f$ の非支配点を残す。外帯では全既存点について $h_\mathrm{new}<h_i$ または $f_\mathrm{new}<f_i$ が必要。内帯では支配されていても採択する。支配された点はFilterに残さない。棄却時はFilterも基準軌道も変更しない。区間不等式は別途検査する。

[再帰版](../../../src/hddp/forward_sweep.jl#L63-L79) の比は乗数項・二乗ペナルティ項込みの変化を使い、[従来版](../../../comparison/legacy_hddp/solve.jl#L231-L253) は従来の費用と乗数項を使う。規則を変えても各版の後退計算と目的関数の定義は同じ。今回の多周回試験はすべて `RecursiveHDDP` のみで解いた。

- `ER` と `actual` は符号付き変化。予測以上の減少は $\Delta J<ER<0$。両方正のときは比が大きくても拡張目的が増えている。拡張目的の減少だけで燃料消費が改善したとも限らない。
- 非有限の比は全規則で棄却。再帰版では以前からの丸め相殺処理を維持した。予測と実変化が丸め誤差内で一致し、予測がほぼゼロで、制約違反が半分未満になるときだけ比を1に置く。該当する行は `cancelled=true` で識別できる。
- `inner` と `outer` は採択した帯域、`above_band`、`below_band`、`filter_rejected`、`nonfinite_ratio`、`forward_failed` は棄却理由。`converged` は試行なしの収束判定。後退計算が失敗して比を計算できなかった場合、再帰版は `status` に原因を残し、その回の比を作らない。`max_lambda` は信頼領域部分問題のシフト探索の失敗、`max_iter` はその反復上限、`max_minor_iter` はHDDP全体の反復上限を表す。

## 同じ初期軌道からの比較

[前回](../2026-12-15-four-control/README.md) の地球出発・1.95 au 円軌道到着問題を使用した。初期質量1,000 kg、比推力2,000 s、推力上限は順に200、140、50、15 mN。推力率の初期値は円軌道間の速度差から概算し、方向は接線方向、終端乗数はゼロ。全試行でマスリークなし、補助費用なし。初期半径0.01、最大半径0.1、最小半径 $10^{-12}$、$\sigma_0=1$、$\kappa=0.25$、$\epsilon_1=0.01$、反復上限300。期待改善量・主実行可能性・KKT 残差の上限は順に $10^{-11},10^{-10},10^{-7}$。4例の飛行時間、区間数、各座標での変数スケールは前回の直接試行と揃えた。

### 方向3成分での結果

前回の外側の幅 $\epsilon_2=0.5$ を使用した直接試行。表の $f$ は返却点における無次元の等式残差の2ノルム。区間の不等式違反は [集計CSV](results/summary.csv) の `violation` で確認できる。

| ケース | 両側 採択/判定 | 下限側の棄却 | 上限側の棄却 | 両側での最大比 | 両側の $f$ | 片側の $f$ |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 192/245 | 53 | 0 | 1.0203 | 4.72×10⁻⁶ | 6.84×10⁻⁷ |
| 2 | 214/300 | 86 | 0 | 1.0254 | 2.93×10⁻⁷ | 8.85×10⁻⁷ |
| 3 | 173/214 | 41 | 0 | 1.0263 | 8.04×10⁻⁶ | 5.20×10⁻⁸ |
| 4 | 275/300 | 25 | 0 | 1.2127 | 1.05×10⁻⁶ | 1.35×10⁻⁶ |

両側はケース1・3で `max_lambda`、2・4で `max_minor_iter`。片側は全4例で300回に到達。片側で等式残差が減ったのは1・3、増えたのは2・4である。Filter付きでは前回の幅で外帯の38試行を追加棄却し、収束数は0/4だった。各法は最初の分岐後に異なる軌道をたどるため、棄却数の単純な差は同じ試行への判断が分かれた件数を表さない。

![ケース1の最初の14回の比と半径](assets/radius.svg)

**最初の分岐**はケース順に4、3、3、12回目。比は1.01440、1.01643、1.01682、1.21268で、両側と片側が同じ点を採択した。両側が半径を維持し、片側が拡大した。たとえば [ケース1の4回目](results/iterations.csv#L5) は $ER=-0.00494155,\ \Delta J=-0.00501272$ で、次の半径は0.01953125と0.0244140625に分かれた。

$\epsilon_2=0.1$ で上限を1.1に下げると、両側判定で **1,000回中1回** の上限棄却が発生した。ケース4の12回目で、比1.21268、予測変化 $-1.3131\times10^{-4}$、実変化 $-1.5924\times10^{-4}$。この回は予測以上に減少した。片側にしても同じケースは300回で未収束だった。なお、角度と長さで $\epsilon_2=0.5$ を使った両側判定では上限棄却が2回あったが、どちらも予測と実変化が正だった。

### 片側判定の反復上限だけを1,500回へ変更

[延長試験の最終点](results/extended.csv) ・ [3,313回の全履歴](results/extended-iterations.csv) ・ 方向3成分、$\epsilon_2=0.5$。各例の最初の300行は上限300回の履歴と全列一致した。

| ケース | 最小半径で停止した回 | 最大制約違反 | 停留性の残差 | 最終ペナルティ $\sigma$ |
|---|---:|---:|---:|---:|
| 1 | 820 | 2.38×10⁻¹³ | 7.91×10⁻⁴ | 3.59×10¹⁰ |
| 2 | 896 | 8.04×10⁻¹³ | 6.72×10⁻⁴ | 3.31×10⁹ |
| 3 | 671 | 9.95×10⁻¹³ | 3.45×10⁻⁴ | 1.84×10¹⁰ |
| 4 | 926 | 3.44×10⁻¹³ | 1.28×10⁻⁴ | 1.79×10¹² |

![片側判定の延長試験のKKT残差](assets/optimality.svg)

4例とも `trust_region_failed`。終端等式と推力制約が十分小さく、期待改善量も基準を満たした。一方で停留性だけがKKT残差の上限を超えていた。ペナルティの増加と半径縮小が同時に見られ、最終段の予測変化は $10^{-16}$〜$10^{-14}$ 程度である。最小半径のさらなる縮小より、ペナルティ更新前後の停留性と方向球の曲率を切り分ける試験を優先したい。これらの観測だけで原因を一つに確定することはできない。

### 角度と長さを使った4変数

方向を $d=\rho_d(\sin\theta\cos\phi,\cos\theta\cos\phi,\sin\phi)$ と表し、推力率・方向角2つ・長さ $0\le\rho_d\le1$ を最適化した。$\rho_d$ は採択比 $\rho$ とは別の量である。

| 座標 | $\epsilon_2$ | 両側 | 両側＋Filter | 片側 |
|---|---:|---:|---:|---:|
| 方向3成分 | 0.5 | 0/4 | 0/4 | 0/4 |
| 方向3成分 | 0.1 | 0/4 | 0/4 | 0/4 |
| 角度と長さ | 0.5 | 0/4 | 1/4 | 1/4 |
| 角度と長さ | 0.1 | 0/4 | 0/4 | 1/4 |

いずれも収束したのはケース1。幅0.5のFilter付きは17回目に両側判定と初めて分かれた。比0.52898は外帯に入るが、費用は0.34735から0.34997へ、等式残差は0.00509から0.01413へ悪化したため棄却した。片側は3回目の比1.01033で初めて半径が分かれた。

| ケース1の解 | 判定回数 | 終端質量 kg | KKT 残差 | 長半径誤差 m | 推力履歴 |
|---|---:|---:|---:|---:|---|
| [両側＋Filter・0.5](results/symmetric_filter-0.5/solutions.csv) | 57 | 655.285454 | 1.29×10⁻¹⁰ | −14.78 | [大きさ・各成分](assets/symmetric_filter-0.5/case1.svg) |
| [片側・0.5](results/one_sided-0.5/solutions.csv) | 53 | 655.055478 | 2.17×10⁻¹⁰ | +5.30 | [大きさ・各成分](assets/one_sided-0.5/case1.svg) |
| [片側・0.1](results/one_sided-0.1/solutions.csv) | 85 | 655.055478 | 9.70×10⁻¹¹ | −22.79 | [大きさ・各成分](assets/one_sided-0.1/case1.svg) |
| [前回の段階計算・両側](../2026-12-15-four-control/results/solutions.csv) | 565 | 655.901203 | 2.49×10⁻¹¹ | +7.27 | [大きさ・各成分](../2026-12-15-four-control/assets/case1.svg) |

前回は初期推定用の補助費用を段階的に外した。回数は準備段込み。今回の直接計算では補助費用を全く使っていない。収束した3試行とも [方向検査と慣性系再伝播](../../../examples/paper/four_control/run.jl#L24-L55) に通り、方向3成分に戻した同じ点でも更新なしに一次条件を満たした。活動制約を固定した接空間の最小曲率は正で、中心差分との差は $10^{-8}$ 未満。二次条件は停止基準に含めず別に検査した。各ディレクトリに両座標の制御則と基準点を保存した。大域最適性は未確認であり、4例共通の比較基準には引き続き前回の段階計算を使う。

## 再実行とデータの読み方

依存関係を準備したリポジトリのルートで、未使用の出力先を指定する。

```sh
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 scripts/test-windows.jl
julia --project=. --startup-file=no --compiled-modules=no --pkgimages=no --threads=4 examples/paper/acceptance/run.jl acceptance-results
python -B examples/paper/acceptance/verify.py acceptance-results
node examples/paper/acceptance/figures.mjs acceptance-results acceptance-assets
node examples/paper/scaling/figures.mjs acceptance-results/one_sided-0.5 acceptance-assets/one_sided-0.5 --thrust-only
```

最後のコマンドのフォルダー名を `one_sided-0.1` または `symmetric_filter-0.5` に替えると、ほかの2試行の推力図を生成できる。

- [試験コード](../../../examples/paper/acceptance/run.jl) は各規則の判定、採択前後の半径とFilterの判定を全採択点から検算する。反復CSVは判定前の基準点を記録し、`trial_h` と `trial_f` が試行点を表す。最終集計で返却点をまだ検査できていないときは `kkt` などを `NaN` とし、直前の値を流用しない。
- [独立検算](../../../examples/paper/acceptance/verify.py) は前回の両側直接計算8件と照合し、延長試験の最初の300回を全列で比較する。さらに慣性系の推力から二分法でKepler伝播をやり直す。3解でJuliaとの差は長半径で最大1.35 mm未満。目標長半径からの誤差とは区別する。
- [テスト集計](results/test-summary.txt) はJuliaのパッケージ2,282件と数値試験70,612件を別に集計した。テスト数は個別の検査数であり、最適化が収束した件数とは異なる。独立した2プロセスで25ファイルのSHA-256が一致した。
- 変更前のコミット `aa6bc8c` とMSJL標準2例を照合した。3変数は `one_sided`、4変数は `symmetric` で状態・制御・乗数・採択フラグ・予測変化・実変化が全て一致した。3変数の新しい既定では41回から42回に変わる。二つの旧テストは負の幅で棄却を強制していたため、現行の [制御則の保存試験](../../../test/integration/policy.jl#L45) と [回帰試験](../../../test/regression/regressions.jl#L195) では前進時の制御増分を制限し、実際の下限側棄却を起こすようにした。負の幅そのものは [入力エラーのテスト](../../../test/unit/acceptance.jl#L81-L99) で検査する。
