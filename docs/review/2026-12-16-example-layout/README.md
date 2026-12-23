# 入力の配置を変えても、同じ数値解を再現できるか

[スライド PDF](layout.pdf) ・ [Marp 原稿](layout.md) ・ [3手法の数値比較](comparison.csv) ・ [39区間の制御履歴](controls.csv) ・ [図の生成](plot.mjs)

[数値例の一覧](../../../examples/README.md) と [移動先一覧](../../../data/README.md) から入力を選べます。今回の変更は問題定義、実行・比較スクリプト、テストと資料が対象です。再帰版 HDDP の計算式と既定の収束条件は維持しています。

## 解析例3件

Windows で Julia 1.12.6、4スレッド、BLAS 1スレッドを使用しました。移動前の版は [7b50d10](https://github.com/taichi-u/modified_HDDP/tree/7b50d102f29be39afb47fd352050b2c41b602075) です。初期状態、制御列、目標、各モデルの係数を揃え、移動前後の再帰版で全状態・全制御・終端乗数・判定回数と履歴末尾の目的関数を比較しました。いずれも同一の浮動小数点値でした。再保存した初期推定からも同じ状態・制御を再現しました。

| 問題 | 判定回数 | 再帰版の目的関数 | 終端誤差の最大成分 | KKT 残差 |
| --- | ---: | ---: | ---: | ---: |
| 最小エネルギー | 3 | 14.39496176 | 4.61 × 10⁻¹⁶ | 2.96 × 10⁻¹² |
| 入力上限付き | 40 | 14.84507686 | 7.52 × 10⁻¹⁶ | 2.66 × 10⁻¹⁵ |
| 平滑化最小燃料 | 276 | 17.71408085 | 8.88 × 10⁻¹⁶ | 3.28 × 10⁻⁸ |

![3例の入力履歴。モデル単位で区間ごとに表示](assets/controls.svg)

入力を $u_k$、状態を $(r_k,v_k)$、区間番号を $k=1,\ldots,39$ とします。3例とも、保存した入力を次の式に戻し、全40節点で状態を照合しました。

$$
r_{k+1}=r_k+0.15v_k,\qquad v_{k+1}=v_k+0.25u_k
$$

最小エネルギー解の検算には $u_k=c(20-k)$ を使います。終端位置から $c=10/(0.15\cdot0.25\sum_{j=-19}^{19}j^2)$ です。上限付きの例は $u_k=\operatorname{clamp}(c(20-k),-0.8,0.8)$ とし、両端各8区間の飽和を反映して $c$ を求め直します。[回帰検査](../../../test/regression/original.jl#L8) に導出に対応する計算があります。平滑化最小燃料は数値解同士を照合しました。

[比較表](comparison.csv) では全手法で区間費用と終端費用を再計算しています。浮動小数点の加算順で履歴の末尾との差が生じるため、手法間では同じ総和の計算を使います。再帰版との目的関数の最大絶対差は $8.79\times10^{-13}$、状態は $9.06\times10^{-10}$、入力は $3.62\times10^{-9}$ でした。従来版・再帰版は各3件とも `optimal`、多点シューティングは独自の判定で各3件とも `solved` でした。各手法の設定差は [比較手順](../../../comparison/README.md) にまとめました。

## 軌道例13件

移動前後で各例の入力3ファイルと出力6ファイル、一覧 CSV の計118ファイルがバイト単位で一致しました。結果は [13件の一覧](../2026-12-16-msjl-cases/examples.csv) と同じです。8件が収束、4件は1反復で終える動作検査です。`signed_fuel` は100反復で最大残差 0.17046 が残りました。

別途、[従来版との比較](../../../comparison/legacy_hddp/verify.jl) で35行の代表値と終端状態を照合しました。数値の代表値は一致しました。旧版の4変数ランデブーを単位スケールで解く比較の3試行目だけ、行列分解失敗の停止回数が29回から33回、入力制約違反が $2.22\times10^{-16}$ から0に変わりました。両方とも `numerical_failure` です。通常の再帰版の4変数例は設定ファイルのスケールで44回、`first_order_converged` です。

MSJL 参照版 `f978752` では設定、初期推定、再開用の更新推定と推力計算を照合しました。MSJL 側での再最適化は実施していません。

## 再現手順

Windows の全体検査は3,497件が通過しました。そのうち比較用の829件は、比較用の入口だけでも再実行しました。別途、軌道例の保存と再開80件、Studio 126件、MSJL 参照版の推力・入力関連234件と13例の読み込み129件、終了判定と従来版照合528件が通過しました。

リポジトリのルートで実行します。保存先は未使用の名前を指定してください。各解析例の `result/hddp-result.toml` の `controls` が図の元データです。

```sh
julia --project=. examples/analytical/run.jl --example lqr lqr-run
julia --project=. examples/analytical/run.jl --example bounded_lqr bounded-run
julia --project=. examples/analytical/run.jl --example double_integrator fuel-run
julia --project=. comparison/analytical.jl --all > new-comparison.csv
julia --project=. scripts/check-msjl-examples.jl orbit-runs
julia --project=. comparison/legacy_hddp/verify.jl matched-runs
julia --project=. test/runtests.jl
node docs/review/2026-12-16-example-layout/plot.mjs
```
