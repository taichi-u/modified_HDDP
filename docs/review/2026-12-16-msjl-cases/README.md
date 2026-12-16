# 軌道の数値例をMSJL共通ファイルで再現する

[Marp PDF](msjl-cases.pdf) ・ [スライド原稿](msjl-cases.md) ・ [13例の結果CSV](examples.csv) ・ [入力ファイルの定義](../../../examples/missions/README.md)

## まず1例を試す

リポジトリ直下で実行します。出力先には新しいフォルダー名を使います。

```sh
julia --project=. scripts/run-msjl.jl --list
julia --project=. scripts/run-msjl.jl --example two_arc_rendezvous_4 rendezvous --plot
julia --project=. scripts/run-msjl.jl rendezvous/config001.toml rendezvous/result/iniguess001.toml rendezvous/result/hddp-result.toml restarted
```

- `rendezvous/` にMSJL共通の `config001.toml` と `iniguess001.toml`、HDDP専用の `hddp001.toml` が入ります。補足に終端条件、重み、乗数、収束判定を置きます。
- `result/` の `iniguess001.toml` をMSJL側に戻せます。HDDPの再開には元の共通設定と `result/hddp-result.toml` も使います。再開時は反復と信頼領域を初期化します。
- `result/` には制御則の `hddp-policy.toml`、`states.csv`、`thrust.csv`、`convergence.csv` も入ります。`--plot` を付けると `figures/` に推力の大きさ、各軸の符号付き成分と一覧図をPNGとPDFで保存します。
- 既存のファイル3つを直接渡す形式も有効です。指定した初期推定のファイル名が出力にも引き継がれます。

## 数値例の選び方

`_3` は直交推力3成分、`_4` は推力率と方向3成分です。4変数では推力率がゼロなら質量流量もゼロです。3変数では質量流量を平滑化しています。下表の `{3,4}` はどちらか1文字を指定します。

| 数値例 | 新しいID | 以前の呼び名 |
| --- | --- | --- |
| 太陽中心、1時間を2区間で解くランデブー | `two_arc_rendezvous_{3,4}` | `msjl3`, `msjl4` |
| 円軌道の惰行、半径・速さ・接線方向・赤道面 | `circular_orbit_coast_{3,4}` | `coast_sundman3`, `coast_sundman4` |
| 傾斜楕円軌道の惰行、遠い側の交点半径 | `inclined_ellipse_coast_{3,4}` | `coast_spiral3`, `coast_spiral4` |
| 赤道面の軌道条件を1反復だけ検査 | `equatorial_orbit_step_{3,4}` | `sundman3`, `sundman4` |
| 遠い側の交点半径を1反復だけ検査 | `far_node_step_{3,4}` | `spiral3`, `spiral4` |
| 太陽中心、236日・40区間の軌道遷移 | `solar_transfer_40` | Studio「太陽周回遷移」 |
| 順逆2相、質量と時間の接続 | `signed_mass_time` | `case001/hddp001.toml` |
| 順逆2相、燃料費用の検査 | `signed_fuel` | `case001/fuel.toml` |

[一覧の定義](../../../scripts/msjl-examples.jl) は過去の比較用IDも受け付けます。[従来版との比較](../../../comparison/legacy_hddp/verify.jl) では以前の `case` と新しい `example` を実行結果に併記します。モデルの型名 `TwoBodySundman` と `DestinySpiral` は維持しました。惰行の2問題は無次元の検算用初期条件に地球の重力定数に合わせた単位を与えたものです。特定のミッションを模擬していません。

## 4変数での検証

Windows、Julia 1.12.6、BLAS 1スレッドで実行しました。回数は収束判定の回数です。残差は返却点での無次元終端制約の最大絶対値です。

| 問題 | 比較用設定 | 補足TOMLを使った結果 | 終端残差 | KKT残差 |
| --- | --- | --- | ---: | ---: |
| 2区間ランデブー | 150回で上限 | 44回で一次収束 | 5.01e−13 | 2.54e−12 |
| 円軌道の惰行 | 108回で信頼領域の下限 | 20回で一次収束 | 3.11e−15 | 3.11e−15 |
| 傾斜楕円軌道の惰行 | 121回で信頼領域の下限 | 2回で一次収束 | 1.55e−15 | 1.55e−15 |

ランデブーには[既存のスケーリングと初期罰則](../../../examples/missions/two_arc_rendezvous/hddp-native001.toml)を使いました。惰行では推力方向が不定になるため、[円軌道](../../../examples/missions/circular_orbit_coast/hddp001.toml)と[傾斜楕円軌道](../../../examples/missions/inclined_ellipse_coast/hddp001.toml)で `primal_feasibility = 1e-10` と `kkt_residual = 1e-7` を明示しています。初期推力率は各区間1%で、解の最大推力率は円軌道で4.09e−14、傾斜楕円軌道でゼロでした。いずれも一次条件までの確認です。ソルバー本体の既定値は変えていません。

全13例のうち、3例が `optimal`、5例が `first_order_converged` でした。4例の `_step_` は1反復で停止する試験です。`signed_fuel` は100回で `max_iterations`、返却点の残差は0.17046で実行可能性を満たしませんでした。これら5例の保存データは経過の検査用です。

## 入出力と時刻を検算する

```sh
julia --project=. scripts/check-msjl-examples.jl all-cases
julia --project=. docs/review/2026-12-12-thrust/check-msjl-reader.jl /path/to/MultipleShooting.jl all-cases
julia --project=. comparison/legacy_hddp/verify.jl matched-cases
```

1. [一括実行](../../../scripts/check-msjl-examples.jl) で13例を実行し、保存した推定と補足を読み、更新を行わず全節点を再伝播しました。モデル単位の状態の最大絶対差は $8.50\times10^{-15}$ 以下、質量収支の最大誤差は $1.64\times10^{-13}$ kg 以下です。各例の数値は [examples.csv](examples.csv) にあります。
2. 2行目はMSJL参照版 `f978752` のソースがある場合に行います。[参照版リーダーの検査](../2026-12-12-thrust/check-msjl-reader.jl) は対象コードのハッシュを確認し、共通設定と計26件の初期推定を読みました。飛行時間・分割点・推力・保存済み4成分指令を照合しました。MSJL側での再最適化は行っていません。
3. [等角度の試験](../../../test/integration/msjl_examples.jl) では、出力された秒単位の区間幅で時間領域の二体連続推力方程式も積分し、各節点の無次元状態が絶対誤差 $10^{-10}$ 以内で一致することを確認しました。傾斜楕円軌道の4変数解は各0.1 radですが、区間幅は約35,676、35,819、36,105秒です。

対象はこの一覧の慣性系推力を使う軌道例です。ローカル版Studioは単一前進区間の11例を扱います。順逆2相はCLIで実行します。[解析例](../../../examples/analytical/README.md) は線形モデル用の3ファイルを使います。[論文のRTN指令](../../../examples/paper/README.md) と過去の比較記録は既存形式を維持しています。
