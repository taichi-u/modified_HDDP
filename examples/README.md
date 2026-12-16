# 数値例を選ぶ

問題ごとに入力を管理します。HDDP の実行と他手法との比較は同じ入力を読みます。以下のコマンドはリポジトリのルートで実行してください。

| 調べたいこと | 問題定義と実行手順 | 入力 |
| --- | --- | --- |
| 解析解との一致、入力の飽和、燃料費用の平滑化 | [analytical](analytical/README.md) | モデル用 TOML、初期推定、HDDP 設定 |
| Lantoine & Russell の式と数値例 | [paper](paper/README.md) | 論文固有の Julia モデル、軌道要素、補足設定 |
| 二体問題、低推力、順逆のフェーズ接続 | [missions](missions/README.md) | MSJL 共通の設定・初期推定と HDDP 補足 |

```sh
julia --project=. examples/analytical/run.jl --list
julia --project=. scripts/run-msjl.jl --list
```

## 同じ入力を使って解法を比較する

[検証記録](../docs/review/2026-12-16-example-layout/README.md) ・ [制御履歴と比較表のスライド](../docs/review/2026-12-16-example-layout/layout.pdf)

たとえば [入力上限付き LQR](analytical/bounded_lqr) を解き、従来版 HDDP、多点シューティングと比較します。最初のコマンドは入力のコピーと結果を新規フォルダーに保存します。次のコマンドはリポジトリ内の同じ3ファイルを読み、比較表を標準出力に書きます。

```sh
julia --project=. examples/analytical/run.jl --example bounded_lqr bounded-run
julia --project=. comparison/analytical.jl bounded_lqr
```

| 役割 | 入口 |
| --- | --- |
| HDDP の計算 | [src](../src/HybridDifferentialDynamicProgramming.jl) の `solve` |
| 旧手法の呼び出し、比較表 | [comparison](../comparison/README.md) |
| 解析解・物理・入力・再開の検査 | [test/hddp.jl](../test/hddp.jl) |
| 解法間の照合 | [test/comparison](../test/comparison/runtests.jl) |

旧ファイルを直接指定していた場合は [移動先の一覧](../data/README.md) を参照してください。新しい入力を追加するときは、モデルと初期推定を問題のフォルダーに置き、検査に使う期待値は [test](../test/README.md) に置きます。
