# 検査の実行

リポジトリのルートから、検査したい範囲を選んで実行します。

| コマンド | 範囲 |
| --- | --- |
| `julia --project=. test/hddp.jl` | HDDP 単独の検査 |
| `julia --project=. test/comparison/runtests.jl` | 比較手法を読み込む検査 |
| `julia --project=. test/runtests.jl` | 上記を順に実行 |
| `julia --project=. scripts/test-windows.jl` | 乱数を固定し、全体の検査件数を集計 |

[unit](unit) は数式と個々の処理、[integration](integration) は入出力とソルバーの連携、[regression](regression) は既知の数値解・解析解と過去の不具合、[physics](physics) は運動方程式と物理量を確認します。[comparison](comparison) は従来版 HDDP、射影法、多点シューティングを明示的に読み込みます。

[共通のテスト設定](setup.jl) は両方の入口から利用します。解析例の入力は [examples/analytical](../examples/analytical/README.md) から読み、最小エネルギー解は [独立した式](regression/original.jl) で検算します。数値例を追加する際は、他手法を必要とする検査だけを比較側に置いてください。
