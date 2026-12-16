# 以前の入力ファイルの移動先

新しい数値例は [examples](../examples/README.md) から探せます。パスを直接指定するスクリプトでは次の対応で変更してください。

| 以前の場所 | 現在の場所 |
| --- | --- |
| `data/lqr_*.toml` | [examples/analytical/lqr](../examples/analytical/lqr) |
| `data/doubleinteg_*.toml` | [examples/analytical/double_integrator](../examples/analytical/double_integrator) |
| `data/msjl/` 直下の3変数・4変数の入力 | [examples/missions/two_arc_rendezvous](../examples/missions/two_arc_rendezvous) |
| `data/msjl/` 内の各ケースのフォルダー | [examples/missions](../examples/missions) 配下の同名フォルダー |
| `studio/examples/transfer-*.toml` | [examples/missions/solar_transfer_40](../examples/missions/solar_transfer_40) |

解析例では旧 `*_config001.toml` が解法用の `hddp001.toml`、旧 `*_traj_iniguess001.toml` が `iniguess001.toml`、旧 `*_traj_optimal001.toml` が `legacy_solution001.toml` です。新しい `config001.toml` には問題定義を記載しました。40区間の軌道遷移では [共通の推進系と単位設定](../examples/missions/two_arc_rendezvous/config001.toml) を参照します。

このフォルダーの `twobody*`、`destiny_spiral*` と [lib](lib) は、既存ノートブックや物理検査で参照する旧形式の資料です。
