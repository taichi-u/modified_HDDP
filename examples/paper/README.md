# Lantoine & Russell の再現例

[論文検証スクリプト](verify.jl) は論文固有の状態・境界条件を Julia で定義し、結果を `verification.toml` に記録します。出力先には新しいフォルダーを指定してください。

```sh
julia --project=. examples/paper/verify.jl paper-run
```

| 対象 | 入力・実装 |
| --- | --- |
| Part 1 の線形二次問題、循環境界 | [linear_quadratic.jl](linear_quadratic.jl) ・ [cycle.jl](cycle.jl) |
| 採択条件と停止判定 | [acceptance](acceptance/run.jl) ・ [termination](termination/run.jl) |
| Part 2 の軌道例と GTOC4 の境界データ | [orbits.jl](orbits.jl) ・ [gtoc4.jl](gtoc4.jl) |
| 多周回の条件、スケーリング、4変数推力 | [relaxation](relaxation) ・ [scaling](scaling) ・ [four_control](four_control) |
| 離散力積、連続推力、Sundman 変換 | [propagation](propagation/run.jl) |

[MSJL 入力を使う軌道例](../missions/README.md) は共通の設定、初期推定、HDDP 補足を読みます。論文の多周回例は区間先頭の力積と Kepler 伝播を使います。モデルによる差と未収束の例は [伝播方法の比較](../../docs/review/2026-12-16-propagation/README.md) を確認してください。
