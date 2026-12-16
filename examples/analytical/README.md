# 解析例を実行する

位置と速度を状態とする39区間の離散問題です。入力の大きさと終端の位置・速度を制約します。すべてモデル単位です。

| ID | 制御の費用 | 入力上限 | 照合方法 |
| --- | --- | ---: | --- |
| [lqr](lqr/config001.toml) | 二乗和 | 100 | 上限が効かない最小エネルギー解 |
| [bounded_lqr](bounded_lqr/config001.toml) | 二乗和 | 0.8 | 両端の各8区間で上限に達する解析解 |
| [double_integrator](double_integrator/config001.toml) | 平滑化した絶対値の和 | 1 | 数値基準値、独立手法、再伝播 |

状態を $x_k=(r_k,v_k)^T$、入力を $u_k$ とし、$x_{k+1}=A x_k+B u_k$ とします。初期状態は $(-10,0)^T$、終端は $(0,0)^T$、初期推定の入力は全区間ゼロです。LQR の区間費用は $c_u u_k^2$、二重積分器は $c_u\sqrt{u_k^2+10^{-6}}$ です。終端誤差の二乗に重み `cxf` を掛けた和も計算します。

## 入力と再開

解析例は軌道例とファイル名を揃えています。内容は線形モデル用で、MSJL の天体・推進系の設定は使いません。

- `config001.toml` にモデル名、行ごとの行列 A、列ベクトル B、目標、費用係数、入力上限を指定します。
- `iniguess001.toml` に初期状態、制御履歴、乗数、静的パラメータを指定します。
- `hddp001.toml` に反復上限、許容誤差、信頼領域などを指定します。

```sh
julia --project=. examples/analytical/run.jl --list
julia --project=. examples/analytical/run.jl --example lqr lqr-run
julia --project=. examples/analytical/run.jl lqr-run/config001.toml lqr-run/result/iniguess001.toml lqr-run/hddp001.toml lqr-restart
```

`--example` は指定した新規フォルダーへ入力3ファイルをコピーし、配下の `result/` に結果を書きます。ファイルを直接渡す場合は最後の引数が結果フォルダーです。既存の出力先は上書きしません。未収束時の終了コードは 2 です。

| 出力 | 内容 |
| --- | --- |
| `iniguess001.toml` | 次の実行に渡す初期推定と乗数 |
| `hddp-result.toml` | 終了理由、解の品質、目的関数、終端残差、全状態・入力、乗数、評価できた最適性指標 |
| `hddp-policy.toml` | 利用できる場合の制御則とその基準点 |

`legacy_solution001.toml` は以前の保存解です。今回の初期推定と正解判定には使いません。

## Julia から読み込む

```julia
using HybridDifferentialDynamicProgramming
include("examples/analytical/cases.jl")
using .AnalyticalExamples
c = load_analytical_case("lqr")
status, history, solution = solve(c.problem; c.options...)
```

編集した入力には `read_analytical_case(config, guess, supplement)` を使います。[比較手順](../../comparison/README.md) および [解析解を使う検査](../../test/regression/original.jl) も参照してください。
