# HDDPの修正と数値検証

[修正スライド](hddp-fixes.pdf) と [Marp原稿](hddp-fixes.md) を収録しています。HTML版は図を内蔵しており、左右の矢印キーでページを切り替えられます。原稿の再変換にはMarpのHTML有効化と同じ階層の `assets` が必要です。

この資料の数値は14件を修正した時点の記録です。信頼領域の追加修正後の試行回数と、4変数モデルを含む再検証結果は[最新の数値比較](../2026-12-12-thrust/README.md)にあります。

## 再現方法

Windows上のJulia 1.12.6で検証しました。リポジトリまたは同梱の検証用プロジェクトの直下で実行してください。未解決の環境では最初に `julia --startup-file=no --compiled-modules=no --pkgimages=no --project=. -e "using Pkg; Pkg.instantiate(; allow_autoprecomp=false)"` で依存関係を取得します。

```powershell
julia --startup-file=no --compiled-modules=no --pkgimages=no --project=. scripts/test-windows.jl
julia --startup-file=no --compiled-modules=no --pkgimages=no --project=. docs/review/2026-12-12-fixes/compare.jl
```

- 全体テストは202件、比較は35件が成功しました。重複する検査を含むため合算していません。反復上限や積分失敗を意図的に起こす試験では警告が出ます。
- `before.toml` は d4c3f39 と同一の実装、`after.toml` は修正後の実測値です。状態列と入力列はJuliaの列優先順で保存しています。比較プログラムは通常これらを上書きしません。末尾に `--save` を付けると `after.toml` を更新します。
- `stages.csv` の段階0は修正前、1～6はスライド3ページと対応します。末尾2列は段階単位の検査数で、4ケース共通です。反復回数は収束確認だけの最終記録を除きます。
- `figures.py` はPython 3.11以上、NumPy、Matplotlib、日本語フォントを使います。図には実測系列のほか、解析式と再現例を使った模式図も含みます。
- 制約付きLQRでは旧目的値と反復数の固定判定を、入力列の解析解、上下限、目的値、終端の検査に置き換えました。二重積分器では反復が184回から195回に増えました。依存パッケージや数値計算環境により反復数や末尾の桁が変わる場合があります。

## 呼び出し側の変更点

- `:phase_constraint` は符号付きの和から最大絶対残差に変更しました。`:update` は制御更新を採用した回だけ真です。`:state_step` は採用時の状態変化のフロベニウスノルムです。
- 上限到達時の終了状態は `:max_minor_iter` です。進行中の試行が成功したことと、最適化問題が収束したことを区別します。
- フェーズ数は1に限定し、範囲外では `ArgumentError` を送出します。入力上限は有限かつ非負です。
- 積分の失敗、終点の欠落、非有限の終端値は `Dynamics.PropagationError` で通知します。候補の積分失敗は更新を棄却します。DestinySpiralで昇交点が定まらない場合と、絶対値の折れ点で導関数を求める場合には `DomainError` を送出します。
- 正定値でない信頼領域の問題では固有値分解を使います。以前のシフト係数 `λ₁⁺` は参照しません。
