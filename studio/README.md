# HDDP Studio

HDDP の単一前進区間を設計し、初期軌道と最適化後の軌道をブラウザで確認できます。

| 使い方 | 計算とデータ |
| --- | --- |
| [公開版](https://hddp-studio.taichi-uchida-offici.chatgpt.site/) | ログイン不要。Julia で計算した 27 ケースを比較できます。条件変更時の初期軌道はブラウザで近似し、入力は外部へ送信しません。 |
| [PC 用 ZIP](https://github.com/taichi-u/modified_HDDP/releases/download/studio-v1.1.0/HDDP-Studio.zip) | [起動方法](portable/README.md) に従い、各自の PC で Julia を使って最適化します。入力と結果はその PC に保存します。 |

公開版の「保存」でダウンロードした 3 つの TOML はローカル版の「TOML を開く」で使えます。

公開版の 27 ケースと配布 ZIP は [Studio 1.1.0](https://github.com/taichi-u/modified_HDDP/releases/tag/studio-v1.1.0) に対応します。3 変数と 4 変数の両方を共通の再帰計算で解くため、1.0.0 から反復回数や終了判定が変わることがあります。旧版の「太陽周回遷移」を読み込んで最初の反復で停止する場合は、信頼領域の初期半径 `Δ_ini` を新版の例と同じ `0.001` に設定してください。

## リポジトリから起動

リポジトリのルートで、初回に次の 2 つの環境を用意します。本体をセットアップ済みの場合は 2 行目だけ実行してください。

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=studio -e 'using Pkg; Pkg.instantiate()'
```

次回からは以下の 1 行で起動します。

```sh
julia --project=studio --threads=2,1 --gcthreads=1 studio/start.jl
```

Windows でパッケージキャッシュを無効にしている環境では、各コマンドの `julia` の直後に `--startup-file=no --compiled-modules=no --pkgimages=no` を追加します。

```powershell
julia --startup-file=no --compiled-modules=no --pkgimages=no --project=studio --threads=2,1 --gcthreads=1 studio/start.jl
```

端末に表示された URL（通常は [127.0.0.1:8771](http://127.0.0.1:8771/)）を開きます。初回の起動、プレビュー、計算には Julia のコンパイル時間がかかります。計算中も操作するために 2 スレッド以上を指定してください。終了は端末で Ctrl+C です。既定ポートが使用中の場合は 8780 まで順に試します。環境変数 `HDDP_STUDIO_PORT` でポートを固定できます。ローカル利用専用です。

## ケースを動かす

1. **設計** で「太陽中心・40区間の軌道遷移」を選びます。飛行時間、質量、推進系、初期状態、終端目標、伝播方式、許容値、信頼領域などを変更すると、入力した推力列を再伝播します。初期質量は kg、位置は km、速度は km/s です。
2. **保存** で入力だけを記録できます。**最適化を実行** すると、入力を別のディレクトリへ保存して HDDP を実行します。同時に実行できる計算は 1 件です。実行中は更新判定後の目的関数と無次元の終端残差を表示します。「停止」は次の判定時に反映されます。ブラウザを閉じてもサーバーが動いている間は計算が続きます。
3. **結果** で終了判定、質量、推力、収束履歴を確認します。`optimal` と `first_order_converged` を収束として扱います。その他の場合も、出力可能な軌道は保存します。「判定の詳細」で返却点の検査値を確認してください。収束図の縦軸は対数で、1e-16 以下は下限にまとめています。
4. **この解を初期推定に使う** で再開します。自分で再開する場合は、元の `config.toml` と結果の `iniguess.toml`、`hddp-result.toml` を選びます。推力と乗数を引き継ぎ、反復番号と信頼領域の半径は初期化します。

このソースから起動するローカル版では、[数値例13件](../docs/review/2026-12-16-msjl-cases/README.md) のうち単一前進区間の11件を選べます。順逆2相はコマンドラインから実行します。公開版とリリース済み ZIP の例は従来どおりです。

「ファイル」から保存済みの入力、または手元の [MSJL 共通設定・初期推定・HDDP 補足設定](../examples/missions/README.md) を選びます。固定時間では等時間刻みで、連続推力、離散力積、Sundman に対応します。等角度の例では補足設定の `[fixed_angle]` が角度刻みと終端条件を定め、飛行時間は伝播結果を表示します。制御形式、区間数、初期推力列は読み込むファイルで指定します。`[optimality]` と `[quality]` の明示指定は補足設定が優先されます。

- 軌道図は節点間を線分で結び、短い区間は出発点からの差分を描きます。3D は平行投影です。ドラッグで視点を回転し、Shift とドラッグで移動、ホイールで拡大・縮小します。凡例で項目ごとに表示を切り替えられます。
- 矢印は慣性系推力の表示面への投影です。離散力積では区間時間で割った等価推力を示します。終端の位置・速度誤差は各 3 成分のユークリッドノルムです。
- Ctrl+O で入力を開き、Ctrl+S で保存、Ctrl+Enter で実行します。macOS では Command も使えます。
- 入力と結果は `studio/work/<id>/` とその中の `result/` に保存されます。保存先は環境変数 `HDDP_STUDIO_WORK` で変更できます。元ファイルを上書きしません。TOML を書き直すときはコメント・空白・キー順を保持せず、タイムゾーン付き日時は文字列になります。

## 太陽中心・40区間の軌道遷移の設定

操作確認用に作成した太陽中心の二体問題です。実在のミッションや天体への到着を表すものではありません。[共通設定](../examples/missions/two_arc_rendezvous/config001.toml)、[初期推定](../examples/missions/solar_transfer_40/iniguess001.toml)、[補足設定](../examples/missions/solar_transfer_40/hddp001.toml) を組み合わせます。飛行時間は 236 日、区間数は 40、初期質量は 1,000 kg です。終端目標は初期推力列を 0.88 で割った指令を連続推力で伝播して作成しました。

## テスト

```sh
julia --project=studio --threads=2,1 --gcthreads=1 studio/test.jl
```

一時ディレクトリでサンプルの伝播、進捗と反復履歴の一致、入力の変更、保存、再開、入力エラーの扱いを確認します。

## 配布版の作成

リポジトリ直下で Python 3.9 以降を使い `python studio/package.py` を実行すると、`dist/HDDP-Studio.zip` とその SHA-256 を得られます。配布用プロジェクトは UI と HDDP の実行に必要な Julia 依存関係をまとめ、Julia 1.12 用の Manifest を同梱します。Julia 本体と依存パッケージは含みません。展開先で `julia --startup-file=no --project=. --threads=2,1 --gcthreads=1 launch.jl --test` を実行して確認してください。

## 公開版の保守

`studio/public` が静的サイトの配信ルートです。TOML の解析と出力に smol-toml 1.9.1 を同梱しています（[BSD-3-Clause](public/toml/license.txt)）。次のコマンドはリポジトリ直下で実行します。

```sh
# 計算済みの例題を再生成する場合のみ実行
julia --project=studio --threads=2,1 --gcthreads=1 studio/generate-public.jl
# Node.js 22.12 以降でサンプルとブラウザ側の数値伝播を検証
node --test studio/test-public.mjs
# ローカルで公開版を確認
python -m http.server 8774 --bind 127.0.0.1 --directory studio/public
```

サンプル再生成は `studio/work` を読みません。引数で別の出力ディレクトリを指定できます。
