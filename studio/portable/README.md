# HDDP Studio 1.1.0 ローカル版

各自の PC で Julia が HDDP を計算し、普段のブラウザで操作できます。GitHub のアカウントや Git、Python、クラウドサーバーは不要です。

## 起動方法

1. [Julia 公式サイト](https://julialang.org/install/) から Julia 1.12 以降をインストールします。動作確認には 1.12.6 を使用しています。すでにインストール済みなら、端末で `julia --version` を確認してください。
2. ZIP を書き込み可能なローカルフォルダにすべて展開してください。ZIP ビューアの中からは起動できません。
3. Windows は **Start-HDDP.cmd** をダブルクリックします。macOS と Linux は展開先の HDDP-Studio フォルダでターミナルを開き、`sh Start-HDDP.command` を実行してください。
4. 初回は依存パッケージを取得するので、インターネットに接続してください。起動時と初めて計算する際に、Julia のコンパイルに数分かかることがあります。端末を開いたままお待ちください。
5. ブラウザが自動で開きます。開かない場合は端末に表示された `http://127.0.0.1:...` を開いてください。ポートは通常 8771 です。

## 最初の計算

「設計」で「太陽周回遷移」を選び、「最適化を実行」を押してください。「実行中」で反復ごとの残差を、「結果」で計算軌道と推力・質量・収束履歴を確認できます。初期質量や飛行時間を変えて再実行できます。公開版で書き出した 3 ファイルは「TOML を開く」から読み込みます。

この版は固定時間・等間隔の二体問題の単一前進区間を扱います。再計算時は必ず終了判定と制約残差を確認してください。サンプルは動作確認用です。

入力・計算結果は展開先の `studio/work/` に保存されます。別の PC に ZIP を渡す際は、展開済みのフォルダを再圧縮せず、ダウンロードした ZIP を渡してください。共有フォルダや同期フォルダに展開すると、保存結果も共有・同期される場合があります。

**終了** は計算の終了を確認し、起動した端末で Ctrl+C を押します。ブラウザを閉じても計算は続きます。次回も同じファイルで起動できます。

## 起動に困ったとき

- Julia が見つからない場合は、インストール後に端末を開き直すか、環境変数 `JULIA_EXE` に Julia 実行ファイルの絶対パスを設定してください。
- 端末からは `julia --startup-file=no --project=. --threads=2,1 --gcthreads=1 launch.jl` でも起動できます。パッケージキャッシュに問題がある場合は `--startup-file=no` の後ろに `--compiled-modules=no --pkgimages=no` を追加します。
- ポートは `HDDP_STUDIO_PORT`、データ保存先は `HDDP_STUDIO_WORK` で変更できます。ブラウザの自動起動を止めるには `HDDP_STUDIO_BROWSER` を `0` に設定します。
- 動作テストは `julia --startup-file=no --project=. --threads=2,1 --gcthreads=1 launch.jl --test` です。テストデータは一時フォルダに作られます。
- 配布版のグラフはブラウザに表示されます。コマンドラインで `scripts/run-msjl.jl` のオプション `--plot` を使う場合は、CairoMakie を含む開発用プロジェクトを利用してください。

[ソースと操作ガイド](https://github.com/taichi-u/modified_HDDP/tree/studio-v1.1.0/studio) · [公開版](https://hddp-studio.taichi-uchida-offici.chatgpt.site/) · [ライセンス](../../LICENSE)
