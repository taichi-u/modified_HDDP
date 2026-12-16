---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: MSJL共通形式で再現する軌道例
style: |
  section td mjx-container {font-size:94%!important}
  section p:has(>img) {text-align:center}
  section h6 {margin:0 0 6px!important}
  section h1 {line-height:1.26;margin:0 0 13px!important}
  section h1+p {margin:0 0 13px!important}
  section pre {margin:0 0 14px!important;padding:9px 20px!important;line-height:1.3!important}
  section pre code {line-height:1.3!important}
  section th,section td {padding:5px 14px!important}
  section {padding-top:42px!important;display:flex!important;justify-content:flex-start!important}
  section h6:first-child {margin-top:0!important}
  section h1+p {margin-top:0!important}
  section {background:white;color:#17334b;font:24px/1.45 "Yu Gothic","Meiryo",sans-serif;padding:50px 65px;justify-content:flex-start}
  h1 {color:#102e4a;font-size:41px;margin:0 0 14px}
  h6 {color:#006f70;font-size:20px;letter-spacing:.03em;margin:0 0 8px}
  p {margin:0 0 18px}
  code {font:22px/1.45 Consolas,"Yu Gothic",monospace;color:#143b53;background:#eef4f7}
  pre {font-size:22px;line-height:1.45;color:#143b53;background:#eef4f7;border:0;padding:15px 22px;margin:6px 0 22px}
  pre code {font-size:22px;padding:0}
  table {display:table;width:100%;font-size:22px;margin:2px 0 14px}
  th {color:white;background:#14344e}
  th,td {padding:10px 15px;border:0;border-bottom:1px solid #d6e0e6}
  tr,tr:nth-child(2n){background:white;border:0}
  strong {color:#006e6b}
  blockquote {position:absolute;bottom:68px;left:65px;right:65px;padding:12px 0 0;border:0;border-top:2px solid #b9d3d6;font-size:22px;color:#17334b}
  blockquote p {margin:0}
  .refs {position:absolute;bottom:22px;left:65px;font-size:17px;color:#476880}
  a {color:#1d6474;text-decoration:underline}
  section::after{right:54px;bottom:22px;font-size:17px;color:#456073}
  .grid {display:grid;grid-template-columns:1fr 1fr;gap:40px;margin-top:16px}
  .grid h2 {font-size:26px;font-weight:700;color:#006e6b;margin:0 0 12px}
  .grid p {font-size:22px;line-height:1.6}
  .flow {display:grid;grid-template-columns:1fr 90px 1fr;align-items:center;margin:15px 0 20px}
  .flow div:nth-child(2) {font-size:45px;text-align:center;color:#006e6b}
  .flow div:not(:nth-child(2)){border-left:5px solid #08746c;padding:15px 25px;background:#f0f6f7;line-height:1.6;font-size:22px}
  .flow b {color:#006e6b}
  .timing {position:relative;height:170px;margin:0 40px 10px 125px;border-bottom:2px solid #14344e;background:linear-gradient(to bottom, #d0dfe1 1px, transparent 1px) 0 0 / 100% 33.333%}
  .timing span {position:absolute;left:-78px;font-size:18px;transform:translateY(50%)}
  .timing div {position:absolute;bottom:0;background:#067570;width:100px}
  .timing div b,.timing div i {position:absolute;left:50%;white-space:nowrap;transform:translateX(-50%);font-size:21px;font-style:normal}
  .timing div b {top:-36px;color:#006e6b}
  .timing div i {bottom:-39px}
---

###### 01　／　HDDP 数値検証　　　2026.12.16
# 軌道例を、調べたい現象と制御の変数数で選ぶ
MSJL は MultipleShooting.jl の略称。`TwoBodySundman` と `DestinySpiral` はモデルの型名。

| 以前の呼び名 | 画面で選ぶ数値例 | コマンドラインのID |
| --- | --- | --- |
| MSJL 4変数 | 太陽中心・2区間ランデブー | `two_arc_rendezvous_4` |
| TwoBodySundman | 円軌道の惰行 | `circular_orbit_coast_4` |
| DestinySpiral | 傾斜楕円軌道の惰行 | `inclined_ellipse_coast_4` |

<div class="grid"><div><h2>末尾の数字は制御の変数数</h2><p>3 は直交推力の3成分。4 は推力率と方向の3成分。惰行の4変数例では質量流量の平滑化を使わない。</p></div><div><h2>1反復検査は名前に明記</h2><p>赤道面の軌道条件と交点半径には、各1反復で止める試験もある。IDに <code>_step_</code> が付く。</p></div></div>

> `julia --project=. scripts/run-msjl.jl --list` で13例のIDと日本語名を確認できる。

<div class="refs">scripts/msjl-examples.jl　16–39行　　　studio/web/index.html　51–69行　　　旧IDからも同じ3ファイルを読める</div>

---

###### 02　／　入力と保存先
# 13例ともMSJLの2ファイルとHDDP補足で実行する
例を選ぶと入力を新しいフォルダーにコピーし、計算後の初期推定を別に保存する。

```sh
julia --project=. scripts/run-msjl.jl --example circular_orbit_coast_4 circle
```

<div class="flow"><div><b>入力　circle/</b><br>config001.toml　共通設定<br>iniguess001.toml　状態と推力<br>hddp001.toml　終端条件・乗数・判定</div><div>→</div><div><b>出力　circle/result/</b><br>iniguess001.toml　更新した初期推定<br>hddp-result.toml　再開条件と診断<br>hddp-policy.toml　制御則</div></div>

**MSJLで使う**　元の共通設定と更新した初期推定を組み合わせる。
**HDDPを再開する**　上の2つに `hddp-result.toml` を加える。

> MSJL参照版で実行前後の26件を読み、時間・推力を照合した。MSJL側の再最適化は検証範囲外。

<div class="refs">scripts/run-msjl.jl　7–28行　　　docs/review/2026-12-12-thrust/check-msjl-reader.jl　　　参照版 f978752</div>

---

###### 03　／　傾斜楕円軌道の惰行　　4変数、3区間、各0.1 rad
# 飛行時間を等分すると第2節点が約239秒遅れる
角度を等分したときの節点時刻を積分し、MSJLの飛行時間と分割点に書き戻す。

$$
\frac{dt}{d\nu}=\frac{\lVert r\rVert^2}{\lVert r\times v\rVert},
\qquad T=t_3-t_0,\qquad \text{tau\_fwd}_k=\frac{t_k-t_0}{T}
$$

**時間を等分した場合の遅れ [s]**　　$kT/3 - (t_k-t_0)$　　　$T=107{,}599.76$ s

<div class="timing"><span style="bottom:0">0</span><span style="bottom:33.333%">100</span><span style="bottom:66.667%">200</span><span style="bottom:100%">300</span><div style="left:7%;height:0"><b>0</b><i>出発</i></div><div style="left:32%;height:63.634%"><b>190.90</b><i>第1節点</i></div><div style="left:57%;height:79.637%"><b>238.91</b><i>第2節点</i></div><div style="left:82%;height:0"><b>0</b><i>終端</i></div></div>

> 惰行では全区間の推力がゼロでも時計は進む。出力された実時間で再積分し、各節点の状態を照合した。

<div class="refs">src/io/history.jl　10–31行　　　src/io/msjl_angular.jl　33–43行　　　inclined_ellipse_coast_4 / result / thrust.csv</div>

---

###### 04　／　同じ初期推定からの検証
# 4変数の3例は、例ごとの設定で一次条件を満たした
比較用の単位スケールと、各例の補足ファイルを読み込む実行で、終了理由を比較した。

| 問題 | 比較用設定 | 補足ファイル使用時 | 終端残差 | KKT残差 |
| --- | --- | --- | ---: | ---: |
| 2区間ランデブー | 150回で上限 | 44回で一次収束 | 5.01e−13 | 2.54e−12 |
| 円軌道の惰行 | 108回で半径下限 | 20回で一次収束 | 3.11e−15 | 3.11e−15 |
| 傾斜楕円軌道の惰行 | 121回で半径下限 | 2回で一次収束 | 1.55e−15 | 1.55e−15 |

<div class="grid"><div><h2>ランデブーの調整</h2><p>推力率のスケールは 0.1、位置と速度に対する乗数のスケールはそれぞれ 10⁴ と 10。初期罰則は 10⁵。</p></div><div><h2>惰行例の停止条件</h2><p>推力ゼロで方向が不定になる。実行可能性 10⁻¹⁰、KKT残差 10⁻⁷ を上限として補足に明記した。</p></div></div>

> 回数は判定回数。残差は返却点の無次元量。ソルバーの既定値は維持し、二次条件の成立は未確認。

<div class="refs">comparison/legacy_hddp/verify.jl　115–170行　　　data/msjl/hddp-native001.toml　　　各例の diagnostics.returned_point</div>

---

###### 05　／　推力履歴　　太陽中心・2区間ランデブー、4変数
# 30分で推力の向きが変わり、消費量は計2.78 g
推力の大きさと、慣性系で符号を持つ各軸の成分を並べて確認する。

![w:635](assets/thrust-history.png)

> 2区間の推力は 6.50 mN と 23.81 mN。惰行例の微小推力でメモリを使い切る目盛の外挿も修正した。

<div class="refs">two_arc_rendezvous_4 / result / thrust.csv　　　scripts/plot-thrust.jl　48–65行　　　--plot で大きさ・各軸も個別に保存</div>

---

###### 06　／　全13例の検証結果　　Windows ・ Julia 1.12.6
# 全例で保存後の軌道を再現し、8例が収束した
MSJLの読込に成功したか、保存後の初期推定から軌道が戻るか、HDDPが収束したかを別々に確認した。

| 結果 | 件数 | 該当する数値例 |
| --- | ---: | --- |
| 局所最適性の判定を通過 | 3 | 3変数の2区間ランデブーと惰行2例 |
| 一次条件を通過 | 5 | 4変数の上記3例、40区間の遷移、順逆2相の質量・時間接続 |
| 1反復で検査を終了 | 4 | 赤道面の軌道条件と交点半径、それぞれ3変数・4変数 |
| 100回で未収束 | 1 | 順逆2相の燃料費用。返却点の最大制約残差は 0.17046 |

**再伝播**　保存前後で全節点の最大絶対差は $8.50\times10^{-15}$ 以下（無次元）。
**質量収支**　積分による質量変化と消費量の差は全例で $1.64\times10^{-13}$ kg 以下。

> ローカル版Studioは単一前進区間の11例に対応。順逆2相の2例はコマンドラインから実行する。

<div class="refs">scripts/check-msjl-examples.jl　9–56行　　　examples.csv　　　test/integration/msjl_examples.jl　23–103行</div>
