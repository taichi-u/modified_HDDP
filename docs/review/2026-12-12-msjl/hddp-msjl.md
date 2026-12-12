---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: MSJLの初期推定をHDDPで更新する
description: 共通の軌道ファイル、補足TOML、二体問題での検証
style: |
  section:not(.cover){display:block!important; align-content:start!important; padding-top:39px!important}
  section:not(.cover) h6{margin:0 0 6px!important}
  section:not(.cover) h1{margin:0 0 9px!important}
  section:not(.cover) h1+p{margin:0 0 21px!important}
  section:not(.cover) .pair{min-height:365px;align-items:center}
  section.overview th,section.overview td{padding:8px 14px!important}
  section.overview th:first-child,section.overview td:nth-child(2){white-space:nowrap}
  section:not(.cover) blockquote{bottom:71px;font-size:22px}
  section:not(.cover) blockquote p{margin:0!important}
  section:not(.cover) .refs{font-size:16px}
  section.compact .pair p{font-size:22px}
  section.compact h1+p{font-size:23px}
  section.compact .pair table{font-size:21px}
  section.compact .pair td,section.compact .pair th{padding:10px 10px}
  section.compact pre{font-size:20px}
  section:not(.cover) .refs a{white-space:nowrap}
  section:not(.cover) .pair>div>p:has(img){margin:0!important}
  section:not(.cover) .pair>div>*:first-child{margin-top:0!important}
  section:not(.cover) .pair>div>*:last-child{margin-bottom:0!important}
  section:not(.cover) .pair>div p{line-height:1.45}
  section {background:#fff; color:#17334b; font-family:'Yu Gothic','Meiryo',sans-serif; font-weight:500; font-size:24px; line-height:1.49; padding:40px 62px 60px; justify-content:flex-start; letter-spacing:0; }
  h1,h2,h3,h6,p,ul,pre,table,blockquote{margin:0}
  h6{font-size:19px;color:#006f70;font-weight:700;letter-spacing:.035em;margin:0 0 7px}
  h1{font-size:40px;letter-spacing:-.025em;color:#102e4a;line-height:1.32;margin:0 0 11px;font-weight:700}
  h1+p{font-size:24px;color:#36546b;line-height:1.44;margin:0 0 22px}
  h2{font-size:25px;color:#153550;font-weight:700;line-height:1.45;margin:0 0 8px}
  strong{color:#006e6b;font-weight:700}
  em{font-style:normal;font-weight:700;color:#b53828}
  .pair{display:grid;grid-template-columns:minmax(0,1.1fr) minmax(0,1fr);column-gap:50px;align-items:center;min-height:334px}
  .pair>div{min-width:0}
  .pair p{margin:9px 0 13px}
  .pair p:last-child{margin-bottom:0}
  .pair p:first-child{margin-top:0}
  .pair img{display:block;width:100%;height:351px;object-fit:contain}
  .pair p:has(img){margin:0}
  .pair h2:not(:first-child){margin-top:20px}
  pre{white-space:pre-wrap;overflow:visible;font-size:21px;line-height:1.45;border:0;border-radius:0;background:#eef4f7;color:#143b53;padding:15px 17px;margin:12px 0 19px}
  code{font-size:.89em;background:#eef4f7;color:#19425b;padding:.05em .19em;font-family:Consolas,'Yu Gothic',sans-serif}
  pre code{font-size:1em;background:transparent;padding:0;white-space:pre-wrap}
  mjx-container[display="true"]{font-size:102%!important;margin:15px 0!important}
  table{width:100%;display:table;font-size:23px;margin:7px 0 12px;border-collapse:collapse;line-height:1.45}
  tr, tr:nth-child(2n){background:#fff;border:0}
  table th,table td{padding:12px 14px;border:0;border-bottom:1px solid #d6e0e6;text-align:left}
  th{background:#14344e;color:white;font-size:21px;font-weight:700}
  table td:first-child{font-weight:700}
  .pair table{font-size:22px}
  .pair th{font-size:20px}
  .pair td,.pair th{padding:13px 12px}
  blockquote{position:absolute;bottom:74px;left:62px;right:62px;padding:14px 0 0;border:0;border-top:2px solid #b9d3d6;font-size:23px;line-height:1.4;color:#17334b}
  blockquote p{margin:0}
  .refs{position:absolute;bottom:24px;left:62px;right:100px;line-height:1.4;font-size:15px;letter-spacing:0;color:#4c6576}
  a{color:#1d6474;text-decoration:underline;text-underline-offset:3px}
  section::after{right:47px;bottom:23px;font-size:16px;color:#456073;font-weight:600}
  section.cover{background:#102e4a;color:#f0f8f9;justify-content:center;padding:65px 86px}
  section.cover h1{font-size:55px;line-height:1.27;color:white;letter-spacing:-.025em;margin:0 0 22px}
  section.cover h6{font-size:27px;color:#8edbd5;margin:0 0 24px}
  section.cover h1+p{font-size:30px;line-height:1.55;color:#e5f3f6;margin:0 0 68px}
  section.cover em{font-size:21px;font-weight:500;font-style:italic;color:#a8c9d6}
  section.overview td,.overview th{padding:10px 15px}
  section.overview table{font-size:22px}
  section.wider .pair{grid-template-columns:minmax(0,1.35fr) minmax(0,1fr);column-gap:36px}
  section.even .pair{grid-template-columns:minmax(0,1fr) minmax(0,1fr)}
  section.codewide pre{font-size:18px}
  section.onlytable table{margin-top:18px}
  section.onlytable td{padding:12px 16px}
  section.onlytable th{padding:13px 16px}
  section.onlytable table+p{font-size:22px;color:#36546b;margin-top:20px}
---
<!-- _class: cover -->
<!-- _paginate: false -->

###### modified_HDDP　／　MultipleShooting.jl

# MSJLの初期推定をHDDPで更新する

前進区間の推力を共有し、終端目標と計算履歴は補足TOMLに分ける

*2026年12月12日　　Julia 1.12.6　　低推力・二体問題*

---

<!-- _class: onlytable -->

###### 01　入力の分担

# MSJLの設定と初期推定に、補足TOMLを1つ加える

対象のフェーズ番号と終端目標を明示し、選んだ前進区間だけをHDDPで解く。

| 読み込むファイル | 読み込む値 | HDDPでの扱い |
|:--|:--|:--|
| `config001.toml` | 中心天体、座標系、推進系、単位 | フェーズ別の設定を優先 |
| `iniguess001.toml` | 初期状態、時刻、飛行時間、分割点、推力 | 時間を固定して推力を初期化 |
| **hddp001.toml** | 対象番号、重力定数、終端の位置・速度 | 終端制約を6本設定 |
| 同ファイルの `[solver]` | 反復上限、許容誤差、信頼領域 | `solve` の引数に変換 |

初期乗数や静的パラメーターも補足TOMLで指定できる。MSJLのソルバー設定は変更しない。

> 終端目標は選択区間の終了時刻に置く。次フェーズの節点と同じ時刻とは限らない。

<div class="refs">src/util/msjl.jl 59–142行　　data/msjl/config001.toml、iniguess001.toml、hddp001.toml</div>

---

<!-- _class: even compact -->

###### 02　物理量と配列

# 推力の単位と配列の順序を、読み書きの両方でそろえる

スケールを距離 $L$ [km]、時間 $T$ [s]、質量 $M$ [kg] とする。MSJLの推力はN単位で記録される。

<div class="pair">
<div>

## 無次元化

$$
\bar x=\left(\frac{r}{L},\frac{vT}{L},\frac{m}{M}\right),\quad
\Delta\bar t=\frac{t_{\rm fwd}}{nT}
$$

$$
F_{\rm scale}=1000\,\frac{ML}{T^2},\quad
\bar u_k=\frac{F_k}{F_{\rm scale}}
$$

例では $L=10^8$、$T=10^6$、$M=10^3$。<br>
**0.1 N は無次元で 0.001** になる。

</div>
<div>

## 2区間の推力を格納する順序

$$
F=\begin{bmatrix}
x_1&x_2\\ y_1&y_2\\ z_1&z_2
\end{bmatrix}
$$

| 形式 | 先頭からの並び |
|:--|:--|
| 成分順 | $x_1,x_2,y_1,y_2,z_1,z_2$ |
| 列順 | $x_1,y_1,z_1,x_2,y_2,z_2$ |

</div>
</div>

> 列順は `physical_control_layout = "column_major"` で判別する。成分ごとの3行形式にも対応する。

<div class="refs">src/util/msjl.jl 18–49、112–141、145–174行　　MSJL src/util/trjopt_util.jl 12–21、265–291行</div>

---

<!-- _class: even compact -->

###### 03　出力と再計算

# 計算後は、更新した初期推定と診断結果を別々に保存する

新しいフォルダーに2ファイルを書き出す。元の初期推定は上書きしない。

<div class="pair">
<div>

## MSJLで読み込む初期推定

```toml
# result001/iniguess001.toml
[[phase]]
# 前進推力を元の並びで更新
control_fwd = [ ... ]
```

他のフェーズ、後退区間、時刻は保持する。ネイティブ表現がある場合は、スロットルと方向も再計算する。

</div>
<div>

## HDDPで読み込む補足出力

```toml
# result001/hddp-result.toml
[diagnostics]
status = "solved"
accepted_updates = 17
```

最終乗数、全節点の状態と時刻、目的値、終端残差、信頼領域の半径を保存する。

</div>
</div>

> 再計算では元の設定と出力2ファイルを指定する。信頼領域と反復番号は初期化する。

<div class="refs">src/util/msjl.jl 145–221行　　scripts/run-msjl.jl 4–20行　　実際の出力例は sample/ に収録</div>

---

<!-- _class: compact -->

###### 04　数値検証

# 41反復で収束し、終端残差は初回の約1万4千分の1になった

太陽中心の二体問題で、飛行時間3,600秒を等分した。各反復の残差は無次元の最大絶対値で比較する。

<div class="pair">
<div>

![終端残差の履歴。第39反復で許容値を下回り、第41反復で収束](assets/residual.svg)

</div>
<div>

## 同じ初期値からの比較

| 検証項目 | 結果 |
|:--|--:|
| 初回の記録 | $5.64\times10^{-6}$ |
| 収束時 | $3.99\times10^{-10}$ |
| 更新の採用 | 17回 |
| 再読込時の最大推力差（無次元） | $1.36\times10^{-20}$ |

従来のHDDP形式から解いた場合と、状態列・推力列・最終目的値が一致した。

</div>
</div>

> 許容値を下回ったのは39回目。41回目には目的値の予測減少量も停止条件を満たした。

<div class="refs">test/msjl.jl 1–72行　　sample/hddp-result.toml の history.phase_constraint と diagnostics</div>

---

<!-- _class: onlytable -->

###### 05　適用範囲と検証の限界

# 7フェーズの実例では、第4フェーズの前進50区間を検証した

MSJL参照版の読込関数で、推力と分割点を確認した。実例は初期推定の伝播と再読込までを対象にした。

| 確認した内容 | 結果 |
|:--|:--|
| 前進50区間の推力 | すべてゼロ。再読込時の差もゼロ |
| 残り6フェーズと後退区間 | 入出力で値が一致 |
| 元ファイル全体の標準読込 | 対象外の推力が上限を約 $3.56\times10^{-13}$ N 超え、停止 |
| フライバイの相対速度、不等間隔、多天体摂動 | 誤ったモデルで計算しないよう、対象に選ぶとエラー |

未選択の区間だけ直交推力として読み、元の値を照合した。元データの補正や全体最適化は行っていない。

> HDDPは質量流量を平滑化する。MSJLで推力ゼロ時の質量変化とフェーズ間の接続を再確認する。

<div class="refs">MSJL 参照版 f978752　　src/util/control_formulation.jl 21–55行、src/util/trjopt_util.jl 240–412行　　検証条件は README.md に記載</div>
