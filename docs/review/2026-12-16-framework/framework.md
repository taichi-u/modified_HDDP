---
marp: true
size: 16:9
theme: default
math: mathjax
paginate: true
title: HDDPの構成と順逆2相の検証
style: |
  section td mjx-container {font-size:94%!important}
  section p:has(>img) {text-align:center}
  section h6 {margin:0 0 6px!important}
  section h1 {line-height:1.26;margin:0 0 13px!important}
  section h1+p {margin:0 0 13px!important}
  section pre {margin:0 0 14px!important;padding:9px 20px!important;line-height:1.3!important}
  section pre code {line-height:1.3!important}
  section th,section td {padding:6px 14px!important}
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
---

###### 01　／　HDDP　　実装の構成
# 力学・制御表現・最適化を分けて追える構成
組み込み5モデルを `RecursiveHDDP(p)` から実行できるようにした。

| 読み始める場所 | 主な役割 |
| --- | --- |
| `core/` | 問題、相、軌道、設定、制御則、作業領域を定義する |
| `hddp/` | 二次近似、後退・前進計算、相境界、信頼領域を扱う |
| `dynamics/` | 力積と Kepler 伝播、連続推力、Sundman 変換を実装する |
| `controls/` | 直交推力、推力率と方向、角度表現の変換と上限を扱う |
| `diagnostics/` | 返却した軌道の実行可能性、KKT 条件、曲率を調べる |
| `io/` | MSJL の入力、再開用 TOML、制御則、CSV を扱う |

> 既存の単相 API は維持した。射影法と多点シューティングは `comparison/` でのみ使う。

<div class="refs">src/HybridDifferentialDynamicProgramming.jl　・　src/core/problem.jl L91　・　src/hddp/dispatch.jl L52</div>

---

###### 02　／　後退計算から前進計算へ
# 静的変数の感度を制御則に残す
第1部の式 (34)、(48)、(52) に合わせ、各相の基準軌道と10個の係数を保存する。

$$
\begin{aligned}
\delta w_+ &= A_w+B_w\delta x_-+C_w\delta w_-+D_w\delta\lambda_-\\
\delta\lambda_+ &= A_\lambda + C_\lambda\delta w_+\\
\delta u_k &= \alpha_k+\beta_k\delta x_k+C_k\delta w_++\gamma_k\delta\lambda_+
\end{aligned}
$$

| 前進計算の順序 | 保存先 | 各列が表す変化 |
| --- | --- | --- |
| 1　静的変数 | `policy.static` | 定数項、前相の出口状態・静的変数・乗数 |
| 2　乗数 | `policy.multiplier` | 定数項、当該相の静的変数 |
| 3　制御 | `policy.dynamic` | 定数項、入口状態・静的変数・乗数 |

> 第2相では静的変数が9個。制御に対する感度 C の保存形状は 4 × 9 × 2 区間となる。

<div class="refs">src/hddp/backward_sweep.jl L41–70　・　src/hddp/forward_sweep.jl L1–29　・　src/core/policy.jl L1–31</div>

---

###### 03　／　MSJL の順逆2相
# 両端から伝播し、同じ接続状態を求める
出発・到着時刻と両端の位置・速度は既知。逆弧も内部の飛行時間は正の値で扱う。

![w:1060](assets/link.svg)

> 各相の状態7成分と接続時刻1成分で、合計15本の等式を課す。逆弧の入力は `tof_back < 0` とする。

<div class="refs">src/io/msjl_phases.jl L53–106, L115–157　・　examples/missions/case001/hddp001.toml</div>

---

###### 04　／　既知解の復元　　固定した推力
# 時刻順に戻した4区間の推力を検算する
太陽二体、慣性系で区間一定。上限 0.5 N、比推力 2,000 s。推力率がゼロなら質量は減らない。

![w:995](assets/thrust.svg)

> この例では全区間で方向ベクトルが単位長。推力積から予測した消費量と伝播値の差は 1.63 × 10⁻¹³ kg。

<div class="refs">src/io/msjl_result.jl L4–45, L56–72　・　results/result/thrust.csv　・　時刻表示は分単位に丸めた。</div>

---

###### 05　／　既知解の復元　　自由な質量と飛行時間
# 質量と飛行時間をずらした初期値から一次収束
出発質量と第1相の飛行時間に目標を設定した。推力は固定し、燃料費用はゼロとした。

$$
J=\left(\frac{m_0-1000\,\mathrm{kg}}{1000\,\mathrm{kg}}\right)^2+
  \left(\frac{T_1-3600\,\mathrm{s}}{10^6\,\mathrm{s}}\right)^2
$$

| 量 | 初期推定 | 返却点 |
| --- | ---: | ---: |
| 出発質量／終端質量（kg） | 999.98 ／ 999.934302 | 1,000.00 ／ 999.904302 |
| 順弧／逆弧の時間（s） | 3,580 ／ 3,590 | 3,600 ／ 3,600 |
| 主制約違反の最大値（無次元） | 4.96 × 10⁻⁵ | 1.31 × 10⁻¹¹ |
| KKT 残差（無次元） | 4.96 × 10⁻⁵ | 3.95 × 10⁻¹¹ |

> 10回の判定で1回採択。一次条件を満たし、二次条件は未確認。再開後の状態差は全節点でゼロ。

<div class="refs">src/io/msjl_phases.jl L159–185　・　results/result/convergence.csv　・　results/result/hddp-result.toml</div>

---

###### 06　／　物理単位での独立検算
# 接続点での順弧と逆弧の位置差は 3.93 mm
CSV の推力で全区間を順方向に RK4 積分し、接続点の両側を含む全節点と比較した。

$$
\dot{\mathbf r}=\mathbf v,\quad
\dot{\mathbf v}=-\frac{\mu\mathbf r}{\|\mathbf r\|^3}+\frac{\mathbf F}{1000\,m},
\quad \dot m=-\frac{\|\mathbf F\|}{g_0 I_{\rm sp}}
$$

| 比較した量 | 位置（km） | 速度（km/s） | 質量（kg） |
| --- | ---: | ---: | ---: |
| 接続時の2状態の差 | 3.9261 × 10⁻⁶ | 1.4142 × 10⁻¹² | 2.274 × 10⁻¹³ |
| 独立 RK4 との差の最大値 | 3.9259 × 10⁻⁶ | 1.4147 × 10⁻¹² | 7.503 × 10⁻¹² |

各区間を240等分した。上の質量式は、方向が単位長のこの例に適用する。

> 共有変数 y に対する各相の x 座標のずれは約 1.31 m。両相の状態同士の差とは別に確認する。

<div class="refs">examples/missions/verify.jl L12–36　・　examples/missions/rk4.jl　・　results/verification.toml</div>

---

###### 07　／　目的関数を変えたときの限界
# 固定推力で燃料費用を課した試行は未収束
両端の位置・速度を固定したまま、質量・時間の目標項を外し、変数と制約の尺度も変えた。

$$
J=0.05\sum_{i=1}^{2}(m_{i,\mathrm{early}}-m_{i,\mathrm{late}})
$$

| 検査 | 復元例 | 燃料費用の試行 |
| --- | ---: | ---: |
| 位置の基準量（km） | 10⁸ | 10⁴ |
| 速度の基準量（km/s） | 100 | 0.001 |
| 判定回数／採択回数 | 10 ／ 1 | 100 ／ 76 |
| 接続ヤコビアンの条件数 | 3.61 × 10⁵ | 5.10 × 10³ |
| 終了状態 | 一次収束 | 反復上限、主制約違反 0.1705 |

> 初期点の接続ヤコビアンは15行11列で階数11。両例とも線形化した等式の零空間はゼロ次元。

<div class="refs">examples/missions/link_rank.jl　・　results/rank.csv　・　results/fuel/hddp-result.toml　・　未収束時の KKT 残差 3.16 × 10⁸</div>

---

###### 08　／　メモリの実測
# 1万区間で二階微分の保持量を58%削減
力学が依存する状態7成分と制御4成分を微分し、乗数6成分の恒等写像はヤコビアンで渡す。

![w:1010](assets/memory.svg)

> 1判定の中央値は保存 0.730 秒、再計算 1.185 秒。既定は保存とし、メモリを優先するときは再計算を選べる。

<div class="refs">src/hddp/expansion.jl L28–50, L75–105　・　src/core/workspace.jl L1–60　・　results/memory.csv</div>

---

###### 09　／　数値回帰
# 保存済みの多周回4例で状態履歴が一致
離散力積モデルの制御と乗数を読み直し、各例で後退計算と一次条件の検査を1回行った。

| ケース | 区間数 | 終端質量（kg） | 主制約違反 | KKT 残差 |
| --- | ---: | ---: | ---: | ---: |
| 1 | 40 | 655.901203 | 2.49 × 10⁻¹¹ | 2.49 × 10⁻¹¹ |
| 2 | 80 | 656.095699 | 9.90 × 10⁻¹¹ | 1.83 × 10⁻⁹ |
| 3 | 160 | 654.559866 | 7.27 × 10⁻¹¹ | 9.45 × 10⁻¹⁰ |
| 4 | 300 | 651.491223 | 9.04 × 10⁻¹¹ | 1.02 × 10⁻⁸ |

4例とも更新なしで一次条件を満たした。初期推定からの直接収束はこの試験では扱っていない。

全体試験は2,651件、数値検算は28件すべて合格。燃料費用の例では未収束の記録も確認した。

> 別の348.79日例は比較用の既存解を再伝播した。接続位置差は9.64 mm。最適化とKKT評価は行っていない。

<div class="refs">examples/missions/verify.jl　・　results/verification.toml　・　比較用の元データは 2026-12-12-phases と 2026-12-15-four-control</div>
