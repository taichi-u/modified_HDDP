# Lantoine & Russell の式と Julia 実装

[検証結果・条件と限界](README.md) ・ [検索用 CSV](equations.csv) ・ [スライド](audit.pdf)

添付の採択稿の PDF 通しページと、行末に番号がある式を使用。Part 1 の 63 番号を枝番込みで 103 行、Part 2 の 24 番号を 28 行に分けた。式ごとのリンクは処理の入口または該当演算。テストは最も近い検査単位を示す。複数の式を同じ行列演算や試験で検証するので、131 個の独立した単体テストを意味しない。

| 区分 | 確認した範囲 |
|---|---|
| 直接 | 該当する式を実装し、係数・出力・対象の性質の少なくとも一つを検査した |
| 等価 | 行列による一括代入、変数変換、自動微分などで同じ演算を行う |
| 間接 | 機能を含む計算経路を試験した。個別の恒等式・全枝の独立検証は残る |
| 選択 | オプションを有効にして式の動作を検査した |
| 差異 | 数値保護、適用範囲、モデルの換算などに相違または仮定がある |
| 部分 | 境界関数と25相の時刻・質量を検査。全軌道の最適化は未検証 |

数値例欄の「LQ」は Part 2 §4。「2相解析」「循環」「順逆接続」等は独自の検算。「周回」は伝播の試験に合格しても最適化は未収束。論文の計算時間や各実験の再現性は[別表](README.md#cases)で扱う。

番号外の重要箇所は [Part 1 p.33 脚注 f](../../../src/recursive/cycle.jl#L30) と[循環試験](../../../test/recursive.jl#L71)、[§5.4.3](../../../src/recursive/solve.jl#L184) と[収束試験](../../../test/paper_audit.jl#L59)、[Part 2 §3.4](../../../src/recursive/variants.jl#L26) と[フィルタ試験](../../../test/paper_audit.jl#L105)。

## Part 1

| 式 | 頁 | 区分 | 式の役割・差異 | 実装 | テスト | 例 |
|---|---:|---|---|---|---|---|
| (1) | 6 | 直接 | 全相の区間費用と境界費用を合計する | [solve.jl L51](../../../src/recursive/solve.jl#L51) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (2) | 6 | 直接 | 入口状態を Γ(w) で生成する | [solve.jl L17](../../../src/recursive/solve.jl#L17) | [recursive_pair.jl L33](../../../test/recursive_pair.jl#L33) | [順逆接続](../../../test/recursive_pair.jl#L10) |
| (3) | 6 | 直接 | 離散写像 F で次の節点を求める | [solve.jl L29](../../../src/recursive/solve.jl#L29) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (4) | 6 | 直接 | 区間不等式 g とそのヤコビアンを評価する | [expansion.jl L77](../../../src/recursive/expansion.jl#L77) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (5) | 6 | 直接 | 境界等式と最終相から初相への実残差 | [solve.jl L64](../../../src/recursive/solve.jl#L64) | [recursive.jl L71](../../../test/recursive.jl#L71) | [循環](results/cycle-paper.csv) |
| (6) | 6 | 直接 | 制御・静的変数の上下限と初期値 | [problem.jl L57](../../../src/recursive/problem.jl#L57) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [時間上限](../../../test/recursive_time.jl#L29) |
| (7) | 7 | 直接 | 二体運動を区間積分して離散写像を作る | [twobody.jl L31](../../../src/recursive/twobody.jl#L31) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [順逆積分](../../../test/recursive_time.jl#L1) |
| (8) | 9 | 間接 | 残り費用の局所展開を終端から初期化 | [minimize.jl L113](../../../src/recursive/minimize.jl#L113) | [recursive.jl L7](../../../test/recursive.jl#L7) | [単相](../../../test/recursive.jl#L7) |
| (9) | 9 | 間接 | 制御を消去し最小化後の局所価値を得る | [minimize.jl L141](../../../src/recursive/minimize.jl#L141) | [recursive.jl L7](../../../test/recursive.jl#L7) | [単相](../../../test/recursive.jl#L7) |
| (10) | 9 | 間接 | 区間を逆順に処理して次の価値を引き継ぐ | [minimize.jl L126](../../../src/recursive/minimize.jl#L126) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (11) | 9 | 間接 | 区間費用と写像を介した次の価値を合成する | [minimize.jl L128](../../../src/recursive/minimize.jl#L128) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (12) | 10 | 間接 | Bellman 最小化を局所二次問題として計算 | [minimize.jl L129](../../../src/recursive/minimize.jl#L129) | [recursive.jl L34](../../../test/recursive.jl#L34) | [3相](../../../test/recursive.jl#L27) |
| (13) | 16 | 直接 | 境界に λᵀψ と σ‖ψ‖² を加える | [expansion.jl L83](../../../src/recursive/expansion.jl#L83) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (14) | 16 | 等価 | 乗数の最大化と静的変数・制御の最小化を組み合わせる | [minimize.jl L150](../../../src/recursive/minimize.jl#L150) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (15) | 17 | 直接 | 基準点からの状態・制御・静的変数・乗数の増分を使う | [solve.jl L8](../../../src/recursive/solve.jl#L8) | [recursive.jl L99](../../../test/recursive.jl#L99) | [循環](results/cycle-paper.csv) |
| (16) | 18 | 等価 | 局所変数 x, w, λ, u を配置。coupled のみ w₁ を追加 | [expansion.jl L59](../../../src/recursive/expansion.jl#L59) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (17) | 18 | 直接 | 区間費用の勾配・ヘッセ行列を自動微分する | [expansion.jl L80](../../../src/recursive/expansion.jl#L80) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (18) | 18 | 等価 | 次の価値を定数・勾配・ヘッセ行列で保持する | [expansion.jl L3](../../../src/recursive/expansion.jl#L3) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (19) | 18 | 直接 | F の一次・二次微分を求める | [expansion.jl L54](../../../src/recursive/expansion.jl#L54) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [順逆積分](../../../test/recursive_time.jl#L1) |
| (20) | 19 | 等価 | 非線形部分と恒等写像から拡大遷移を構成する | [expansion.jl L72](../../../src/recursive/expansion.jl#L72) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [順逆積分](../../../test/recursive_time.jl#L1) |
| (21a) | 19 | 直接 | 二体運動の変分方程式 ・ 一次 Φ | [TwoBodyPropagator.jl L165](../../../src/dynamics/TwoBodyPropagator.jl#L165) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [順逆積分](../../../test/recursive_time.jl#L1) |
| (21b) | 19 | 直接 | 二体運動の変分方程式 ・ 二次 Ψ | [TwoBodyPropagator.jl L166](../../../src/dynamics/TwoBodyPropagator.jl#L166) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [順逆積分](../../../test/recursive_time.jl#L1) |
| (22a) | 20 | 等価 | 一次項と曲率項を含めて次の価値を現在の変数へ戻す ・ 勾配 | [expansion.jl L34](../../../src/recursive/expansion.jl#L34) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (22b) | 20 | 等価 | 一次項と曲率項を含めて次の価値を現在の変数へ戻す ・ ヘッセ行列と遷移曲率 | [expansion.jl L30](../../../src/recursive/expansion.jl#L30) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (23) | 20 | 間接 | 乗数を恒等写像で渡し λ, λλ の項を維持する | [expansion.jl L75](../../../src/recursive/expansion.jl#L75) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (24) | 20 | 間接 | λ との交差項は拡大写像のヤコビアンで伝播する | [expansion.jl L34](../../../src/recursive/expansion.jl#L34) | [recursive.jl L99](../../../test/recursive.jl#L99) | [循環](results/cycle-paper.csv) |
| (25) | 21 | 等価 | 前相出口と次相入口を含む境界の二次形式を作る | [expansion.jl L106](../../../src/recursive/expansion.jl#L106) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (26a) | 22 | 間接 | 境界の偏微分を合成 ・ x₊ 行 | [expansion.jl L128](../../../src/recursive/expansion.jl#L128) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (26b) | 22 | 間接 | 境界の偏微分を合成 ・ w₊ 行 | [expansion.jl L128](../../../src/recursive/expansion.jl#L128) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (26c) | 22 | 間接 | 境界の偏微分を合成 ・ λ₊ 行 | [expansion.jl L128](../../../src/recursive/expansion.jl#L128) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (26d) | 22 | 間接 | 境界の偏微分を合成 ・ x₋ 行 | [expansion.jl L128](../../../src/recursive/expansion.jl#L128) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (26e) | 22 | 間接 | 境界の偏微分を合成 ・ w₋ 行 | [expansion.jl L128](../../../src/recursive/expansion.jl#L128) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (26f) | 22 | 間接 | 境界の偏微分を合成 ・ λ₋ 行 | [expansion.jl L128](../../../src/recursive/expansion.jl#L128) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (27) | 22 | 直接 | Γ(w) を二次まで微分する | [expansion.jl L114](../../../src/recursive/expansion.jl#L114) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (28) | 22 | 等価 | 次相の入口状態を消去した二次形式に変換する | [minimize.jl L150](../../../src/recursive/minimize.jl#L150) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (29a) | 23 | 等価 | Γ 代入後の偏微分 ・ w₊ | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (29b) | 23 | 等価 | Γ 代入後の偏微分 ・ w₊w₊ と Γww | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (29c) | 23 | 間接 | Γ 代入後の偏微分 ・ w₊λ₊ | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (29d) | 23 | 等価 | Γ 代入後の偏微分 ・ w₊x₋ | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (29e) | 23 | 等価 | Γ 代入後の偏微分 ・ w₊w₋ | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (29f) | 23 | 等価 | Γ 代入後の偏微分 ・ w₊λ₋ | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [recursive.jl L138](../../../test/recursive.jl#L138) | [非線形境界](../../../test/recursive.jl#L138) |
| (30) | 23 | 等価 | 非正則化の自由ステップは正定値・半径内の場合 | [trustregion_quadprog.jl L49](../../../src/trustregion_quadprog.jl#L49) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (31) | 24 | 直接 | 対角スケール S で変数を変換し半径 Δ を課す | [minimize.jl L68](../../../src/recursive/minimize.jl#L68) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (32) | 24 | 等価 | シフトした系を解く。簡単な場合は Cholesky | [trustregion_quadprog.jl L29](../../../src/trustregion_quadprog.jl#L29) | [regressions.jl L98](../../../test/regressions.jl#L98) | [半径試験](../../../test/regressions.jl#L98) |
| (33) | 25 | 等価 | シフト後の行列を使い全感度を計算 | [minimize.jl L76](../../../src/recursive/minimize.jl#L76) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (34) | 25 | 直接 | α, β, C, γ の4項を適用する | [problem.jl L144](../../../src/recursive/problem.jl#L144) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (35) | 25 | 直接 | A, B, C, D の区分 | [minimize.jl L132](../../../src/recursive/minimize.jl#L132) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (36) | 25 | 等価 | スケーリング後の固有分解。正定値では別経路 | [trustregion_quadprog.jl L76](../../../src/trustregion_quadprog.jl#L76) | [regressions.jl L98](../../../test/regressions.jl#L98) | [半径試験](../../../test/regressions.jl#L98) |
| (37) | 25 | 等価 | 半径に応じた対角シフト | [trustregion_quadprog.jl L79](../../../src/trustregion_quadprog.jl#L79) | [regressions.jl L98](../../../test/regressions.jl#L98) | [半径試験](../../../test/regressions.jl#L98) |
| (38) | 25 | 等価 | 固有基底での逆演算。制約時は零空間に制限 | [minimize.jl L34](../../../src/recursive/minimize.jl#L34) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (39) | 26 | 差異 | 切り捨て逆行列を感度に適用。自由ステップは TR 解を保持 | [minimize.jl L38](../../../src/recursive/minimize.jl#L38) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (40) | 27 | 直接 | 線形化不等式と上下限を同じ行形式にそろえる | [minimize.jl L7](../../../src/recursive/minimize.jl#L7) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (41) | 27 | 等価 | 有効制約に対して区間乗数 ν を導入する | [minimize.jl L17](../../../src/recursive/minimize.jl#L17) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (42) | 27 | 等価 | 有効行の KKT 系を零空間で解く。従属行では停止 | [minimize.jl L20](../../../src/recursive/minimize.jl#L20) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (43) | 28 | 等価 | 接空間成分と法線成分を足して制御則を決める | [minimize.jl L28](../../../src/recursive/minimize.jl#L28) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (44) | 28 | 間接 | 区間乗数の定数と感度を計算。診断用に定数だけ保持 | [minimize.jl L30](../../../src/recursive/minimize.jl#L30) | [paper_audit.jl L59](../../../test/paper_audit.jl#L59) | [乗数符号](../../../test/paper_audit.jl#L59) |
| (45) | 28 | 等価 | 接線・法線への分解を擬似逆行列で計算 | [minimize.jl L24](../../../src/recursive/minimize.jl#L24) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (46) | 29 | 間接 | 法線補正の長さを Δ で制限 | [minimize.jl L27](../../../src/recursive/minimize.jl#L27) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (47a) | 30 | 等価 | 制御則を代入 ・ ER | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47b) | 30 | 等価 | 制御則を代入 ・ x | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47c) | 30 | 等価 | 制御則を代入 ・ xx | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47d) | 30 | 等価 | 制御則を代入 ・ xw | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47e) | 30 | 等価 | 制御則を代入 ・ xλ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47f) | 30 | 等価 | 制御則を代入 ・ w | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47g) | 30 | 等価 | 制御則を代入 ・ ww | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47h) | 30 | 等価 | 制御則を代入 ・ wλ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47i) | 30 | 等価 | 制御則を代入 ・ λ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (47j) | 30 | 等価 | 制御則を代入 ・ λλ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (48) | 31 | 直接 | 乗数の更新則を静的増分から評価する | [solve.jl L13](../../../src/recursive/solve.jl#L13) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (49) | 31 | 等価 | 符号を反転し Aλ, Cλ を求める | [minimize.jl L151](../../../src/recursive/minimize.jl#L151) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (50) | 32 | 等価 | 乗数消去後の二次形式を静的最小化に渡す | [minimize.jl L156](../../../src/recursive/minimize.jl#L156) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (51a) | 32 | 等価 | 乗数則を代入 ・ ER | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (51b) | 32 | 等価 | 乗数則を代入 ・ w₊ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (51c) | 32 | 等価 | 乗数則を代入 ・ w₊w₊ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (51d) | 32 | 等価 | 乗数則を代入 ・ w₊x₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (51e) | 32 | 等価 | 乗数則を代入 ・ w₊w₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (51f) | 32 | 等価 | 乗数則を代入 ・ w₊λ₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (52) | 32 | 直接 | 前相の出口変動から次相の静的増分を決める | [solve.jl L9](../../../src/recursive/solve.jl#L9) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (53) | 33 | 直接 | 静的変数の係数 Aw, Bw, Cw, Dw を分割 | [minimize.jl L178](../../../src/recursive/minimize.jl#L178) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (54a) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ ER | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54b) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ x₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54c) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ x₋x₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54d) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ x₋w₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54e) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ x₋λ₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54f) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ w₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54g) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ w₋w₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54h) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ w₋λ₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54i) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ λ₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (54j) | 33 | 等価 | 静的変数を消去し前相へ伝播 ・ λ₋λ₋ | [expansion.jl L37](../../../src/recursive/expansion.jl#L37) | [paper_audit.jl L194](../../../test/paper_audit.jl#L194) | [二次式](../../../test/paper_audit.jl#L194) |
| (55) | 34 | 差異 | 拡張目的の実変化と予測変化の比。丸め相殺を別扱い | [solve.jl L102](../../../src/recursive/solve.jl#L102) | [recursive.jl L71](../../../test/recursive.jl#L71) | [循環](results/cycle-paper.csv) |
| (56) | 34 | 直接 | 比率の内帯で拡大、外帯で維持、それ以外で縮小する | [acceptance.jl L78](../../../src/acceptance.jl#L78) | [acceptance.jl L7](../../../test/acceptance.jl#L7) | [採択3規則](../2026-12-15-acceptance/README.md) |
| (57) | 35 | 直接 | 採択時に実行可能性が悪化した場合だけ σ を引き上げる | [solve.jl L90](../../../src/recursive/solve.jl#L90) | [recursive.jl L163](../../../test/recursive.jl#L163) | [罰則試験](../../../test/recursive.jl#L170) |
| (58a) | 35 | 直接 | 採択判定前の値 ・ h = J / M | [solve.jl L75](../../../src/recursive/solve.jl#L75) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (58b) | 35 | 直接 | 採択判定前の値 ・ f = ‖ψ‖₂ / M | [solve.jl L73](../../../src/recursive/solve.jl#L73) | [recursive.jl L34](../../../test/recursive.jl#L34) | [3相](../../../test/recursive.jl#L27) |
| (59) | 38 | 直接 | 終端随伴。恒等制約なら λ + 2σψ | [expansion.jl L90](../../../src/recursive/expansion.jl#L90) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (60) | 38 | 直接 | ψ = 0 の恒等制約で λ に一致 | [expansion.jl L90](../../../src/recursive/expansion.jl#L90) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (61) | 38 | 等価 | Hamiltonian の微分を価値合成で評価。H の独立 API はない | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (62) | 38 | 等価 | Φ の x, u 列を抽出。恒等行を直接配置 | [expansion.jl L74](../../../src/recursive/expansion.jl#L74) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (63a) | 39 | 等価 | Hamiltonian と価値曲率から得る微分 ・ Qx | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (63b) | 39 | 等価 | Hamiltonian と価値曲率から得る微分 ・ Qu | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (63c) | 39 | 等価 | Hamiltonian と価値曲率から得る微分 ・ Qxx | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (63d) | 39 | 等価 | Hamiltonian と価値曲率から得る微分 ・ Quu | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |
| (63e) | 39 | 等価 | Hamiltonian と価値曲率から得る微分 ・ Qux | [expansion.jl L26](../../../src/recursive/expansion.jl#L26) | [paper_audit.jl L145](../../../test/paper_audit.jl#L145) | [随伴](../../../test/paper_audit.jl#L145) |

## Part 2

| 式 | 頁 | 区分 | 式の役割・差異 | 実装 | テスト | 例 |
|---|---:|---|---|---|---|---|
| (1) | 3 | 直接 | 全相の区間費用と境界費用を合計する | [solve.jl L51](../../../src/recursive/solve.jl#L51) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (2) | 3 | 直接 | 入口状態を Γ(w) で生成する | [solve.jl L17](../../../src/recursive/solve.jl#L17) | [recursive_pair.jl L33](../../../test/recursive_pair.jl#L33) | [順逆接続](../../../test/recursive_pair.jl#L10) |
| (3) | 3 | 直接 | 離散写像 F で次の節点を求める | [solve.jl L29](../../../src/recursive/solve.jl#L29) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (4) | 3 | 直接 | 区間不等式 g とそのヤコビアンを評価する | [expansion.jl L77](../../../src/recursive/expansion.jl#L77) | [recursive.jl L163](../../../test/recursive.jl#L163) | [有効制約](../../../test/recursive.jl#L175) |
| (5) | 3 | 直接 | 境界等式と最終相から初相への実残差 | [solve.jl L64](../../../src/recursive/solve.jl#L64) | [recursive.jl L71](../../../test/recursive.jl#L71) | [循環](results/cycle-paper.csv) |
| (6) | 3 | 直接 | 制御・静的変数の上下限と初期値 | [problem.jl L57](../../../src/recursive/problem.jl#L57) | [recursive_time.jl L1](../../../test/recursive_time.jl#L1) | [時間上限](../../../test/recursive_time.jl#L29) |
| (7a) | 5 | 直接 | 制御則 A, B, C, D | [problem.jl L144](../../../src/recursive/problem.jl#L144) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (7b) | 5 | 直接 | 乗数則 Aλ, Cλ | [solve.jl L13](../../../src/recursive/solve.jl#L13) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (7c) | 5 | 直接 | 静的変数則 Aw, Bw, Cw, Dw | [solve.jl L9](../../../src/recursive/solve.jl#L9) | [phase_laws.jl L38](../../../test/phase_laws.jl#L38) | [2相解析](../../../test/phase_laws.jl#L1) |
| (8) | 6 | 選択 | 前回の状態変化に対して B の寄与を制限 | [variants.jl L15](../../../src/recursive/variants.jl#L15) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ・B 制限](../../../test/paper_audit.jl#L106) |
| (9) | 6 | 選択 | 前進時に ‖δu‖₂ を η₂Δ 以下に制限 | [solve.jl L25](../../../src/recursive/solve.jl#L25) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [1変数・上限](../../../test/paper_audit.jl#L130) |
| (10) | 6 | 等価 | Dδu の信頼領域。S = D⁻¹ を使用 | [minimize.jl L68](../../../src/recursive/minimize.jl#L68) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (11) | 7 | 選択 | 対角曲率から D を更新。ゼロに下限を設定 | [variants.jl L5](../../../src/recursive/variants.jl#L5) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (12) | 9 | 差異 | 勾配方向の境界距離でスケール。内点法全体は未実装 | [variants.jl L7](../../../src/recursive/variants.jl#L7) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (13a) | 9 | 選択 | 費用 h を計算し、外帯でフィルタに使用 | [solve.jl L75](../../../src/recursive/solve.jl#L75) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (13b) | 9 | 選択 | 実行可能性 f を計算し、外帯でフィルタに使用 | [solve.jl L73](../../../src/recursive/solve.jl#L73) | [paper_audit.jl L105](../../../test/paper_audit.jl#L105) | [LQ](results/lq.csv) |
| (14) | 11 | 直接 | 位置・速度の単位時間遷移 | [linear_quadratic.jl L6](../../../examples/part2/linear_quadratic.jl#L6) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (15) | 12 | 直接 | 3成分の制御二乗和 | [linear_quadratic.jl L7](../../../examples/part2/linear_quadratic.jl#L7) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (16) | 12 | 直接 | 6成分の相間連続条件 | [linear_quadratic.jl L9](../../../examples/part2/linear_quadratic.jl#L9) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (17) | 12 | 直接 | 終端位置 (1, −1, 0)。本文に沿って ψ₂ で処理 | [linear_quadratic.jl L11](../../../examples/part2/linear_quadratic.jl#L11) | [paper_audit.jl L10](../../../test/paper_audit.jl#L10) | [LQ](results/lq.csv) |
| (18) | 13 | 直接 | 地球出発の状態 r, v, m を無次元化 | [orbits.jl L11](../../../examples/part2/orbits.jl#L11) | [paper_orbits.jl L5](../../../test/paper_orbits.jl#L5) | [火星・局所](results/mars.csv) |
| (19) | 13 | 直接 | 位置・速度の終端残差6成分 | [orbits.jl L109](../../../examples/part2/orbits.jl#L109) | [paper_orbits.jl L5](../../../test/paper_orbits.jl#L5) | [火星・局所](results/mars.csv) |
| (20) | 13 | 差異 | 始端インパルス、楕円 f,g、指数質量則。制御の換算は仮定 | [orbits.jl L42](../../../examples/part2/orbits.jl#L42) | [paper_orbits.jl L5](../../../test/paper_orbits.jl#L5) | [火星・局所](results/mars.csv) |
| (21) | 18 | 直接 | 長半径と離心率二乗の終端等式 | [orbits.jl L57](../../../examples/part2/orbits.jl#L57) | [paper_orbits.jl L28](../../../test/paper_orbits.jl#L28) | [周回・未収束](results/verification.toml) |
| (22a) | 18 | 直接 | 長半径 a を計算 | [orbits.jl L55](../../../examples/part2/orbits.jl#L55) | [paper_orbits.jl L28](../../../test/paper_orbits.jl#L28) | [周回・未収束](results/verification.toml) |
| (22b) | 18 | 等価 | 離心率ベクトルの内積から e² を計算 | [orbits.jl L56](../../../examples/part2/orbits.jl#L56) | [paper_orbits.jl L28](../../../test/paper_orbits.jl#L28) | [周回・未収束](results/verification.toml) |
| (23) | 23 | 部分 | 入口写像 Γ。25相の時刻と質量で評価 | [orbits.jl L62](../../../examples/part2/orbits.jl#L62) | [paper_orbits.jl L44](../../../test/paper_orbits.jl#L44) | [小惑星・部分](results/gtoc4.csv) |
| (24) | 23 | 部分 | 中間の位置・時刻・質量と最終の位置・速度 | [orbits.jl L67](../../../examples/part2/orbits.jl#L67) | [paper_orbits.jl L44](../../../test/paper_orbits.jl#L44) | [小惑星・部分](results/gtoc4.csv) |
