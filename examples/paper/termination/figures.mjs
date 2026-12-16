// Chart inputs are the numerical results only. No smoothing or interpolation.
// CSV の判定点をそのまま描画する。欠番や不正値は検出して停止する。
import { read, save, text, path, dot, scale, dark, blue, green, orange } from '../plot.mjs';

const [source, dest] = process.argv.slice(2);
const rows = read(source, 'integrator').filter(r => r.check >= 192);
const summary = read(source, 'status').find(r => r.name === 'integrator');
if (rows.length !== 7 || rows.some((r, i) => r.check !== 192 + i || !(r.stationarity > 0) ||
    r.tol_stationarity !== summary.tol_stationarity) || rows.at(-1).stationarity !== summary.stationarity)
  throw Error('Unexpected integrator results');

const x = scale(192, 198, 93, 1015);
const y = scale(-12, 0, 307, 47);
const grid = '#d4e1e5';
const point = r => [x(r.check), y(Math.log10(r.stationarity))];
const sci = n => n.toExponential(2).replace('e-', ' × 10⁻').replace(/\d+$/, d =>
  Array.from(d, c => '⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join(''));
let chart = text(93, 24, '停留性残差　‖∇ℒ‖∞（対数目盛）', 'start', dark, 22, 700);
for (const r of rows) {
  chart += path([[x(r.check), y(-12)], [x(r.check), y(0)]], grid, 1);
  chart += text(x(r.check), 335, r.check, 'middle', dark, 21);
}
for (let e = -12; e <= 0; e += 3) {
  chart += path([[x(192), y(e)], [x(198), y(e)]], grid, 1.5);
  chart += text(x(192) - 12, y(e) + 6, ['10⁻¹²', '10⁻⁹', '10⁻⁶', '10⁻³', '1'][4 + e / 3], 'end', dark, 21);
}
const threshold = y(Math.log10(summary.tol_stationarity));
chart += path([[x(192), threshold], [x(198), threshold]], orange, 2.8, true);
chart += text(107, threshold - 10, '許容値 10⁻⁵', 'start', orange, 22, 700);
chart += path(rows.map(point), blue, 3.5);
for (const r of rows) {
  const [px, py] = point(r);
  const old = r.check === 196, last = r === rows.at(-1);
  chart += dot(px, py, old ? orange : last ? green : blue, old ? 1 : 0);
  if (old) chart += text(px + 11, py - 16, '旧停止点　' + sci(r.stationarity), 'start', orange, 22, 700);
  if (last) chart += text(px - 18, py + 6, '新停止点　' + sci(r.stationarity), 'end', green, 22, 700);
}
chart += text(554, 367, '判定回数', 'middle', dark, 21);
save(dest, 'integrator', '二重積分器での停留性残差。旧停止点の196回目は許容値を超え、198回目には全条件を満たす。', 380, chart);

const extension = read(source, 'extended');
if (extension.length !== 4 || extension.some(r => r.quality !== 'feasible' ||
    r.status !== 'trust_region_failed' || r.final_primal > 1e-10 || r.stationarity <= 1e-7))
  throw Error('Unexpected extended runs');
const sx = scale(-4, 5, 130, 1045);
let comparison = text(130, 25, '残差 ÷ 許容値（対数目盛）', 'start', dark, 22, 700);
comparison += dot(565, 18, green) + text(583, 25, '主制約違反', 'start', green, 21, 700);
comparison += dot(780, 18, orange, 1) + text(798, 25, '停留性残差', 'start', orange, 21, 700);
for (const [i, tick] of ['10⁻⁴', '10⁻³', '10⁻²', '10⁻¹', '1', '10', '10²', '10³', '10⁴', '10⁵'].entries()) {
  const px = sx(i - 4);
  comparison += path([[px, 58], [px, 288]], i === 4 ? dark : grid, i === 4 ? 2.5 : 1, i === 4);
  comparison += text(px, 316, tick, 'middle', dark, 20);
}
comparison += text(sx(0), 49, '許容値', 'middle', dark, 20, 700);
for (const [i, r] of extension.entries()) {
  const py = 84 + 60 * i;
  comparison += text(105, py + 7, '例 ' + r.case_id, 'end', dark, 22, 700);
  comparison += path([[sx(-4), py], [sx(5), py]], grid, 1.3);
  for (const [j, value] of [r.final_primal / 1e-10, r.stationarity / 1e-7].entries()) {
    const px = sx(Math.log10(value)), color = j ? orange : green;
    comparison += dot(px, py, color, j);
    const label = j ? Math.round(value).toLocaleString('en-US') : value.toPrecision(2);
    comparison += text(px + (j ? -15 : 15), py - 6, label, j ? 'end' : 'start', color, 20, 700);
  }
}
comparison += text(sx(-2), 353, '許容内', 'middle', green, 22, 700);
comparison += text(sx(2.5), 353, '許容値を超過', 'middle', orange, 22, 700);
save(dest, 'extended', '片側判定の延長4試行。主制約の違反は許容内、停留性残差は許容値の千倍以上。', 365, comparison);
