// Compare physical force caps using the actual commands / 実推力と終端残差を比較する。
import { read, save, axes, path, text, scale, thrustChart, dark, blue, orange, green } from '../plot.mjs';

const [source, dest] = process.argv.slice(2);
if (!dest) throw Error('node limit_figures.mjs <results> <assets>');
const trials = read(source, 'directions');
const cases = [1, 2, 3, 4];
const x = scale(0.5, 4.5, 100, 1080);
const y = scale(0, 1.5, 285, 67);
let fig = axes(x, y, [.5, 1.5, 2.5, 3.5, 4.5], [0, .3, .6, .9, 1.2, 1.5], undefined, false);
for (const i of cases) fig += text(x(i), 310, i);
fig += text(85, 28, '終端残差 f', 'start', dark, 22, 700);
fig += text(580, 346, '多周回のケース番号');
const labels = ['元の上限', '上限のみ2倍', '上限と単位を2倍', '両方を元に戻す'];
const series = ['original', 'cap_only', 'rescaled', 'restore'];
const colors = [dark, orange, blue, green];
for (const [j, stage] of series.entries()) {
  const color = colors[j];
  const rows = trials.filter(r => r.stage === stage &&
    (stage === 'original' || (stage === 'restore' ? r.from : r.limit) === 2));
  if (rows.length !== 4) throw Error('incomplete direction sweep');
  const labelX = [270, 430, 630, 870][j];
  fig += path([[labelX,21],[labelX+18,21]], color, 12);
  fig += text(labelX+28,28,labels[j],'start',color,20,700);
  for (const row of rows) {
    const at = x(row.case_id) + (j - 1.5)*27;
    fig += path([[at,y(0)],[at,y(row.f)]],color,19);
  }
}
save(dest, 'directions', '多周回で推力上限だけを2倍にした場合と、単位も変えた場合の終端残差。全試行が未収束。', 360, fig);

const checks = read(source, 'mars-check');
for (const r of checks) {
  if (!['optimal', 'first_order_converged', 'solved'].includes(r.status)) continue;
  const rows = read(source, r.tag);
  if (rows.length !== 40 || rows.some(p => p.magnitude_N > r.Tmax_N + 1e-12) ||
      Math.abs(rows.at(-1).mass_end_kg - r.replay_kg) > 1e-8) throw Error('invalid thrust history');
  save(dest, r.tag, '地球・火星の等価推力と成分、上限 ' + r.Tmax_N + ' N、' + r.tag, 407,
       thrustChart(rows, { top: 1 }));
}
