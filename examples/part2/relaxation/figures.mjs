// Plot solver outputs directly, including zero commands / 出力値から惰行区間も含めて描画。
import { read, save, axes, text, path, dot, scale, thrustChart, dark, blue, orange, green } from '../plot.mjs';

const [source, dest] = process.argv.slice(2);
if (!dest) throw Error('node figures.mjs <results> <assets>');
const mars = read(source, 'mars-free');
save(dest, 'mars', '地球・火星、全40区間可変。等価推力の大きさと各成分。灰色は推力ゼロの区間。',
     407, thrustChart(mars));

// Multi-revolution and MSJL histories / 多周回は日、MSJL は分と mN に換算する。
for (const [tag, title] of [['rev1-recheck','多周回ケース1、緩和解'], ['msjl3-original','MSJL 3変数、仕上げ後'],
                            ['msjl4-baseline','MSJL 4変数、元の設定']]) {
  const rev = tag === 'rev1-recheck';
  const divisor = rev ? 86400 : 60;
  const series = read(source, tag + '-thrust').map(row => ({
    ...row, start: row.start_s / divisor, end: row.end_s / divisor,
  }));
  const options = rev ? { top: .2, ticks: [0,200,400,600,800,1000,1165.65] } :
    { top: 25, ticks: [0,10,20,30,40,50,60], unit: 'mN', factor: 1000, xlabel: '経過時間（分）' };
  save(dest, tag, title + 'の推力の大きさと各成分。', 407, thrustChart(series, options));
}

const msjl = read(source, 'msjl').filter(r => r.inputs === 3).sort((a,b) => a.dm_eps - b.dm_eps);
let fig = '';
for (const panel of [0, 1]) {
  const x0 = 69 + 555 * panel;
  const x = scale(-8, -5, x0, x0 + 435);
  const y = scale(0, 60, 290, 65);
  fig += text(x0, 27, panel ? '平滑化による余分な消費量（g）' : '収束判定の回数', 'start', dark, 22, 700);
  fig += axes(x, y, [-8,-7,-6,-5], [0,15,30,45,60], undefined, false);
  ['10⁻⁸','10⁻⁷','10⁻⁶','10⁻⁵'].forEach((s, i) => {
    fig += text(x(i-8), 317, s);
  });
  fig += text(x(-6.5), 350, 'dm_eps');
  for (const [j, col] of [blue, orange].entries()) {
    const rows = msjl.filter(r => r.relaxed === String(Boolean(j)));
    if (rows.length !== 4 || rows.some(r => !['optimal', 'first_order_converged', 'solved'].includes(r.status))) throw Error('unexpected MSJL series');
    const pts = rows.map(r => [x(Math.log10(r.dm_eps)), y(panel ? r.excess_g : r.checks)]);
    fig += path(pts, col, 3, j === 1);
    for (const [a,b] of pts) fig += dot(a, b, col, j);
    const label = panel ? rows[2].excess_g.toFixed(1) + ' g' : rows[2].checks + '回';
    if (!panel || j) fig += text(pts[2][0] + 8, pts[2][1] - 14, label, 'start', col, 19, 700);
  }
}
fig += dot(324,20,blue) + text(337,27,'基準','start',blue,20,700);
fig += dot(421,20,orange,1) + text(434,27,'緩和','start',orange,20,700);
save(dest, 'msjl', 'MSJLの3変数推力。判定回数とリークによる余分な消費量を同じ初期推定で比較。', 363, fig);

const slopes = read(source, 'coasts').filter(r => r.kind === 'coast');
if (!slopes.length || slopes.some(r => Math.abs(r.min_slope - r.coast_fd) >= 1e-7)) throw Error('coast mismatch');
const x = scale(1,40,85,1075), y = scale(0,9,272,50);
fig = axes(x,y,[1,5,10,15,20,25,30,35,40],[0,2,4,6,8,9],['0','2','4','6','8','']);
fig += text(85,25,'ラグランジアンの片側微分の最小値（×10⁻³）','start',dark,21,700);
for (const row of slopes) {
  const pt = [x(row.k), y(row.min_slope * 1000)];
  fig += path([[pt[0],y(0)],pt],green,4) + dot(...pt,green);
}
const min = slopes.reduce((a,b) => a.min_slope < b.min_slope ? a : b);
fig += text(x(min.k), y(2.6), '最小 ' + (min.min_slope * 1000).toFixed(3), 'middle',green,21,700);
fig += path([[x(min.k), y(2.2)],[x(min.k), y(min.min_slope*1000)-12]], green, 1.8, true);
fig += text(580,333,'区間番号（推力ゼロの区間のみ表示）');
save(dest, 'coasts', '全方向について最小化した推力率の片側微分。ゼロ以上なら一次の降下方向はない。', 345, fig);
