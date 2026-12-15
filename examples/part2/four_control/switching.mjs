// Audit directions against the physical commands, then plot the first transfer.
// 4例の方向・質量・推力の整合性を確認し、ケース1の切替条件を描く。
import assert from 'node:assert/strict';
import { read, save, axes, text, path, dot, scale, dark, blue, orange, green } from '../plot.mjs';

const [source, dest] = process.argv.slice(2);
if (!dest) throw Error('node switching.mjs <results> <assets>');
const solutions = read(source, 'solutions');
assert.deepEqual(solutions.map(s => s.case_id), [1, 2, 3, 4]);
for (const s of solutions) {
  const forces = read(source, 'case' + s.case_id);
  const rows = read(source, 'case' + s.case_id + '-direction');
  assert.equal(forces.length, s.intervals);
  assert.equal(rows.length, forces.length);
  for (const [index, r] of rows.entries()) {
    const f = forces[index];
    assert.equal(f.k, index + 1);
    assert.equal(r.k, f.k);
    const rho = Math.hypot(r.dR, r.dT, r.dN);
    assert.ok(Math.abs(rho - r.rho) < 1e-14 && rho <= 1 + 1e-14);
    assert.ok(Math.abs(f.magnitude_N - s.Tmax_N * r.throttle * rho) < 1e-14);
    assert.ok(Math.abs(f.mass_in_kg - f.mass_out_kg - r.mass_drop_kg) < 1e-9);
    assert.ok(Math.abs(r.switching - (r.b - r.norm_g)) < 1e-14);
    if (r.throttle === 0) {
      assert.ok(r.kind === 'coast' && r.switching > 0 && r.mass_drop_kg === 0);
    } else {
      assert.ok(r.throttle > 0 && r.throttle <= 1 && r.rho === 1 && r.mass_drop_kg > 0);
      assert.ok(r.throttle === 1 ? r.kind === 'full' && r.switching < 0
        : r.kind === 'interior' && Math.abs(r.switching) < 1e-7);
    }
  }
}

const rows = read(source, 'case1-direction');
const x = scale(1, rows.length, 160, 1070);
const t = scale(0, 1, 138, 40);
const s = scale(-1, 2, 322, 178);
const ticks = [1, 5, 10, 15, 20, 25, 30, 35, 40];
let plot = axes(x, t, ticks, [0, .5, 1], undefined, false);
plot += axes(x, s, ticks, [-1, 0, 1, 2]);
plot += text(17, 93, '推力率 τ', 'start', dark, 21, 700);
plot += text(17, 251, 'S × 10³', 'start', dark, 21, 700);
plot += text(615, 383, '区間番号 k');
plot += path([[x(1), s(0)], [x(rows.length), s(0)]], dark, 1.5);
for (const r of rows) {
  const u = x(r.k), y = t(r.throttle), v = s(1000 * r.switching);
  assert.ok(v >= s(2) && v <= s(-1));
  const [color, symbol] = {coast: [blue, 0], full: [green, 1], interior: [orange, 2]}[r.kind];
  plot += path([[u, s(0)], [u, v]], color, 2);
  plot += dot(u, y, color, symbol) + dot(u, v, color, symbol);
  if (r.kind === 'interior') {
    plot += text(u, r.throttle < .25 ? y-15 : y+27, r.throttle.toFixed(3), 'middle', orange, 18, 700);
  }
}
for (const [i, [name, color]] of [['惰行', blue], ['最大推力', green], ['中間推力', orange]].entries()) {
  const u = 664 + 139 * i;
  plot += dot(u, 13, color, i) + text(u+14, 20, name, 'start', color, 19, 700);
}
save(dest, 'switching', 'ケース1の推力率と離散ラグランジアンの傾き S。中間推力の4区間で傾きはほぼゼロ。', 396, plot);
