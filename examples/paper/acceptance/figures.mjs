// Read the recorded decisions without changing the trial sequence.
// 反復番号と半径は実測値。解が異なる2本の履歴は分岐点までだけ同じ軌道を共有する。
import { read, save, axes, text, path, dot, scale, dark, blue, green, orange } from '../plot.mjs';
import assert from 'node:assert/strict';

const [src, dest] = process.argv.slice(2);
if (!dest) throw Error('node figures.mjs <results> <assets>');
const rows = read(src, 'iterations').filter(r => r.case_id === 1 && r.coordinates === 'cartesian'
  && r.epsilon_2 === .5 && r.iteration <= 14);
const x = scale(1, 14, 185, 1050);
const y = scale(.85, 1.05, 174, 50);
const radius = scale(0, .1, 351, 215);
const ticks = Array.from({length:14}, (_, i) => i + 1);
let graph = axes(x, y, ticks, [.85,.9,.95,1,1.05], undefined, false)
  + axes(x, radius, ticks, [0,.025,.05,.075,.1])
  + text(14,108,'比 ρ','start',dark,20,700) + text(14,280,'次の半径','start',dark,20,700)
  + text(615,408,'判定番号') + path([[x(4),42],[x(4),351]],green,2,true)
  + text(x(4),26,'4回目に分岐','middle',green,20,700);
for (const [i, [rule, label, color]] of [['symmetric','両側判定',blue],['one_sided','片側判定',orange]].entries()) {
  const s = rows.filter(r => r.rule === rule);
  assert.equal(s.length, ticks.length);
  assert.ok(s.every(r => r.ratio >= .85 && r.ratio <= 1.05 && r.next_radius <= .1));
  const keyX = 735 + i*174;
  graph += path([[keyX,20],[keyX+38,20]],color,3,!!i) + dot(keyX+19,20,color,i);
  graph += text(keyX+47,26,label,'start',color,20,700);
  for (const [axis, key] of [[y,'ratio'], [radius,'next_radius']]) {
    const pts = s.map(r => [x(r.iteration),axis(r[key])]);
    graph += path(pts,color,3,!!i);
    for (const [u,v] of pts) graph += dot(u,v,color,i);
  }
}
save(dest, 'radius', 'ケース1の初めの14回。比が1.0144となる4回目に両規則が同じ点を採択し、次の信頼領域半径が分かれる。',421,graph);

// Same vertical domain and ticks for the KKT residual, all four cases.
// KKT 残差の全点を同じ対数目盛に載せる。各線は最小半径に達した時点で終了。
const extended = read(src,'extended-iterations');
const j = scale(0, 1000, 145, 1050), log = scale(-8,0,333,55);
const levels = [-8,-7,-6,-5,-4,-3,-2,-1,0];
let kkt = axes(j,log,[0,100,200,300,400,500,600,700,800,900,1000],levels,
  ['10⁻⁸','10⁻⁷','10⁻⁶','10⁻⁵','10⁻⁴','10⁻³','10⁻²','10⁻¹','1']);
kkt += text(145,27,'KKT 残差','start',dark,21,700) + text(605,394,'判定番号');
kkt += path([[j(0),log(-7)],[j(1000),log(-7)]],dark,2,true);
kkt += text(j(945),log(-7)-9,'許容値','middle',dark,19,700);
kkt += path([[j(300),log(-8)],[j(300),log(0)]],'#75879b',1.7,true);
kkt += text(j(315),log(-.55),'当初の上限','start','#475b71',19,600);
for (const [index, color] of [blue,orange,green,'#733e88'].entries()) {
  const id = index + 1, u = 578 + 125*index;
  const history = extended.filter(r => r.case_id === id);
  assert.ok(history.length > 300 && history.at(-1).next_radius === 1e-12);
  const points = history.map(r => {
    assert.ok(1e-8 <= r.kkt_residual && r.kkt_residual <= 1);
    return [j(r.iteration),log(Math.log10(r.kkt_residual))];
  });
  const dashed = index === 1 || index === 3;
  kkt += path([[u,20],[u+35,20]],color,3,dashed) + text(u+44,27,'例'+id,'start',color,20,700);
  kkt += path(points,color,2,dashed) + dot(...points.at(-1),color,index);
}
save(dest, 'optimality', '方向3成分、片側判定、外側の幅0.5。全4例がKKT許容値に届く前に最小半径に達した。',408,kkt);
