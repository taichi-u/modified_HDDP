// Run from any directory. Numerical plots read the archived CSVs.
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { read, save, text, path, dark, green, blue, orange, thrustChart } from '../../../examples/paper/plot.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const results = join(here, 'results'), dest = join(here, 'assets');
const commands = read(join(results, 'result'), 'thrust').map(r => ({
  ...r, start: Math.round(r.start_s / 60), end: Math.round(r.end_s / 60),
}));
save(dest, 'thrust', '順逆2相の固定推力履歴。上段は大きさ、下段は慣性系の3成分。', 407,
  thrustChart(commands, { top: .4, ticks: [0,30,60,90,120], xlabel: '出発からの経過時間（分）' }));

function arrow(x1, x2, y, color) {
  const x = x2 - 18 * Math.sign(x2 - x1);
  return path([[x1,y],[x2,y]], color, 5) + path([[x,y-10],[x2,y],[x,y+10]], color, 5);
}
function circle(x, y, color) {
  return '<circle cx="'+x+'" cy="'+y+'" r="10" fill="white" stroke="'+color+'" stroke-width="5"/>';
}
const eq = '#658390', grid = '#c0d2d9';
let links = text(265,35,'第1相　出発点から順伝播','middle',blue,25,700)
          + text(855,35,'第2相　到着点から逆伝播','middle',green,25,700)
          + text(560,84,'共有する接続状態  y','middle',dark,24,700);
links += arrow(90,438,144,blue) + arrow(1030,682,144,green) +
         path([[465,144],[655,144]],eq,3,true);
for (const [x, color] of [[90,blue],[465,blue],[560,dark],[655,green],[1030,green]])
  links += circle(x,144,color);
for (const [x, label, note, color] of [[90,'初期質量','自由',blue],[265,'飛行時間 T₁','自由',blue],
    [560,'位置・速度・質量','両相から y に一致させる',dark],[855,'飛行時間 T₂','自由',green],[1030,'終端質量','自由',green]]) {
  links += text(x,203,label,'middle',color,22,700) + text(x,237,note,'middle',dark,20);
}
links += path([[90,305],[1030,305]],grid,2);
for (const [x, label] of [[90,'出発  t₁'],[560,'接続  t₁ + T₁ = t₂ − T₂'],[1030,'到着  t₂']]) {
  links += path([[x,296],[x,314]],eq,3) + text(x,353,label,'middle',dark,22,600);
}
save(dest, 'link', '順弧の出口と逆弧の出口の両方を同じ接続状態に一致させる。', 380, links);

const trials = read(results,'memory');
const names = ['変更前','保存（既定）','再計算'];
const colors = ['#657b8c',blue,green];
const panels = [[225,370,'区間の二階微分を保持する量（MiB）','d2_bytes',165],
                [712,315,'プロセスの最大 RSS（MiB）','peak_rss_bytes',1600]];
let bars = '';
for (const [left,w,title,key,top] of panels) {
  bars += text(left,38,title,'start',dark,21,700);
  for (const [i,row] of trials.entries()) {
    const n = row[key] / 1048576, width = w * n / top, y = 102 + i * 90;
    if (left === 225) bars += text(20,y+8,names[i],'start',dark,24,600);
    if (width) bars += '<rect x="'+left+'" y="'+(y-17)+'" width="'+width+'" height="34" fill="'+colors[i]+'"/>';
    bars += text(left+width+11,y+8,n.toFixed(1),'start',colors[i],23,700);
  }
  bars += path([[left,59],[left,319]],'#7b94a1',2);
}
bars += text(560,376,'各方式を別の Julia プロセスで測定。最大 RSS は起動・コンパイル・一時配列を含む。','middle',dark,20);
save(dest, 'memory', '1万区間の解析例で測定したテンソルの保持量と最大 RSS',400,bars);
