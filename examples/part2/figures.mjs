// Regenerate the SVGs from verification CSVs. Node.js, no third-party libraries.
// 数値検証で保存した CSV だけから図を再生成する。
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { join } from 'node:path';
const [source, dest] = process.argv.slice(2);
if (!dest) throw new Error('node figures.mjs <results> <assets>');
mkdirSync(dest, { recursive: true });
function read(name) {
  const [header, ...lines] = readFileSync(join(source, name + '.csv'), 'utf8').trim().split(/\r?\n/);
  const keys = header.split(',');
  return lines.map(line => {
    const values = line.split(',');
    return Object.fromEntries(keys.map((key, i) => [key, Number(values[i])]));
  });
}
const dark = '#18374e', green = '#00796b', blue = '#245fa8', orange = '#b44915';
const colors = [blue, orange, green], grid = '#d4e1e5';
const round = n => Math.round(n * 100) / 100;
const scale = (a,b,c,d) => t => round(c + (d - c) * (t - a) / (b - a));
const text = (x,y,str,anchor='middle',fill=dark,size=19,bold=400) =>
  '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" font-size="'+size+'" fill="'+fill+'" font-weight="'+bold+'">'+str+'</text>';
const path = (points, color, width=3.5, dashed=false) =>
  '<polyline points="'+points.map(p=>p.join(',')).join(' ')+'" fill="none" stroke="'+color+'" stroke-linejoin="round" stroke-width="'+width+'" '+(dashed?'stroke-dasharray="7 5"':'')+'/>';
const dot = (x,y,color,shape=0) => {
  const p = shape === 1 ? '<rect x="-4" y="-4" width="8" height="8"/>' :
    shape === 2 ? '<path d="M0 -5L5 4H-5Z"/>' : '<circle r="4.6"/>';
  return '<g transform="translate('+x+' '+y+')" stroke="'+color+'" stroke-width="2.5" fill="white">'+p+'</g>';
};
function save(name, desc, h, content) {
  if (/NaN|undefined/.test(content)) throw Error('invalid values');
  const svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 '+h+'" width="1120" height="'+h+'" role="img">' +
    '<title>'+desc+'</title><rect width="100%" height="100%" fill="white"/><g font-family="Segoe UI,Yu Gothic,Meiryo,sans-serif">'+content+'</g></svg>\n';
  writeFileSync(join(dest, name+'.svg'), svg);
}
function axes(x,y,xs,ys,labels=ys,xticks=true) {
  let s = '';
  for (const j of xs) {
    s += path([[x(j),y(ys[0])],[x(j),y(ys.at(-1))]],grid,1);
    if (xticks) s += text(x(j),y(ys[0])+25,j);
  }
  ys.forEach((v,i) => {
    s += path([[x(xs[0]),y(v)],[x(xs.at(-1)),y(v)]],v===0?'#93aab5':grid,1.4);
    s += text(x(xs[0])-12,y(v)+6,labels[i],'end');
  });
  return s;
}

const lq = read('lq');
let fig = '';
for (const panel of [0,1]) {
  const x0 = panel*563 + 64, x = scale(1,10,x0,x0+470);
  const ys = panel ? [-1,0,1,2,3,4] : [-.4,-.3,-.2,-.1,0];
  const y = scale(ys[0],ys.at(-1),284,58);
  fig += text(x0,26,panel?'区間末の位置  r':'制御  u','start',dark,22,700);
  fig += axes(x,y,[1,2,3,4,5,6,7,8,9,10],ys) + text(x(5.5),343,'区間 k');
  fig += path([[x(5.5),53],[x(5.5),285]],'#537889',1.6,true);
  ['x','y','z'].forEach((axis,j) => {
    const col = colors[j], key = panel ? 'r'+axis+'_end' : 'u'+axis;
    const d = [-10,-12,-11][j]/285;
    let r = 1, v = 1;
    const analytic = lq.map(({stage:k}) => {
      const u = d*(10-k);
      r += v;
      v += u;
      return [x(k),y(panel?r:u)];
    });
    fig += path(analytic,col,2.8);
    fig += lq.map(row=>dot(x(row.stage),y(row[key]),col,j)).join('');
    fig += dot(x0+250+74*j,20,col,j)+text(x0+264+74*j,26,axis,'start',col,21,700);
  });
}
save('lq','線形二次問題の解析解（線）と HDDP（点）。破線は相境界。',355,fig);

const paper = read('cycle-paper'), coupled = read('cycle-coupled');
const x = scale(1,19,95,1082), y = scale(-16,2,291,39);
fig = axes(x,y,[1,3,5,7,9,11,13,15,17,19],[-16,-12,-8,-4,0,2],['10⁻¹⁶','10⁻¹²','10⁻⁸','10⁻⁴','1','10²']);
fig += text(95,22,'KKT 残差（対数目盛）','start',dark,20,700)+text(x(10),349,'収束判定の回数');
fig += path([[x(1),y(-8)],[x(19),y(-8)]],'#7b4f2e',2,true);
fig += text(x(13),y(-8)+25,'しきい値  10⁻⁸','start','#7b4f2e',19,600);
for (const [i,rows] of [paper,coupled].entries()) {
  const points = rows.map(row=>[x(row.iteration),y(Math.log10(row.kkt_residual))]);
  fig += path(points,colors[i],3);
  fig += points.map(pt=>dot(...pt,colors[i],i)).join('');
}
fig += text(x(10),y(-2),'前回の境界感度を使用   19回','start',blue,23,700);
fig += text(x(2)+14,y(-14)+6,'同じ反復で連成   2回','start',orange,22,700);
save('cycle','循環境界の処理別に対数目盛で示した KKT 残差。',361,fig);

const mars = read('mars');
for (const row of mars) {
  if (Math.abs(Math.hypot(row.Fx_N,row.Fy_N,row.Fz_N) - row.magnitude_N) > 1e-12) throw Error('force mismatch');
}
const days = scale(0,348.79,93,1075);
fig = '';
for (const [i,series] of [['magnitude_N'],['Fx_N','Fy_N','Fz_N']].entries()) {
  const ys = i ? [-.5,-.25,0,.25,.5] : [0,.25,.5];
  const fy = i ? scale(-.5,.5,341,188) : scale(0,.5,129,42);
  fig += text(93,i?166:23,i?'各成分（N）':'推力の大きさ（N）','start',dark,21,700);
  for (const [a,b] of [[6,8],[17,33]]) {
    const left = days(mars[a].start_day), right = days(mars[b-1].end_day);
    fig += '<rect x="'+left+'" width="'+round(right-left)+'" y="'+fy(.5)+'" height="'+(fy(ys[0])-fy(.5))+'" fill="#e5ecef"/>';
  }
  fig += axes(days,fy,[0,50,100,150,200,250,300,348.79],ys,ys,i===1);
  series.forEach((key,j) => {
    const col = i ? colors[j] : dark;
    const steps = mars.flatMap(row=>[[days(row.start_day),fy(row[key])],[days(row.end_day),fy(row[key])]]);
    fig += path(steps,col,3.4);
    if (i) fig += text(320+j*81,166,['Fx','Fy','Fz'][j],'start',col,23,700);
  });
}
fig += text(days(218),88,'惰行を固定（18〜33区間）','middle',dark,19,600);
fig += text(582,397,'出発からの日数');
save('mars','地球・火星の局所検証。等価推力の大きさと慣性系の各成分。灰色は固定惰行。',407,fig);
