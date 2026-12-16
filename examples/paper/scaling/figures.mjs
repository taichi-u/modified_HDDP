// Recreate the figures from saved CSVs. No transforms of the force commands.
import { read, save, axes, text, scale, path, dot, dark, blue, green, orange } from '../plot.mjs';
const [source, dest] = process.argv.slice(2);
const mode = process.argv[4];
if (!dest || (mode && mode !== '--thrust-only')) throw Error('node figures.mjs <results> <assets> [--thrust-only]');
if (mode !== '--thrust-only') {
  const modes = ['paper', 'relative', 'split'];
  const labels = ['元の2条件', '長半径のみ正規化', '符号付き3条件'];
  const colors = [orange, blue, green];
  const jac = read(source, 'jacobian');
  const x = scale(-8, -1, 108, 860), y = scale(0, 9, 285, 49);
  const xs = [-8,-7,-6,-5,-4,-3,-2,-1];
  const superscript = n => [...String(n)].map(c => '⁰¹²³⁴⁵⁶⁷⁸'[Number(c)]).join('');
  let graph = axes(x, y, xs, [0,2,4,6,8,9], ['1','10²','10⁴','10⁶','10⁸','10⁹'], false);
  graph += text(88,25,'終端ヤコビアンの条件数 κ₂','start',dark,21,700);
  for (const n of xs) graph += text(x(n),312,'10⁻' + superscript(-n));
  graph += text(480,348,'離心率 e');
  for (const [i, mode] of modes.entries()) {
    const pts = jac.filter(r => r.mode === mode && r.eccentricity > 0)
                   .map(r => [x(Math.log10(r.eccentricity)),y(Math.log10(r.condition))]);
    const color = colors[i];
    graph += path(pts,color,3,i===1);
    for (const [u,v] of pts) graph += dot(u,v,color,i);
    const [,v] = pts.at(-1);
    const labelY = [200,240,280][i];
    graph += path([[870,v],[895,labelY]],color,1.7);
    graph += text(905,labelY+6,labels[i],'start',color,20,700);
  }
  save(dest,'conditioning','固定長半径の楕円近点で比較した終端ヤコビアンの条件数。横軸と縦軸は対数目盛。',360,graph);
}

// Time histories. Fz is much smaller than Fx,Fy and has its own scale.
const stepDays = [200,400,800,1500];
const zLimits = [2.5,2,1,.25];
for (const s of read(source, 'solutions')) {
  const i = s.case_id;
  const rows = read(source,'case'+i);
  if (rows.length !== s.intervals || rows.at(-1).end_day !== s.days) throw Error('wrong duration');
  const ticks = [0,1,2,3,4,5].map(k => k*stepDays[i-1]).concat(s.days);
  const fx = scale(0,s.days,172,1058);
  // Keep the reference range unless the new solution needs a wider axis.
  const zPeak = rows.reduce((peak, r) => Math.max(peak, Math.abs(r.Fz_N)*1e6), 0);
  const zMax = zPeak <= zLimits[i-1] ? zLimits[i-1] : Math.ceil(zPeak*2)/2;
  const bound = Math.round(1000*s.Tmax_N);
  const panels = [
    {keys:['magnitude_N'],name:'|F|, mN',top:bound,low:0,lo:104,hi:24,factor:1000,colors:[dark]},
    {keys:['Fx_N','Fy_N'],name:'Fx, Fy, mN',top:bound,low:-bound,lo:245,hi:128,factor:1000,colors:[blue,orange]},
    {keys:['Fz_N'],name:'Fz, μN',top:zMax,low:-zMax,lo:366,hi:269,factor:1e6,colors:[green]}
  ];
  let body = '';
  for (const [index,p] of panels.entries()) {
    const fy = scale(p.low,p.top,p.lo,p.hi);
    for (const row of rows) {
      if (Math.abs(Math.hypot(row.Fx_N,row.Fy_N,row.Fz_N) - row.magnitude_N) > 1e-14) throw Error('force mismatch');
      if (row.magnitude_N === 0) {
        const left = fx(row.start_day), width = fx(row.end_day)-left;
        body += '<rect x="'+left+'" y="'+p.hi+'" width="'+width+'" height="'+(p.lo-p.hi)+'" fill="#e7edf1"/>';
      }
    }
    body += axes(fx,fy,ticks,[p.low,(p.low+p.top)/2,p.top],undefined,index===2);
    if (index===1) {
      body += text(15,176,'Fx','start',blue,21,700) + text(50,176,'Fy','start',orange,21,700);
      body += text(16,204,'mN','start',dark,18);
    } else {
      const [key,unit] = p.name.split(', ');
      body += text(15,(p.hi+p.lo)/2-5,key,'start',p.colors[0],21,700);
      body += text(16,(p.hi+p.lo)/2+21,unit,'start',dark,18);
    }
    for (const [j,key] of p.keys.entries()) {
      const points = rows.flatMap(r => {
        const value = r[key]*p.factor;
        if (value > p.top+1e-10 || value < p.low-1e-10) throw Error('clipped component');
        return [[fx(r.start_day),fy(value)],[fx(r.end_day),fy(value)]];
      });
      body += path(points,p.colors[j],i===4 ? 1.9 : 2.6);
    }
  }
  body += text(609,423,'出発からの日数');
  save(dest,'case'+i,'ケース'+i+'の等価推力。太陽中心慣性系。上段は大きさ、中段は x と y、下段は z。灰色は惰行。',432,body);
}
