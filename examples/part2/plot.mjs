// Regenerate the SVGs from verification CSVs. Node.js, no third-party libraries.
// 数値検証で保存した CSV だけから図を再生成する。
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { join } from 'node:path';
function read(source, name) {
  const [header, ...lines] = readFileSync(join(source, name + '.csv'), 'utf8').trim().split(/\r?\n/);
  const keys = header.split(',');
  return lines.map(line => {
    const values = line.split(',');
    return Object.fromEntries(keys.map((key, i) => [key, Number.isNaN(Number(values[i])) ? values[i] : Number(values[i])]));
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
function save(dest, name, desc, h, content) {
  mkdirSync(dest, { recursive: true });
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

// Consecutive zero commands / 推力履歴から連続する惰行範囲を求める。
function thrustChart(rows, { fixed = false, top = .5, ticks = [0,50,100,150,200,250,300,348.79],
                               xlabel = '出発からの日数', unit = 'N', factor = 1, labels = ['Fx','Fy','Fz'] } = {}) {
  rows = rows.map(r => ({ ...r, start: r.start ?? r.start_day, end: r.end ?? r.end_day }));
  if (!rows.length || rows.at(-1).end !== ticks.at(-1)) throw Error('invalid thrust time range');
  const spans = [];
  rows.forEach(({ magnitude_N: force }, i) => {
    if (force > 1e-12) return;
    if (spans.at(-1)?.[1] === i - 1) spans.at(-1)[1] = i;
    else spans.push([i, i]);
  });
  for (const row of rows) {
    if (Math.abs(Math.hypot(row.Fx_N,row.Fy_N,row.Fz_N) - row.magnitude_N) > 1e-12) throw Error('force mismatch');
  }
  const days = scale(0,ticks.at(-1),93,1075);
  let fig = '';
  for (const [i,series] of [['magnitude_N'],['Fx_N','Fy_N','Fz_N']].entries()) {
    const ys = i ? [-top,-top/2,0,top/2,top] : [0,top/2,top];
    const fy = i ? scale(-top,top,341,188) : scale(0,top,129,42);
    fig += text(93,i?166:23,(i?'各成分':'推力の大きさ')+'（'+unit+'）','start',dark,21,700);
    for (const [a,b] of spans) {
      const left = days(rows[a].start), right = days(rows[b].end);
      fig += '<rect x="'+left+'" width="'+round(right-left)+'" y="'+fy(top)+'" height="'+(fy(ys[0])-fy(top))+'" fill="#e5ecef"/>';
    }
    fig += axes(days,fy,ticks,ys,ys,i===1);
    series.forEach((key,j) => {
      const col = i ? colors[j] : dark;
      const steps = rows.flatMap(row=>[[days(row.start),fy(row[key] * factor)],[days(row.end),fy(row[key] * factor)]]);
      fig += path(steps,col,3.4);
      if (i) fig += text(320+j*81,166,labels[j],'start',col,23,700);
    });
  }
  if (fixed) fig += text(days(218),88,'惰行を固定（18〜33区間）','middle',dark,19,600);
  fig += text(582,397,xlabel);
  return fig;
}

export { read, save, axes, text, path, dot, scale, thrustChart, dark, green, blue, orange, colors };
