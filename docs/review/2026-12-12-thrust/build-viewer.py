"""Build a self-contained HTML explorer for the six example thrust histories."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = (
    ("transfer-native", "太陽中心の遷移軌道", "4変数"),
    ("transfer-cartesian", "太陽中心の遷移軌道", "3変数"),
    ("msjl-native", "MSJLの二体問題", "4変数"),
    ("msjl-cartesian", "MSJLの二体問題", "3変数"),
    ("twobodysundman_traj_optimal103", "Sundman 103", "4変数"),
    ("destiny_spiral_optimal203", "スパイラル 203", "4変数"),
)

PAGE = r'''<!DOCTYPE html>
<html lang="ja">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light">
<title>推力履歴と質量収支 | HDDP</title>
<style>
*{box-sizing:border-box}
:root{color:#142e52;background:#f3f6f9;font:15px/1.55 "Yu Gothic UI",Meiryo,system-ui,sans-serif;
  --line:#d6dfe8;--muted:#48617b;--teal:#00736e;font-variant-numeric:tabular-nums}
body,h1,p,figure{margin:0}
main{max-width:1240px;margin:auto;padding:22px clamp(12px,3vw,36px) 18px}
header,.group,.tools,.footer,.readout,.navigator{display:flex;align-items:center;flex-wrap:wrap;gap:9px}
header,.tools,.footer,.readout{justify-content:space-between}
header{margin-bottom:16px}
h1{font-size:clamp(21px,2.4vw,29px);line-height:1.3;letter-spacing:.02em}
.title{border-left:4px solid var(--teal);padding-left:14px}
.title div{letter-spacing:.13em;font-size:11px;font-weight:750;color:var(--teal);margin-bottom:4px}
button,select,input,label.file{border:1px solid #bccbd9;background:white;font:inherit;font-size:14px;
  color:#142e52;border-radius:6px;padding:6px 10px;min-height:36px}
button,label.file,select{cursor:pointer}
button:hover:enabled,.file:hover,select:hover{background:#eef6f7;border-color:var(--teal)}
button:disabled{color:#8594a6;background:#f7f9fb;cursor:default}
button.primary{background:#142e52;color:white;border-color:#142e52}
button.primary:enabled:hover{background:#224b79}
button:focus-visible,select:focus-visible,input:focus-visible,.file:focus-within,svg:focus-visible{
  outline:3px solid #319fbc;outline-offset:2px}
input[type=file]{width:1px;height:1px;min-height:0;position:absolute;clip-path:inset(50%);padding:0}
input[type=number]{width:6em;text-align:center;padding:5px}
select{font-weight:600;max-width:100%;min-width:0}
.summary{display:grid;grid-template-columns:repeat(5,minmax(0,1fr));gap:14px;padding:0 2px;margin:0 0 16px}
.summary>div{border-top:1px solid #bacada;padding-top:8px}
.summary span,.footer,.hint,.tools,.readout,.navigator{color:var(--muted);font-size:13px}
strong{color:#142e52;font-size:16px}
.summary b,.value b{font:600 clamp(17px,1.8vw,23px)/1.55 "Segoe UI",system-ui,sans-serif;
  font-variant-numeric:tabular-nums;display:block}
article{border:1px solid var(--line);background:white;border-radius:10px;overflow:hidden}
.tools,.readout,.navigator{padding:10px 16px}
.tools{border-bottom:1px solid var(--line)}
.group{min-width:0}
.group button,.group label{white-space:nowrap}
#window{gap:5px}
#chart{display:block;user-select:none;width:100%;height:clamp(374px,49vh,560px);touch-action:pan-y;cursor:crosshair}
#cursor{pointer-events:none}
.selection{fill:#00736e;fill-opacity:.1;stroke:#00736e;stroke-opacity:.6}
.navigator{gap:12px;padding-top:0}
#scrub{flex:1;min-width:80px;padding:0;border:none;min-height:24px;height:24px;accent-color:var(--teal);cursor:ew-resize}
#index{width:6.5em}
.readout{background:#f5f9fc;border-top:1px solid var(--line)}
.values{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:13px;padding:11px 16px 14px}
.value{border-left:3px solid currentColor;padding-left:11px}
.value b{font-size:clamp(16px,1.65vw,21px);white-space:nowrap;letter-spacing:.01em}
.value span{font-size:13px;font-weight:600}
.hint{margin:12px 0 5px}
.footer{gap:8px}
#failure{color:#a63e26;font-weight:600}
[hidden]{display:none!important}
@media(max-width:900px){
  main{padding-top:15px}
  .tools,.readout,.navigator{padding:10px}
  .summary,.values{grid-template-columns:repeat(2,minmax(0,1fr));gap:9px 14px}
  .values{padding:10px}
  .tools,.tools .group{gap:6px}
  .title{margin-bottom:4px}
  header>.group,select{width:100%}
  input[type=number]{width:5.7em}
  button,select,label.file{font-size:13px;padding:6px 8px}
  #chart{height:420px}
  .value b{font-size:16px}
  .navigator{gap:7px}
  .readout{align-items:flex-start;flex-direction:column;gap:3px}
  .summary b{font-size:18px}
  .summary>div:last-child{grid-column:span 2}
  .summary>div:last-child span{margin-right:12px}
  .summary>div:last-child b{display:inline}
  .summary span,.footer,.hint,.tools,.readout,.navigator{font-size:12px}
}
@media(max-width:400px){.value b{font-size:14px}.value{padding-left:6px}.values{gap:10px 5px}}
@media print{main{padding:0}header>.group,.tools,.navigator,.footer,.hint{display:none}#chart{height:420px}}
</style>
</head>
<body>
<main>
<header>
  <div class="title"><div>HDDP　/　低推力軌道</div><h1>推力履歴と質量収支</h1></div>
  <div class="group">
    <select id="case" aria-label="計算例"></select>
    <label class="file">CSVを開く<input type="file" id="file" accept=".csv,text/csv"></label>
    <button id="save">CSVを保存</button>
  </div>
</header>
<noscript>操作にはJavaScriptが必要です。印刷用の図は同梱のPDFから確認できます。</noscript>
<p id="failure" role="alert"></p>
<div class="summary">
  <div><span>全区間の時間</span><b id="duration"></b></div>
  <div><span>推力がゼロの時間</span><b id="off"></b></div>
  <div><span>推力ゼロ時の消費質量</span><b id="offMass"></b></div>
  <div><span>最大推力</span><b id="peak"></b></div>
  <div><span>総消費質量</span><b id="mass"></b></div>
</div>
<article>
  <div class="tools">
    <form class="group" id="window">
      <span>表示区間</span>
      <input type="number" min="1" id="first" required aria-label="最初の区間">
      <span>〜</span>
      <input type="number" min="1" id="last" required aria-label="最後の区間">
      <button type="submit" class="primary">拡大</button>
    </form>
    <div class="group">
      <button id="prev" aria-label="前の範囲">←</button>
      <button id="next" aria-label="次の範囲">→</button>
      <button id="focus">選択した区間の周辺</button>
      <button id="start">先頭300区間</button>
      <button id="all">全期間</button>
    </div>
  </div>
  <figure>
    <svg id="chart" tabindex="0" role="img" aria-label="実推力の大きさと符号付きX、Y、Z成分。単位はN。左右キーで区間を移動できます。"></svg>
  </figure>
  <div class="navigator">
    <span id="left"></span>
    <input id="scrub" type="range" step="1" aria-label="選択区間">
    <span id="right"></span>
    <label>区間 <input type="number" id="index" min="1" aria-label="区間を指定"></label>
  </div>
  <div class="readout" role="status" aria-live="polite">
    <span><strong id="selected"></strong>　<span id="period"></span></span>
    <span>流量に相当する推力　<strong id="flow"></strong></span>
    <span>区間の消費質量　<strong id="used"></strong></span>
  </div>
  <div class="values" id="values"></div>
</article>
<p class="hint">図をクリックして区間を選択します。左右キーで1区間ずつ移動し、ドラッグで範囲を拡大できます。上の集計は全期間の値です。</p>
<div class="footer">
  <span id="balance"></span>
  <span>図は間引きなし。CSVは端末内で処理します。</span>
</div>
</main>
<script type="application/json" id="data">__CASES__</script>
<script>
'use strict';
const $ = name => document.getElementById(name);
const cases = JSON.parse($('data').textContent);
const builtin = cases.length;
const labels = ['大きさ', 'X成分', 'Y成分', 'Z成分'];
const colors = ['#142e52', '#00736e', '#bd4e1b', '#624c9a'];
const axisLabels = ['‖F‖', ...['x','y','z'].map(
  c => 'F<tspan dy="3" font-size="10">'+c+'</tspan><tspan dy="-3"> </tspan>')];
const fmt = (n, digits = 6) => {
  if (n === 0) return '0';
  if (Math.abs(n) < 10 ** (1 - digits)) return n.toExponential(3).replace('-', '−');
  return n.toLocaleString('en-US', {maximumFractionDigits: digits}).replace('-', '−');
};
const force = v => fmt(v, 7) + ' N';
const mass = v => v !== 0 && Math.abs(v) < 0.01 ? fmt(v * 1000) + ' g' : fmt(v) + ' kg';
const integer = n => n.toLocaleString('en-US');
function sum(a, fn) {
  let total = 0, correction = 0;
  for (const item of a) {
    const x = fn(item) - correction;
    const next = total + x;
    correction = (next-total) - x;
    total = next;
  }
  return total;
}
const limit = m => {
  if (m === 0) return 1;
  const b = 10 ** Math.floor(Math.log10(m));
  if (!b) return m;
  const upper = b * [1,1.5,2,2.5,3,4,5,6,8,10].find(k => k*b >= m*(1-1e-12));
  return Number.isFinite(upper) ? upper : m;
};
function parse(csv) {
  const lines = csv.trim().split(/\r?\n/);
  const header = 'start_s,end_s,Fx_N,Fy_N,Fz_N,magnitude_N,flow_equivalent_N,mass_used_kg,predicted_mass_used_kg';
  if (lines.shift() !== header || !lines.length) throw Error('HDDPのthrust.csvを指定してください。');
  let end;
  return lines.map((row, i) => {
    const parts = row.split(',');
    const v = parts.map(Number);
    const [a,b,x,y,z,f] = v;
    if (parts.length !== 9 || parts.some(n => !n.trim()) || !v.every(Number.isFinite) ||
        a < 0 || b <= a || (i && a !== end) || f < 0 || v[6] < 0 ||
        Math.abs(Math.hypot(x,y,z) - f) > 1e-11 * Math.max(f,1e-20))
      throw Error('時刻または推力の値が不正です。CSVの' + (i+2) + '行目を確認してください。');
    end = b;
    return {a,b,F:[f,x,y,z],flow:v[6],dm:v[7],pred:v[8]};
  });
}
let rows, lo, hi, selected, unit, timeScale, ymax, xPos, yPos, left, right, drag;
function setup(idx) {
  const c = cases[idx];
  drag = undefined;
  rows = parse(c.csv);
  const t = rows.at(-1).b - rows[0].a;
  [timeScale,unit] = t >= 172800 ? [86400,'日'] : t >= 120 ? [60,'分'] : [1,'秒'];
  const peak = rows.reduce((s,v) => Math.max(s,v.F[0]),0);
  const used = sum(rows,v => v.dm);
  const off = rows.filter(v => v.F[0] === 0);
  ymax = limit(peak);
  $('failure').textContent = '';
  $('duration').textContent = fmt(t/timeScale) + ' ' + unit;
  $('off').textContent = fmt(sum(off,v => v.b-v.a)/timeScale) + ' ' + unit;
  $('offMass').textContent = off.length ? mass(sum(off,v => v.dm)) : '該当なし';
  $('peak').textContent = force(peak);
  $('mass').textContent = mass(used);
  $('balance').textContent = '全区間の消費質量差（状態差 − 流量積分）　' + mass(used - sum(rows,v => v.pred));
  $('start').hidden = rows.length <= 300;
  for (const n of ['index','first','last']) $(n).max = rows.length;
  zoom(0,rows.length-1,0);
}
function zoom(a,b,index=selected) {
  if (a < 0 || b >= rows.length || a > b || !Number.isInteger(a) || !Number.isInteger(b)) {
    $('failure').textContent = '表示区間の始点と終点を確認してください。';
    return;
  }
  $('failure').textContent = '';
  lo = a; hi = b;
  $('first').value = $('scrub').min = lo + 1;
  $('last').value = $('scrub').max = hi + 1;
  $('left').textContent = integer(lo+1);
  $('right').textContent = integer(hi+1);
  $('prev').disabled = lo === 0;
  $('next').disabled = hi === rows.length-1;
  $('all').disabled = lo === 0 && hi === rows.length-1;
  $('focus').disabled = hi-lo <= 1;
  selected = Math.max(lo,Math.min(hi,index));
  draw();
}
function moveWindow(a,n,i) {
  n = Math.min(n,rows.length);
  a = Math.min(rows.length-n, Math.max(0,a));
  zoom(a,a+n-1,i);
}
function select(i) {
  if (!Number.isInteger(i) || i < 0 || i >= rows.length) {
    $('index').value = selected + 1;
    return;
  }
  if (i < lo || i > hi) return moveWindow(i - Math.floor((hi-lo)/2),hi-lo+1,i);
  selected = i;
  $('scrub').value = $('index').value = i + 1;
  const v = rows[i];
  $('selected').textContent = '第' + integer(i+1) + '区間';
  $('period').textContent = fmt(v.a/timeScale,8) + ' 〜 ' + fmt(v.b/timeScale,8) + ' ' + unit;
  $('period').title = v.a + ' 〜 ' + v.b + ' s';
  $('flow').textContent = force(v.flow);
  $('flow').title = v.flow + ' N';
  $('used').textContent = mass(v.dm);
  $('used').title = v.dm + ' kg';
  const a = xPos(v.a), b = xPos(v.b), x = (a+b)/2;
  let svg = '<rect x="'+a+'" y="6" width="'+(b-a)+'" height="'+($('chart').clientHeight-46)+'" fill="#142e52" opacity=".046"/>';
  svg += '<path d="M'+x+' 6V'+($('chart').clientHeight-38)+'" stroke="#48617b" stroke-dasharray="3 3"/>';
  v.F.forEach((f,j) => {
    svg += '<circle cx="'+x+'" cy="'+yPos(j,f)+'" r="3.8" fill="'+colors[j]+'" stroke="white" stroke-width="1.5"/>';
    $('v'+j).textContent = force(f);
    $('v'+j).title = f + ' N';
  });
  $('cursor').innerHTML = svg;
}
function draw() {
  const width = $('chart').clientWidth, height = $('chart').clientHeight;
  if (width < 1 || height < 1) return;
  const narrow = width < 540;
  left = narrow ? 68 : 86;
  right = width - (narrow ? 15 : 30);
  const h = (height - 46)/4;
  const start = rows[lo].a, end = rows[hi].b;
  xPos = t => left + (t-start)/(end-start)*(right-left);
  yPos = (j,f) => 6+h*(j+1) - 9 - (h-18)*(j ? (f/ymax+1)/2 : f/ymax);
  // With high zoom, elapsed times may require many decimal places.
  const step = (end-start)/timeScale;
  const n = narrow ? (step < 1 ? 2 : 3) : width < 800 ? (step < 0.1 ? 4 : 5) : (step < 0.1 ? 6 : 8);
  const digits = Math.max(2,Math.min(10,Math.ceil(-Math.log10((end-start)/timeScale/n))+2));
  const line = (x1,y1,x2,y2,col) => '<path d="M'+x1+' '+y1+'L'+x2+' '+y2+'" stroke="'+col+'" stroke-width="1"/>';
  const text = (x,y,s,anchor='middle',color='#48617b') =>
    '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" fill="'+color+'">'+s+'</text>';
  let svg = '<g font-size="'+(narrow ? 10 : 12)+'">';
  for (let k=0;k<=n;k++) {
    const t = start + (end-start)*k/n, x = xPos(t);
    svg += line(x,6,x,height-40,'#dfe7ee');
    svg += text(x,height-23,fmt(t/timeScale,digits),k === n ? 'end' : k === 0 ? 'start' : 'middle');
  }
  svg += text((left+right)/2,height-6,'経過時間（'+unit+'）');
  for (let j=0;j<4;j++) {
    const col = colors[j];
    for (const a of (j ? [-1,0,1] : [0,.5,1])) {
      const y = yPos(j,a*ymax);
      svg += line(left,y,right,y,a ? '#e5ebf0' : '#adbfce');
      svg += text(left-8,y+4,fmt(a*ymax),'end');
    }
    svg += '<text font-size="12" font-weight="600" fill="'+col+'" text-anchor="middle" '
      + 'transform="translate(16,'+(6+(j+.5)*h)+') rotate(-90)">'+axisLabels[j]+'  [N]</text>';
    let path = 'M'+left+' '+yPos(j,rows[lo].F[j]);
    for (let k=lo;k<=hi;k++) path += 'V'+yPos(j,rows[k].F[j])+'H'+xPos(rows[k].b);
    svg += '<path data-axis="'+j+'" d="'+path+'" fill="none" stroke="'+col+'" stroke-width="1.65" stroke-linejoin="round"/>';
  }
  $('chart').innerHTML = svg + '</g><g id="cursor"></g><rect id="drag" class="selection" y="6" height="'+(height-46)+'" width="0"/>';
  select(selected);
}
function locate(x) {
  const t = rows[lo].a + (x-left)/(right-left)*(rows[hi].b-rows[lo].a);
  let a=lo, b=hi;
  while (a<b) {
    const m = (a+b)>>1;
    if (rows[m].b <= t) a = m+1;
    else b = m;
  }
  return a;
}
const position = e => Math.min(right, Math.max(left,e.clientX-$('chart').getBoundingClientRect().left));
$('chart').onpointerdown = e => {
  if (e.button !== 0 || !e.isPrimary) return;
  $('chart').setPointerCapture(e.pointerId);
  drag = position(e);
};
$('chart').onpointermove = e => {
  if (drag === undefined) return;
  const x = position(e);
  $('drag').setAttribute('x',Math.min(drag,x));
  $('drag').setAttribute('width',Math.abs(x-drag));
};
$('chart').onpointerup = e => {
  if (drag === undefined) return;
  const x = position(e), a=locate(drag), b=locate(x);
  $('drag').setAttribute('width',0);
  if (Math.abs(x-drag) > 5 && a !== b) zoom(Math.min(a,b),Math.max(a,b),a);
  else select(b);
  drag=undefined;
};
$('chart').onpointercancel = () => { drag=undefined; $('drag').setAttribute('width',0); };
$('chart').onkeydown = e => {
  const i = {ArrowLeft:selected-1,ArrowRight:selected+1,Home:lo,End:hi}[e.key];
  if (i !== undefined) { e.preventDefault(); select(i); }
};
$('index').onchange = e => select(Number(e.target.value)-1);
$('scrub').oninput = e => select(Number(e.target.value)-1);
$('window').onsubmit = e => { e.preventDefault(); zoom(+$('first').value-1,+$('last').value-1); };
$('all').onclick = () => zoom(0,rows.length-1);
$('start').onclick = () => zoom(0,299,0);
$('focus').onclick = () => {
  const size = Math.max(2,Math.min(40,Math.ceil((hi-lo+1)/4)));
  moveWindow(selected-Math.floor(size/2),size,selected);
};
for (const [id,dir] of [['prev',-1],['next',1]]) $(id).onclick = () => {
  const n = hi-lo+1;
  moveWindow(lo+dir*n,n,selected+dir*n);
};
$('case').onchange = e => setup(+e.target.value);
$('file').onchange = async e => {
  const file = e.target.files[0];
  if (!file) return;
  try {
    const csv = await file.text();
    const data = parse(csv);
    cases[builtin] = {csv, name:'custom'};
    $('case').options[builtin] = new Option(file.name+'　'+integer(data.length)+'区間',builtin);
    $('case').value=builtin;
    setup(builtin);
  } catch (error) { $('failure').textContent = error.message; }
  e.target.value='';
};
$('save').onclick = () => {
  const c=cases[+$('case').value];
  const link=document.createElement('a');
  link.href=URL.createObjectURL(new Blob([c.csv],{type:'text/csv;charset=utf-8'}));
  link.download=c.name+'-thrust.csv';
  link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),2000);
};
$('values').innerHTML=labels.map((label,j) => '<div style="color:'+colors[j]+'" class="value"><span>'+label+'</span><b id="v'+j+'"></b></div>').join('');
cases.forEach((c,i) => $('case').add(new Option(c.label,i)));
setup(0);
new ResizeObserver(draw).observe($('chart'));
</script>
</body>
</html>
'''


def build(results, output):
    datasets = []
    for name, title, mode in CASES:
        csv_text = (results / name / "thrust.csv").read_text(encoding="utf-8-sig")
        rows = list(csv.reader(io.StringIO(csv_text)))
        assert len(rows) > 1
        for row in rows[1:]:
            assert len(row) == 9 and all(math.isfinite(float(x)) for x in row)
        label = f"{title}　{mode}　{len(rows)-1:,}区間"
        datasets.append(dict(label=label, name=name, csv=csv_text))
    data = json.dumps(datasets, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
    output.write_text(PAGE.replace("__CASES__", data), encoding="utf-8", newline="\n")
    print(f"Saved {len(datasets)} histories to {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, nargs="?", default=HERE / "results")
    parser.add_argument("output", type=Path, nargs="?", default=HERE / "thrust-viewer.html")
    args = parser.parse_args()
    build(args.results, args.output)
