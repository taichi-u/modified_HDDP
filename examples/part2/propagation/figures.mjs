// node examples/part2/propagation/figures.mjs RESULTS ASSETS [INERTIAL_RESULTS]
// Physical time is in days. The RTN commands rotate along the heliocentric trajectory.
// 区間ごとに指定した局所推力と、独立再伝播で復元した慣性推力を区別する。
import { existsSync } from 'node:fs';
import { join } from 'node:path';
import { read, save, axes, text, path, dot, scale, thrustChart, dark, green, blue } from '../plot.mjs';
const [src, out, inertial = src] = process.argv.slice(2);
const summary = read(src, 'solutions');
for (const {case_id: i, Tmax_N: limit} of summary) {
  const history = read(src, 'case'+i);
  if (!history.every(c=>c.frame==='rtn' && c.propagation==='continuous_thrust')) throw Error('expected RTN commands');
  const ticks = [[0,200,400,600,800,1000], [0,400,800,1200,1600,2000],
                 [0,800,1600,2400,3200,4000], [0,1500,3000,4500,6000,7500]][i-1];
  ticks.push(history.at(-1).end_day);
  const rows = history.map(r=>({...r, Fx_N:r.Fr_N, Fy_N:r.Ft_N, Fz_N:r.Fn_N}));
  const top = limit * 1000;
  const chart = thrustChart(rows,{top,ticks,unit:'mN',factor:1000,labels:['Fᵣ','Fₜ','Fₙ'],
                                  xlabel:'出発からの日数　（日）'});
  save(out,'case'+i+'-thrust','例'+i+'　連続推力の大きさと RTN 各成分',407,
    chart+text(1070,23,'例'+i+'　連続推力・RTN 指令　　灰色は惰行','end',dark,19,600));
}

if (existsSync(join(inertial,'inertial1.csv'))) {
  const rows = read(inertial,'inertial1');
  const ticks = [0,200,400,600,800,1000,rows.at(-1).end_day];
  const chart = thrustChart(rows, {top:200,ticks,unit:'mN',factor:1000,xlabel:'出発からの日数　（日）'});
  save(out,'inertial1-thrust','例1　連続推力の大きさと慣性系の3成分',407,
    chart+text(1070,23,'例1　連続推力・慣性系 XYZ 指令　　灰色は惰行','end',dark,19,600));
}

const red = '#bf392e';
function arrow(x,y,dx,dy,c) {
  const length=Math.hypot(dx,dy);
  if (length<.05) return '';
  const tip=Math.min(7,length*.46);
  const angle=Math.atan2(dy,dx)*180/Math.PI;
  return '<g transform="translate('+x+' '+y+') rotate('+angle+')">'+
      path([[0,0],[length-tip/2,0]],c,2.2)+
      '<path d="M'+length+' 0l-'+tip+' '+tip*.52+'v-'+tip*1.04+'Z" fill="'+c+'"/></g>';
}

const orbit=read(src,'orbit'), au=149597870.7, thrustScale=155;
const ticks=[-2,-1,0,1,2], x=scale(-2,2,106,506), y=scale(-2,2,423,23);
const pts=orbit.map(p=>[x(p.x_km/au),y(p.y_km/au)]);
let fig=axes(x,y,ticks,ticks);
fig+=text(306,479,'X（au）')+text(36,225,'Y（au）').replace('<text ','<text transform="rotate(-90 36 225)" ');
fig+='<circle cx="306" cy="223" r="195" stroke="'+green+'" stroke-width="2" fill="none" stroke-dasharray="6 5"/>';
fig+='<circle cx="306" cy="223" r="8" fill="#e6a018"/>'+text(306,255,'太陽','middle',dark,18,600);
fig+=path(pts,blue,2.6);
const [sx,sy]=pts[0], [ex,ey]=pts.at(-1);
fig+=dot(sx,sy,blue,1)+dot(ex,ey,green,0);
for (const k of [21,175,345]) {
  const [a,b]=pts[k], [c,d]=pts[k+2];
  fig+=arrow(a,b,c-a,d-b,dark);
}
// Same temporal cadence for all force arrows. No arrows during coasting.
// 毎区間の中央を同じ時間間隔で抽出し、矢印長を投影推力に比例させる。
orbit.forEach((p,k)=>{
  if (k%12===6) fig+=arrow(...pts[k],p.Fx_N*thrustScale,-p.Fy_N*thrustScale,red);
});
fig+=text(592,63,'例1　太陽中心 XY 平面への投影','start',dark,28,700);
fig+=text(592,106,'7状態を RK4 で再伝播　／　1,165.65 日','start',dark,21);
fig+=path([[595,157],[639,157]],blue,3)+text(660,164,'連続推力で再最適化した軌道','start',dark,21);
fig+=path([[595,202],[639,202]],green,2.5,true)+text(660,209,'目標の円軌道　1.95 au','start',dark,21);
fig+=dot(612,246,blue,1)+text(660,253,'出発','start',dark,21)+dot(796,246,green,0)+text(824,253,'到着','start',dark,21);
fig+=arrow(596,291,31,0,red)+text(660,298,'推力 0.20 N に相当する長さ','start',red,21,600);
fig+=path([[592,331],[1079,331]],'#c3d7db',1.4);
fig+=text(592,375,'赤矢印は各噴射区間の中央での推力。','start',dark,21);
fig+=text(592,414,'RTN 指令を慣性系に変換して表示した。','start',dark,21);
save(out,'orbit','連続推力で再最適化した例1の軌道と区間中央の慣性推力',490,fig);
