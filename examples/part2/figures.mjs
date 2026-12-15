// Regenerate the SVGs from verification CSVs / 数値結果から図を再生成する。
import { read, save, axes, text, path, dot, scale, thrustChart, dark, blue, orange, colors } from './plot.mjs';
const [source, dest] = process.argv.slice(2);
if (!dest) throw new Error('node figures.mjs <results> <assets>');

const lq = read(source, 'lq');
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
save(dest, 'lq','線形二次問題の解析解（線）と HDDP（点）。破線は相境界。',355,fig);

const paper = read(source, 'cycle-paper'), coupled = read(source, 'cycle-coupled');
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
save(dest, 'cycle','循環境界の処理別に対数目盛で示した KKT 残差。',361,fig);

const mars = read(source, 'mars');
fig = thrustChart(mars, { fixed: true });
save(dest, 'mars','地球・火星の局所検証。等価推力の大きさと慣性系の各成分。灰色は固定惰行。',407,fig);
