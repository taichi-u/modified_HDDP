// Rebuild the three stage-control plots from controls.csv. / 各区間の指令を階段状に描く。
import { readFileSync, writeFileSync } from "node:fs";
const input = readFileSync(new URL("controls.csv", import.meta.url), "utf8").trim().split(/\r?\n/);
const [header, ...rows] = input.map(row => row.split(","));
if (header.join() !== "stage,lqr,bounded_lqr,double_integrator" || rows.length !== 39 ||
    rows.some((r, i) => +r[0] !== i + 1 || r.length !== 4 || r.some(v => !v || !Number.isFinite(+v)))) {
  throw new Error("Expected 39 consecutive stages and three finite control histories");
}
const names = ["最小エネルギー", "入力上限付き", "平滑化最小燃料"];
const limits = [null, 0.8, 1];
const parts = [`<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="356" viewBox="0 0 1140 356" role="img">
<title>39区間の最適入力。中央と右では両端の各8区間で上限に達する。</title>
<g font-family="Yu Gothic, Meiryo, sans-serif" fill="#17334b" font-size="19">
<text x="2" y="22">入力 u（モデル単位）</text>
<path d="M786 15h55" stroke="#b04b19" stroke-width="2.5" stroke-dasharray="8 5"/>
<text x="852" y="22">入力の上下限（±0.8、±1）</text>`];
const y = v => +(186 - 92 * v).toFixed(3);
for (let j = 0; j < 3; j++) {
  const origin = 48 + j * 379;
  const x = k => origin + k * 8;
  parts.push(`<text x="${x(19.5)}" y="61" text-anchor="middle" font-weight="bold" font-size="23">${names[j]}</text>`);
  for (const tick of [-1, -0.5, 0, 0.5, 1]) {
    parts.push(`<path d="M${x(0)} ${y(tick)}h312" stroke="${tick === 0 ? "#7294a1" : "#dce5ea"}" stroke-width="1.6"/>
<text x="${x(0)-8}" y="${y(tick)+6}" text-anchor="end" font-size="17">${tick}</text>`);
  }
  if (limits[j] !== null) {
    for (const v of [limits[j], -limits[j]]) {
      parts.push(`<path d="M${x(0)} ${y(v)}h312" stroke="#b04b19" stroke-width="2.5" stroke-dasharray="8 5"/>`);
    }
  }
  for (const k of [1, 10, 20, 30, 39]) {
    parts.push(`<text x="${x(k-.5)}" y="316" text-anchor="middle">${k}</text>`);
  }
  const path = rows.map((r, i) => (i ? "V" : "M" + origin + " ") + y(+r[j+1]) + "h8").join("");
  parts.push(`<path d="${path}" fill="none" stroke="#006d6a" stroke-width="3.6" stroke-linejoin="round"/>`);
}
parts.push('<text x="583" y="349" text-anchor="middle">区間番号 k</text></g></svg>');
writeFileSync(new URL("assets/controls.svg", import.meta.url), parts.join("\n"));
