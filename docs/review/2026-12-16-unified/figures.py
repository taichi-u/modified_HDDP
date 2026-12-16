"""Regenerate the Marp figures from Julia outputs. Only the Python standard library is used."""
import csv
import math
from pathlib import Path
from xml.sax.saxutils import escape

root = Path(__file__).resolve().parent
assets = root / "assets"
assets.mkdir(exist_ok=True)
ink, muted, teal, blue, red = "#123450", "#49677b", "#007573", "#235ead", "#ae461b"


def data(file):
    with (root / "results" / file).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class Plot:
    def __init__(self, title, width=1120, height=380):
        self.parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
                      f'viewBox="0 0 {width} {height}"><title>{escape(title)}</title>',
                      '<rect width="100%" height="100%" fill="white"/>']

    def text(self, x, y, label, color=ink, size=20, anchor="middle", weight=500):
        self.parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Yu Gothic, Meiryo, sans-serif" '
                          f'font-size="{size}" font-weight="{weight}" fill="{color}">{escape(str(label))}</text>')

    def line(self, x1, y1, x2, y2, color="#c6d7df", width=1, dash="none"):
        self.parts.append(f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{color}" stroke-width="{width}" '
                          f'stroke-dasharray="{dash}" fill="none"/>')

    def save(self, name):
        (assets / (name + ".svg")).write_text("\n".join(self.parts + ["</svg>\n"]), encoding="utf-8")


def pipeline():
    a = Plot("単相モデルと相配列を共通のHDDPで解き、入力に合わせて返す", height=358)
    for x, title, sub in ((250, "HDDP(model, iniguess)", "組み込みモデルを1相に変換"),
                          (870, "HDDP([phase₁, phase₂, …])", "各相の静的変数・境界条件を保持")):
        a.text(x, 36, title, ink, 25, weight=700)
        a.text(x, 73, sub, muted, 20)
        a.line(x, 95, x, 125, teal, 3)
        a.text(x, 133, "▼", teal, 18)
    a.parts.append('<rect x="16" y="144" width="1088" height="96" rx="4" fill="#103451"/>')
    a.text(560, 179, "同じ solve が全相の HDDPPhase を処理する", "white", 24, weight=700)
    a.text(560, 218, "二次近似    →    後退計算と相境界の最小化    →    前進計算    →    採否・停止判定", "#d9f2ef", 22)
    for x, label in ((250, "MVHistory   ＋   Trajectory"), (870, "反復ごとの記録   ＋   相ごとの解")):
        a.line(x, 248, x, 275, teal, 3)
        a.text(x, 288, "▼", teal, 18)
        a.text(x, 332, label, teal, 24, weight=700)
    a.save("flow")


def thrust():
    a = Plot("MSJL推力履歴。慣性系ECLIPJ2000で各区間の指令を一定に保持", height=395)
    for j, (case, title) in enumerate((("msjl3", "3入力　平滑化した質量流量"), ("msjl4", "4入力　マスリークなし"))):
        rows = data(case + "/thrust.csv")
        assert len(rows) == 2
        for row in rows:
            f = math.hypot(*(float(row[key]) for key in ("Fx_N", "Fy_N", "Fz_N")))
            assert math.isclose(f, float(row["magnitude_N"]), rel_tol=1e-12)
            assert abs(float(row["mass_used_kg"]) - float(row["predicted_mass_used_kg"])) < 1e-10
        x0 = 81 + 561 * j
        x = lambda t: x0 + 446 * float(t) / 3600
        y = lambda f: 215 - 5.25 * float(f)
        a.text(x0 + 223, 30, title, ink, 22, weight=700)
        a.text(x0 - 18, 62, "mN", muted, 17, "end")
        for tick in (-20, -10, 0, 10, 20):
            a.line(x0, y(tick), x0 + 446, y(tick), "#a9c1cf" if tick == 0 else "#dde7ef")
            a.text(x0 - 14, y(tick) + 6, tick, muted, 17, "end")
        for tick in (0, 30, 60):
            a.line(x(tick * 60), 71, x(tick * 60), y(-20), "#dce6ec", dash="4 5")
            a.text(x(tick * 60), 348, tick, muted, 18)
        a.text(x0 + 223, 382, "経過時間 [min]", muted, 19)
        for i, (key, label, col, dash) in enumerate((("magnitude_N", "‖F‖", ink, "none"),
                ("Fx_N", "Fx", red, "11 5"), ("Fy_N", "Fy", teal, "none"), ("Fz_N", "Fz", blue, "3 5"))):
            start = x0 + i * 109 + 22
            a.line(start, 55, start + 40, 55, col, 4, dash)
            a.text(start + 50, 62, label, col, 19, "start", 700)
            levels = [float(row[key])*1000 for row in rows]
            assert all(-20 <= v < 26 for v in levels)
            for row, v in zip(rows, levels):
                a.line(x(row["start_s"]), y(v), x(row["end_s"]), y(v), col, 3.5, dash)
            a.line(x(rows[0]["end_s"]), y(levels[0]), x(rows[0]["end_s"]), y(levels[1]), col, 2, dash)
    a.save("thrust")


def two_phase_thrust():
    a = Plot("2相の推力履歴。左は順逆接続、右は順方向2相の遷移計算", height=320)
    for i, (case, label, unit, scale) in enumerate((("signed", "順逆2相・既知の指令", "min", 60),
                                                   ("transfer", "順方向2相・遷移計算", "day", 86400))):
        rows = data(case + "/thrust.csv")
        end = float(rows[-1]["end_s"])
        left = 74 + 562 * i
        x = lambda t: left + 450 * float(t) / end
        y = lambda f: 146 - 155 * float(f)
        a.text(left + 225, 23, label, ink, 21, weight=700)
        for v in (-.5, 0, .5):
            a.line(left, y(v), left + 450, y(v), "#c2d6e1")
            a.text(left - 11, y(v) + 6, f"{v:g}", muted, 17, "end")
        a.text(left - 20, 45, "N", muted, 17)
        a.line(x(end/2), 56, x(end/2), 228, muted, 1.5, "6 4")
        for t in (0, end/2, end):
            a.text(x(t), 249, f"{t/scale:.2f}" if i else f"{t/scale:.0f}", muted, 17)
        a.text(left + 225, 280, "経過時間 [" + unit + "]", muted, 18)
        for j, (key, name, col, dash) in enumerate((("magnitude_N", "‖F‖", ink, "none"),
                ("Fx_N", "Fx", red, "7 3"), ("Fy_N", "Fy", teal, "none"), ("Fz_N", "Fz", blue, "2 3"))):
            k = left + 20 + j*110
            a.line(k, 305, k+36, 305, col, 3.5, dash)
            a.text(k+43, 311, name, col, 18, "start", 700)
            prev = None
            for row in rows:
                f = float(row[key])
                assert abs(f) <= .500000001
                s, e = x(row["start_s"]), x(row["end_s"])
                if prev is not None:
                    a.line(s, y(prev), s, y(f), col, 1.5, dash)
                a.line(s, y(f), e, y(f), col, 3 if i == 0 else 2.3, dash)
                prev = f
    a.save("phases")


def performance():
    rows = [r for r in data("runs.csv") if r["settings"] == "matched"]
    a = Plot("再帰版と従来版の所要時間・累積割当量の比。1は同じ値", height=357)
    for panel, (key, title) in enumerate((("time_ms", "実行時間の比"), ("allocated_bytes", "累積割当量の比"))):
        x0 = 212 + panel * 466
        x = lambda v: x0 + 185 * v
        a.text(x(1), 29, title, ink, 24, weight=700)
        for n in (0, .5, 1, 1.5, 2):
            a.line(x(n), 63, x(n), 300, "#557080" if n == 1 else "#d3e1e8", 2 if n == 1 else 1)
            a.text(x(n), 333, f"{n:g}", muted, 19)
        for i, (name, label) in enumerate((("lqr", "LQR"), ("bounded", "上限制約付きLQR"),
                                             ("integrator", "DoubleIntegrator"), ("msjl3", "MSJL 3入力"))):
            y = 91 + 61 * i
            group = {r["method"]: float(r[key]) for r in rows if r["case"] == name}
            ratio = group["recursive_hddp"] / group["legacy_hddp"]
            assert 0 < ratio < 2.1
            if panel == 0:
                a.text(x0 - 23, y + 7, label, ink, 19, "end", 700)
            col = teal if ratio < 1 else red
            a.line(x(1), y, x(ratio), y, col, 10)
            a.parts.append(f'<circle cx="{x(ratio)}" cy="{y}" r="8" fill="{col}"/>')
            a.text(x(ratio) + (15 if ratio > 1 else -15), y + 7, f"{ratio:.2f}", col, 20,
                   "start" if ratio > 1 else "end", 700)
    a.save("performance")


if __name__ == "__main__":
    pipeline()
    thrust()
    two_phase_thrust()
    performance()
