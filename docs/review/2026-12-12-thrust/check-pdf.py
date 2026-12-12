"""Check the plotted curves against the CSVs, using Python 3.11+ and pypdf.

This optional audit is specific to the vector paths and colors emitted by
the CairoMakie 0.15.14 layout in this directory. It is separate from the
numerical tests in run-checks.jl. Do not run Python with -O.
"""
import argparse
import bisect
import csv
import math
import re
from pathlib import Path

from pypdf import PdfReader


PANELS = {
    "magnitude": (0,), "x": (1,), "y": (2,), "z": (3,),
    "components": (1, 2, 3), "history": (0, 1, 2, 3), "first-300": (0, 1, 2, 3),
}
COLORS = ("142e52", "00736e", "bd4e1b", "624c9a")
COMPONENTS = ("Fx_N", "Fy_N", "Fz_N")
# PDF coordinates are in points. Cairo quantizes paths to about 1/256 pt.
TOLERANCE = 0.008


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]


def content(path):
    document = PdfReader(path)
    assert len(document.pages) == 1, path
    return " ".join(document.pages[0].get_contents().get_data().decode("latin-1").split())


def vertices(path):
    return [(float(x), float(y)) for x, y in re.findall(
        r"(-?[\d.]+) (-?[\d.]+) [ml](?= |$)", path)]


def axes(stream):
    # The first filled rectangle is the sheet. The rest are the plot areas.
    boxes = re.findall(r"(\d+) (\d+) (\d+) (\d+) re f", stream)
    return [tuple(map(float, box)) for box in boxes[1:]]


def tick_limit(value):
    power = 10 ** math.floor(math.log10(value))
    return next(k * power for k in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
                if k * power >= value * (1 - 1e-12))


def history(pdf, rows, indices, unit):
    data = content(pdf)
    boxes = axes(data)
    strokes = list(re.finditer(r"([\d.]+) ([\d.]+) ([\d.]+) RG /\w+ gs 1.15 w ", data))
    assert len(strokes) == len(boxes) == len(indices), pdf
    end = rows[-1]["end_s"]
    tick = tick_limit(end / unit / 7) * unit
    next_tick = (math.floor(end / tick) + 1) * tick
    right = next_tick if 0 < next_tick - end < 0.04 * tick else end
    forces = [tuple(row[k] for k in COMPONENTS) for row in rows]
    values = [(math.hypot(*force), *force) for force in forces]
    limit = tick_limit(max(value[0] for value in values))
    worst = 0.0
    switches = 0
    for panel, box, stroke in zip(indices, boxes, strokes, strict=True):
        x0, y0, width, height = box
        color = bytes(round(255 * float(c)) for c in stroke.groups()).hex()
        assert color == COLORS[panel], (pdf, panel, color)
        points = vertices(data[stroke.end():].split(" S", 1)[0])
        xs = [point[0] for point in points]
        assert len(xs) >= 2 and xs == sorted(xs), (pdf, panel)
        assert abs(xs[0] - x0) < TOLERANCE, pdf
        assert abs(xs[-1] - x0 - width * end / right) < TOLERANCE, pdf
        low, high = (-0.10, 1.12) if panel == 0 else (-1.21, 1.21)
        previous = None
        for k, (row, value) in enumerate(zip(rows, values, strict=True), 1):
            x = x0 + width * (row["start_s"] + row["end_s"]) / (2 * right)
            expected = y0 + height * (high - value[panel] / limit) / (high - low)
            # A shifted boundary can leave both midpoints unchanged. Check
            # the vertical stroke at each switch large enough to resolve.
            if previous is not None and abs(previous - expected) > TOLERANCE:
                switch = x0 + width * row["start_s"] / right
                first = bisect.bisect_left(xs, switch - 0.003)
                last = bisect.bisect_right(xs, switch + 0.003)
                ordinates = [p[1] for p in points[first:last]]
                assert ordinates and min(ordinates) <= min(previous, expected) + TOLERANCE and (
                    max(ordinates) >= max(previous, expected) - TOLERANCE
                ), (pdf, panel, k, "switch", switch, previous, expected, ordinates)
                switches += 1
            previous = expected
            # Adjacent collinear steps can be merged. Very short intervals can
            # collapse to one x coordinate, leaving only the two endpoints.
            left = max(0, bisect.bisect_left(xs, x - 0.003) - 1)
            stop = min(len(xs) - 1, bisect.bisect_right(xs, x + 0.003))
            error = math.inf
            for j in range(left, stop):
                a, b = points[j]
                c, d = points[j + 1]
                if c > a:
                    y = b + (d - b) * min(1, max(0, (x - a) / (c - a)))
                    error = min(error, abs(expected - y))
                else:
                    error = min(error, abs(expected - b), abs(expected - d))
            assert error < TOLERANCE, (pdf, panel, k, error)
            worst = max(worst, error)
    return worst, switches


def distance(point, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    if dx == dy == 0:
        return math.dist(point, a)
    f = ((point[0] - a[0]) * dx + (point[1] - a[1]) * dy) / (dx ** 2 + dy ** 2)
    f = min(1, max(0, f))
    return math.dist(point, (a[0] + f * dx, a[1] + f * dy))


def deviation(points, line):
    return max(min(distance(p, a, b) for a, b in zip(line, line[1:])) for p in points)


def orbit(root):
    data = content(root / "figures" / "transfer.pdf")
    states = table(root / "transfer-native" / "states.csv")
    thrust = table(root / "transfer-native" / "thrust.csv")
    (x0, y0, width, height), = axes(data)
    scale = width / 3.69
    assert math.isclose(scale, height / 4.10)

    def position(i, t):
        a, b = states[i:i + 2]
        dt = b["time_s"] - a["time_s"]

        def hermite(d):
            x, y = a[d + "_km"], b[d + "_km"]
            vx, vy = a["v" + d + "_km_s"], b["v" + d + "_km_s"]
            quadratic = 3 * (y - x) - dt * (2 * vx + vy)
            cubic = dt * (vx + vy) - 2 * (y - x)
            return (x + t * (dt * vx + t * (quadratic + t * cubic))) / 1e8

        return x0 + scale * (hermite("x") + 1.92), y0 + scale * (2.48 - hermite("y"))

    blue = "0.0901961 0.282353 0.501961 RG"
    green = "0 0.509804 0.478431 RG"
    red = "0.760784 0.215686 0.184314 RG"
    blocks = re.split(f"({re.escape(blue)}|{re.escape(green)})", data[:data.index(red)])
    curves = []
    for i in range(1, len(blocks), 2):
        for stroke in blocks[i + 1].split(" S"):
            if points := vertices(stroke):
                curves.append((blocks[i] == blue, points))
    polygons = [vertices(piece.split(" h ")[0]) for piece in data.split(red)[1:]]
    assert len(states) == 41 and len(curves) == len(thrust) == 40
    worst = 0.0
    arrows = 0
    for i, ((firing, path), row) in enumerate(zip(curves, thrust, strict=True)):
        assert firing == (row["magnitude_N"] > 0), i
        ref = [position(i, t / 20) for t in range(21)]
        worst = max(worst, math.dist(path[0], ref[0]), math.dist(path[-1], ref[-1]),
                    deviation(path, ref), deviation(ref, path))
        if firing:
            # For an arrow shorter than the head, Makie draws only a triangle.
            shape = polygons.pop(0)
            tip = polygons.pop(0) if len(shape) == 4 else shape
            assert len(tip) == 3
            start = tuple((a + b) / 2 for a, b in zip(shape[0], shape[-1]))
            mid = position(i, 0.5)
            end = mid[0] + 0.52 * scale * row["Fx_N"], mid[1] - 0.52 * scale * row["Fy_N"]
            worst = max(worst, math.dist(mid, start), math.dist(end, tip[1]))
            arrows += 1
        assert worst < TOLERANCE, (i + 1, worst)
    assert not polygons and arrows == 23
    print(f"Orbit: {len(curves)} arcs, {arrows} arrows, maximum deviation {worst:.7f} pt")


def main(root):
    worst = 0.0
    files = samples = switches = 0
    for path in sorted(root.glob("*/thrust.csv")):
        rows = table(path)
        unit = 86400 if rows[-1]["end_s"] >= 172800 else 60
        charts = (root if path.parent.name == "transfer-native" else path.parent) / "figures"
        for kind, indices in PANELS.items():
            if kind == "first-300" and len(rows) <= 1000:
                continue
            subset = rows[:300] if kind == "first-300" else rows
            error, count = history(charts / f"thrust-{kind}.pdf", subset, indices, unit)
            worst = max(worst, error)
            switches += count
            files += 1
            samples += len(subset) * len(indices)
    assert (files, samples) == (38, 245324), (files, samples)
    print(f"Thrust: {files} PDFs, {samples} midpoints, {switches} visible switches, "
          f"maximum midpoint y error {worst:.7f} pt")
    orbit(root)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this audit without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", nargs="?", type=Path, default=Path(__file__).parent / "results")
    main(parser.parse_args().results)
