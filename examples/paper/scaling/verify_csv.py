"""Replay inertial commands with a bisection Kepler solver, in km, s and kg.
保存した慣性系の推力だけを読み、二分法で離心近点角を求める独立検算。
"""

import csv
import math
import sys
from pathlib import Path

MU = 132712440041.9393  # km³/s²
TARGET_KM = 1.95 * 149597870.7


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def norm(a):
    return math.sqrt(dot(a, a))


def combine(a, x, b, y):
    return [a * u + b * v for u, v in zip(x, y)]


def coast(r, v, dt):
    radius = norm(r)
    a = 1 / (2 / radius - dot(v, v) / MU)
    n = math.sqrt(MU / a**3)
    ec, es = 1 - radius / a, dot(r, v) / math.sqrt(MU * a)
    # The example uses less than one revolution per interval / 1区間は1周未満。
    if not 0 < n * dt < 2 * math.pi:
        raise ValueError("expected less than one revolution")
    lo, hi = 0, 2 * math.pi
    for _ in range(65):
        E = (lo + hi) / 2
        if E - ec * math.sin(E) + es * (1 - math.cos(E)) > n * dt:
            hi = E
        else:
            lo = E
    s, c = math.sin(E), math.cos(E)
    rf = combine(1 - a * (1 - c) / radius, r, dt + (s - E) / n, v)
    vf = combine(-math.sqrt(MU * a) * s / (radius * norm(rf)), r, 1 - a * (1 - c) / norm(rf), v)
    return rf, vf


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def verify(directory, expected_cases=(1, 2, 3, 4)):
    results = read_csv(directory / "solutions.csv")
    assert tuple(int(row["case_id"]) for row in results) == expected_cases
    for row in results:
        i, n, days = int(row["case_id"]), int(row["intervals"]), float(row["days"])
        r, v = [-140699693., -51614428., 980.], [9.774596, -28.07828, 4.337725e-4]
        mass = 1000.
        forces = read_csv(directory / f"case{i}.csv")
        assert len(forces) == n
        for k, step in enumerate(forces):
            F = [float(step[f"F{j}_N"]) for j in "xyz"]
            f = norm(F)
            assert int(step["k"]) == k + 1
            assert abs(float(step["start_day"]) - days * k / n) < 1e-10
            assert abs(f - float(step["magnitude_N"])) < 1e-14
            assert f <= float(row["Tmax_N"]) + 1e-14
            dt = (float(step["end_day"]) - float(step["start_day"])) * 86400
            assert abs(dt - days * 86400 / n) < 2e-7
            v = combine(1, v, dt / (1000 * mass), F)
            mass *= math.exp(-f * dt / (mass * 19613.3))
            r, v = coast(r, v, dt)
            assert abs(mass - float(step["mass_out_kg"])) < 1e-8
        da = 1 / (2 / norm(r) - dot(v, v) / MU) - TARGET_KM
        e = norm(combine(dot(v, v) / MU - 1 / norm(r), r, -dot(r, v) / MU, v))
        delta_m = (da - float(row["da_km"])) * 1000
        delta_e = e - float(row["eccentricity"])
        assert abs(delta_m) < .05 and abs(delta_e) < 1e-12
        assert abs(mass - float(row["mass_kg"])) < 1e-8
        print(f"Case {i}   semimajor-axis difference {delta_m:.6f} m   e difference {delta_e:.3e}")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O to enable numerical checks")
    verify(Path(sys.argv[1]))
