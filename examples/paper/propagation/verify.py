"""Independent fixed-time replay in km, s, kg and N. No optimizer or Julia imports.
保存済み慣性推力と RTN 指令を区別し、可変質量の二体運動を独立に RK4 積分する。
"""
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scaling"))
from verify_csv import MU, TARGET_KM, coast, read_csv, dot, norm, combine

PAPER = Path(__file__).resolve().parents[3] / "docs/review/2026-12-15-four-control/results"
INITIAL = (-140699693., -51614428., 980., 9.774596, -28.07828, 4.337725e-4, 1000.)
VE = 9.80665 * 2000  # m/s


def acceleration(s, force, rotating):
    x, y, z, u, v, w, m = s
    a, b, c = force
    r = math.sqrt(x*x + y*y + z*z)
    if rotating:
        hx, hy, hz = y*w-z*v, z*u-x*w, x*v-y*u
        h = math.sqrt(hx*hx + hy*hy + hz*hz)
        a, b, c = (a*x/r + b*(hy*z-hz*y)/(r*h) + c*hx/h,
                   a*y/r + b*(hz*x-hx*z)/(r*h) + c*hy/h,
                   a*z/r + b*(hx*y-hy*x)/(r*h) + c*hz/h)
    gravity = -MU/(r*r*r)
    return gravity*x+a/(1000*m), gravity*y+b/(1000*m), gravity*z+c/(1000*m)


def rk4(s, force, flow, seconds, rotating, max_h):
    n = math.ceil(seconds / max_h)
    h = seconds/n
    loss = h*flow/VE
    if s[6] <= n*loss:
        raise ValueError("propellant exhausted")
    for _ in range(n):
        x, y, z, u, v, w, m = s
        a, b, c = acceleration(s, force, rotating)
        u2, v2, w2 = u+h*a/2, v+h*b/2, w+h*c/2
        d, e, f = acceleration((x+h*u/2, y+h*v/2, z+h*w/2, u2, v2, w2, m-loss/2), force, rotating)
        u3, v3, w3 = u+h*d/2, v+h*e/2, w+h*f/2
        g, i, j = acceleration((x+h*u2/2, y+h*v2/2, z+h*w2/2, u3, v3, w3, m-loss/2), force, rotating)
        u4, v4, w4 = u+h*g, v+h*i, w+h*j
        l, p, q = acceleration((x+h*u3, y+h*v3, z+h*w3, u4, v4, w4, m-loss), force, rotating)
        s = (x+h*(u+2*u2+2*u3+u4)/6, y+h*(v+2*v2+2*v3+v4)/6,
             z+h*(w+2*w2+2*w3+w4)/6, u+h*(a+2*d+2*g+l)/6,
             v+h*(b+2*e+2*i+p)/6, w+h*(c+2*f+2*j+q)/6, m-loss)
    return s


def terminal(s):
    r, v = s[:3], s[3:6]
    da = 1/(2/norm(r)-dot(v, v)/MU)-TARGET_KM
    e = norm(combine(dot(v, v)/MU-1/norm(r), r, -dot(r, v)/MU, v))
    return da, e, s[6]


def replay(commands, frame, max_h):
    s = INITIAL
    for dt, F, flow in commands:
        if frame == "impulse":
            r, v = coast(s[:3], combine(1, s[3:6], dt/(1000*s[6]), F), dt)
            s = (*r, *v, s[6]*math.exp(-flow*dt/(s[6]*VE)))
        else:
            s = rk4(s, F, flow, dt, frame == "rtn", max_h)
    return terminal(s)


def baseline(out):
    results = []
    for case in read_csv(PAPER / "solutions.csv"):
        i = int(case["case_id"])
        force = read_csv(PAPER / f"case{i}.csv")
        directions = read_csv(PAPER / f"case{i}-direction.csv")
        assert len(force) == len(directions) == int(case["intervals"])
        inertial, rtn = [], []
        for k, (f, d) in enumerate(zip(force, directions), 1):
            assert k == int(f["k"]) == int(d["k"])
            dt = (float(f["end_day"])-float(f["start_day"]))*86400
            flow = float(case["Tmax_N"])*float(d["throttle"])
            F = [float(f["F"+j+"_N"]) for j in "xyz"]
            T = [flow*float(d["d"+j]) for j in "RTN"]
            assert abs(norm(F)-flow) < 1e-13 and abs(norm(T)-flow) < 1e-13
            inertial.append((dt, F, flow))
            rtn.append((dt, T, flow))
        mass = INITIAL[6] - math.fsum(dt*flow for dt, _, flow in inertial)/VE
        da, ecc, discrete = replay(inertial, "impulse", 0)
        assert abs(discrete-float(case["mass_kg"])) < 1e-8 and abs(da-float(case["da_km"])) < 5e-5
        results.append((i, "impulse_kepler", "inertial", 0, da, ecc, discrete, mass, discrete-mass))
        for frame, seq in (("inertial", inertial), ("rtn", rtn)):
            for minutes in ((360,180,90,45) if i == 1 else (90,45)):
                da, ecc, m = replay(seq, frame, minutes*60)
                assert abs(m-mass) < 1e-6
                results.append((i, "continuous_thrust", frame, minutes, da, ecc, m, mass, discrete-mass))
            assert abs(results[-1][4]-results[-2][4]) < .05
            print(i, frame, da, ecc, discrete, mass, discrete-mass, flush=True)
    with (out/"replay.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("case_id","propagation","frame","max_minutes","da_km","eccentricity",
                         "mass_kg","continuous_mass_kg","discrete_minus_continuous_kg"))
        writer.writerows(results)


def check_refit(source, case, minutes, track=None):
    """Reconstruct all seven states, without accepting the reduced solver's states as input."""
    i = int(case["case_id"])
    rows = read_csv(source/f"case{i}.csv")
    assert len(rows) == int(case["intervals"]) and case["frame"] == "rtn"
    assert case["status"] in ("first_order_converged", "optimal") and float(case["weight"]) == 0
    s, day = INITIAL, 0.
    max_da, max_e, max_dm = 0., 0., 0.
    for k, row in enumerate(rows, 1):
        assert int(row["k"]) == k and float(row["start_day"]) == day
        assert row["propagation"] == case["propagation"] and row["frame"] == "rtn"
        end = float(row["end_day"])
        F = [float(row[f"F{j}_N"]) for j in "rtn"]
        flow = float(case["Tmax_N"]) * float(row["throttle"])
        assert abs(flow-float(row["flow_equivalent_N"])) < 1e-14
        assert abs(norm(F)-flow) < 1e-10 and 0 <= flow <= float(case["Tmax_N"])
        assert abs(s[6]-float(row["mass_in_kg"])) < 1e-6
        for j, value in zip("RTN", F):
            assert abs(value - float(row["d"+j])*flow) < 1e-13
        if track is not None:
            # Independent plotting samples, never used as nodes in the checks below.
            # 矢印は同じ時間間隔で記録し、検算本体の刻みとは区別する。
            sample = s
            for j in range(12):
                gravity = acceleration(sample, (0., 0., 0.), False)
                total = acceleration(sample, F, True)
                force = combine(1000*sample[6], total, -1000*sample[6], gravity)
                track.append((day+(end-day)*j/12, *sample[:3], *force))
                sample = rk4(sample, F, flow, (end-day)*7200, True, minutes*60)
        s = rk4(s, F, flow, (end-day)*86400, True, minutes*60)
        day = end
        da, e, m = terminal(s)
        max_da = max(max_da, abs(da-float(row["da_km"])))
        max_e = max(max_e, abs(e-float(row["eccentricity"])))
        max_dm = max(max_dm, abs(m-float(row["mass_out_kg"])))
    if track is not None:
        track.append((day, *s[:3], 0., 0., 0.))
    assert abs(day-float(case["days"])) < 1e-10
    assert max_da < .01 and max_e < 1e-10 and max_dm < 1e-6, (max_da, max_e, max_dm)
    assert abs(da) < .04 and e < 2e-10
    assert abs(da-float(case["da_km"])) < .01 and abs(m-float(case["mass_kg"])) < 1e-6
    print(i, case["propagation"], minutes, da, e, m, max_da, max_e, max_dm, flush=True)
    return i, case["propagation"], minutes, da, e, m, max_da, max_e, max_dm


def refits(source, out):
    cases = read_csv(source/"solutions.csv")
    assert cases
    track = []
    with (out/"refit-check.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("case_id", "propagation", "max_minutes", "da_km", "eccentricity",
                         "mass_kg", "max_da_difference_km", "max_e_difference", "max_dm_kg"))
        for case in cases:
            assert case["propagation"] in ("continuous_thrust", "sundman")
            for minutes in (90, 45):
                samples = track if int(case["case_id"]) == 1 and minutes == 45 else None
                writer.writerow(check_refit(source, case, minutes, samples))
    if track:
        with (out/"orbit.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(("day","x_km","y_km","z_km","Fx_N","Fy_N","Fz_N"))
            writer.writerows(track)


def check_inertial(source, out):
    # The frozen axes parametrize each inertial vector. Integrate the exported XYZ directly.
    # 初期基底から変換済みの XYZ を、区間内では回転させずに検算する。
    result = read_csv(source / "inertial.csv")[-1]
    rows = read_csv(source / "inertial1.csv")
    assert result["frame"] == "inertial" and len(rows) == 40
    assert result["verified"] == "true" and float(result["min_coast"]) >= -1e-7
    assert result["status"] in ("first_order_converged", "optimal")
    with (out / "inertial-check.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("max_minutes","da_km","eccentricity","mass_kg","max_dm_kg"))
        for minutes in (90, 45):
            s, day, error = INITIAL, 0., 0.
            for k, row in enumerate(rows, 1):
                assert int(row["k"]) == k and float(row["start_day"]) == day
                force = [float(row[f"F{j}_N"]) for j in "xyz"]
                flow = float(row["flow_equivalent_N"])
                assert 0 <= flow <= .2 and abs(norm(force)-flow) < 1e-10
                end = float(row["end_day"])
                s = rk4(s, force, flow, (end-day)*86400, False, minutes*60)
                day = end
                error = max(error, abs(s[6]-float(row["mass_out_kg"])))
            da, ecc, mass = terminal(s)
            print("inertial", minutes, da, ecc, mass, error, flush=True)
            assert day == 1165.65 and abs(da) < .04 and ecc < 2e-10
            assert abs(da-float(result["da_km"])) < .01 and error < 1e-6
            writer.writerow((minutes, da, ecc, mass, error))


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O to enable checks")
    dest = Path(sys.argv[1])
    dest.mkdir(exist_ok=True, parents=True)
    if len(sys.argv) == 4 and sys.argv[3] == "inertial":
        check_inertial(Path(sys.argv[2]), dest)
    elif len(sys.argv) == 3:
        refits(Path(sys.argv[2]), dest)
    elif len(sys.argv) == 2:
        baseline(dest)
    else:
        sys.exit("expected OUTPUT [SOURCE [inertial]]")
