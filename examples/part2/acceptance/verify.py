"""Recompute decisions from CSV and compare the common 300-step prefixes.
CSVから比率・採否・半径と延長前後の一致を検算し、慣性系で再伝播する。
"""
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scaling"))
from verify_csv import read_csv, verify


def experiment(row):
    return tuple(row[k] for k in ("case_id", "coordinates", "epsilon_2", "rule"))


def check(directory):
    trials = read_csv(directory / "summary.csv")
    histories = defaultdict(list)
    for r in read_csv(directory / "iterations.csv"):
        histories[experiment(r)].append(r)
    assert len(histories) == len(trials) == 48
    reference = Path(__file__).resolve().parents[3] / "docs/review/2026-12-15-four-control/results/path.csv"
    previous = {(r["case_id"], r["coordinates"]): r for r in read_csv(reference)
                if r["label"] in ("direct", "polar_direct")}
    matched, solved = 0, 0
    for run in trials:
        case, coordinates, width, rule = experiment(run)
        history = histories[experiment(run)]
        assert len(history) == int(run["checks"])
        assert sum(r["accepted"] == "true" for r in history) == int(run["accepted"])
        for r in history:
            if r["decision"] in ("forward_failed", "converged", "criteria_met"):
                assert r["accepted"] == "false" and math.isnan(float(r["ratio"]))
            elif r["cancelled"] == "true":
                assert float(r["ratio"]) == 1
            elif float(r["ER"]) != 0:
                assert float(r["ratio"]) == float(r["actual"]) / float(r["ER"])
        if width == "0.5" and rule == "symmetric":
            old = previous[case, coordinates]
            assert all(run[k] == old[k] for k in ("checks", "accepted", "cost", "violation", "f"))
            # Historical CSV used the subproblem detail as its public status.
            prior_status = {"max_minor_iter": "max_iterations", "max_lambda": "numerical_failure",
                            "max_iter": "numerical_failure"}.get(old["status"], old["status"])
            assert run["status"] == prior_status or run["status"] == old["status"]
            if run["status"] == "numerical_failure":
                assert run["failure_reason"] == old["status"]
            matched += 1
        if run["status"] in ("optimal", "first_order_converged", "solved"):
            folder = directory / (rule + "-" + width)
            solution, = read_csv(folder / "solutions.csv")
            assert solution["case_id"] == case and solution["checks"] == run["checks"]
            assert solution["kkt_residual"] == run["kkt"]
            assert float(solution["min_face"]) > 0 and float(solution["min_slope"]) > 0
            assert float(solution["inertial_error"]) < 1e-7
            verify(folder, (int(case),))
            solved += 1
    assert matched == len(previous) == 8 and solved == 3
    extensions = defaultdict(list)
    for r in read_csv(directory / "extended-iterations.csv"):
        extensions[experiment(r)].append(r)
    assert len(extensions) == 4
    for run in read_csv(directory / "extended.csv"):
        key = experiment(run)
        extended = extensions[key]
        assert len(extended) == int(run["checks"])
        assert len(histories[key]) == 300 and extended[:300] == histories[key]
        assert float(extended[-1]["next_radius"]) == 1e-12
        assert float(run["primal"]) < 1e-10 < 1e-7 < float(run["stationarity"])
    print("48 runs, 8 reference matches, 3 verified solutions, 4 matching prefixes")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O to enable numerical checks")
    check(Path(sys.argv[1]))
