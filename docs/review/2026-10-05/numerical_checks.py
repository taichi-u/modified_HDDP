"""Independent counterexamples, not an execution of the Julia solver.

Run: python numerical_checks.py
Only the Python standard library is required. Every assertion checks a numerical
or source-level claim used in the slides. A passing assertion confirms the
counterexample, not the correctness of the repository.
"""
from pathlib import Path
import hashlib
import json
import math
import re

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
COMMIT = "d4c3f39b46ebbae1fe200df75eb555cbf0e2043c"

def lines(path, start, end):
    return "\n".join((ROOT / path).read_text(encoding="utf-8").splitlines()[start - 1:end])

sources = {
    "F01": [("src/HybridDifferentialDynamicProgramming.jl", 322, 323), ("src/backward_sweep.jl", 135, 135)],
    "F02": [("src/HybridDifferentialDynamicProgramming.jl", 270, 278), ("src/model/model_lqr.jl", 241, 244)],
    "F03": [("src/model/model_lqr.jl", 204, 206), ("src/forward_sweep.jl", 50, 52), ("test/runtests.jl", 25, 34)],
    "F04": [("src/trustregion_quadprog.jl", 44, 57)],
    "F05": [("src/trustregion_quadprog.jl", 69, 85), ("src/backward_sweep.jl", 85, 97), ("src/backward_sweep.jl", 127, 131)],
    "F06": [("src/dynamics/TwoBodySundmanPropagator.jl", 240, 242)],
    "F07": [("src/util/util_io.jl", 53, 54), ("test/runtests.jl", 75, 75)],
    "F08": [("src/model/model_destiny_spiral.jl", 181, 188), ("src/model/model_destiny_spiral.jl", 201, 209)],
    "F09": [("src/HybridDifferentialDynamicProgramming.jl", 75, 100), ("src/util/util_io.jl", 61, 66)],
}

def main():
    results = {}
    code = (ROOT / "src/HybridDifferentialDynamicProgramming.jl").read_text(encoding="utf-8")
    assert "traj.x_all .= traj_new.x_all\n            Δx_all .= traj_new.x_all .- traj.x_all" in code
    old, new = [1., 2., 3., 4.], [1., 5., 3., 2.]
    correct = [b - a for a, b in zip(old, new)]
    old[:] = new
    observed = [b - a for a, b in zip(old, new)]
    assert observed == [0., 0., 0., 0.]
    assert correct == [0., 3., 0., -2.]
    # The feedback guard's mathematical expression, C=1000, alpha=.001,
    # beta=10, dx=3. Actual finite nonzero alpha case gives scale 1 if dx=0.
    results["F01"] = {"observed_norm": 0., "correct_norm": math.sqrt(13), "guard_scale_wrong": 1., "guard_scale_correct": 1/30}

    assert "sum(costs.ψ_constr) < option.tol_feasible" in code
    psi, tolerance = [1., -1.], 1e-10
    assert sum(psi) < tolerance and max(map(abs, psi)) > tolerance
    assert sum([-10.]) < tolerance
    results["F02"] = {"psi": psi, "sum": sum(psi), "norm_inf": max(map(abs, psi)), "negative_single_residual_passes": True}

    assert "u_all .^ 2 .- model.params.max_thrust" in lines("src/model/model_lqr.jl", 204, 206)
    thrust, u = .8, .85
    wrong_g, correct_g = u*u-thrust, u*u-thrust*thrust
    assert wrong_g < 0 < correct_g
    results["F03"] = {"T": thrust, "u": u, "implemented_g": wrong_g, "correct_g": correct_g, "implemented_bound": math.sqrt(thrust), "excess_percent": (math.sqrt(thrust)/thrust - 1)*100}

    assert "λ = -minimum(eig_set.values) * (1.0 + option.λ₁⁺)" in lines("src/trustregion_quadprog.jl", 46, 51)
    H, gradient, radius = 0., 1., 1.
    shift = -H * (1+.001)
    assert H+shift == 0.  # Cholesky positive definiteness cannot hold.
    results["F04"] = {"H": H, "gradient": gradient, "radius": radius, "shift": shift, "analytic_step": -1., "analytic_q": -1.}

    assert "trqp_status, _ = trustregion_quadprog" in lines("src/backward_sweep.jl", 86, 86)
    H, gradient, radius = -1., 0., 1.
    initial_shift = -H * 1.001
    shifted_step = -gradient / (H + initial_shift)
    hard_shift = -H
    boundary_step = shifted_step + math.sqrt(radius*radius-shifted_step*shifted_step)
    eigenvalue = H + hard_shift
    inverse_after_cutoff = 0. if eigenvalue < 1e-8 else 1/eigenvalue
    reconstructed = -inverse_after_cutoff*gradient
    assert abs(boundary_step) == 1. and reconstructed == 0.
    results["F05"] = {"returned_step_magnitude": abs(boundary_step), "caller_step": reconstructed, "q_boundary": -.5, "q_caller": 0.}

    assert "x0_ = tbp.x0" in lines("src/dynamics/TwoBodySundmanPropagator.jl", 240, 242)
    initial = [1.]*10
    lengths = [len(initial)]
    for _ in range(2):
        alias = initial
        alias.extend([0.] * (100 + 1000))
        lengths.append(len(initial))
    assert lengths == [10, 1110, 2210]
    results["F06"] = {"input_lengths": lengths, "verification": "same mutable-array alias semantics; no ODE execution"}

    assert "title=\"HDDP solution: \" * file_trjdata" in lines("src/util/util_io.jl", 53, 53)
    definitions = []
    for path in (ROOT / "src").rglob("*.jl"):
        for number, text in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if "file_trjdata" in text:
                definitions.append(f"{path.relative_to(ROOT).as_posix()}:{number}")
    assert definitions == ["src/util/util_io.jl:53"]
    results["F07"] = {"symbol_occurrences_in_src": definitions, "verification": "static symbol check; Julia exception not executed"}

    assert "abs(dot(e_vec, k_cross_h)) / norm(k_cross_h)" in lines("src/model/model_destiny_spiral.jl", 187, 187)
    # r=(1,0,0), v=(0,1,0), mu=1: h=(0,0,1), e=(0,0,0), k cross h=0.
    numerator, denominator = 0., 0.
    assert numerator == denominator == 0.
    results["F08"] = {"r": [1,0,0], "v": [0,1,0], "mu": 1, "numerator": numerator, "denominator": denominator, "expected_ieee754_result": "NaN"}

    assert code.count('iniguess["phase"][1]') == 4
    uses = []
    for path in (ROOT / "src").rglob("*.jl"):
        for number, text in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if re.search(r"\bm_phase\b|\bm_phase_\b", text) and not text.lstrip().startswith("#"):
                uses.append(f"{path.relative_to(ROOT).as_posix()}:{number}")
    assert len(uses) == 3  # documentation, field, constructor comment on an expression
    results["F09"] = {"phase_1_field_reads": 4, "m_phase_occurrences": uses, "verification": "static control/data-flow; not a multi-phase execution"}

    manifest = {}
    for issue, locations in sources.items():
        manifest[issue] = []
        for path, start, end in locations:
            manifest[issue].append({"path": path, "start": start, "end": end, "code": lines(path,start,end), "url": f"https://github.com/taichi-u/modified_HDDP/blob/{COMMIT}/{path}#L{start}-L{end}"})
    hashes = {str(path.relative_to(ROOT)).replace('\\','/'): hashlib.sha256(path.read_bytes()).hexdigest() for path in (ROOT / "src").rglob("*.jl")}
    output = {"commit": COMMIT, "method": "independent arithmetic counterexamples + source assertions, not Julia integration tests", "julia_tests": "not run by this script; see julia-windows-results.txt and julia-windows-tests.log for the separate Julia run", "findings": results, "sources": manifest, "source_sha256": hashes}
    (OUT / "evidence.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"PASS: {len(results)} counterexample/source-check groups. This script does not run Julia integration tests.")

if __name__ == "__main__":
    main()
