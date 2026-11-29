"""
integration_checks.py -- checks run when Experiment 09 was integrated (2026-11-29).

Independent routes to the delivered claims, kept separate from the package's own audit_spectral.py:

  C1  every stored sample point of the 48 recorded example cases lies on its synthetic surface,
      checked with NumPy's Legendre class instead of the package's recurrence; the sphere is
      refitted through the normal equations instead of lstsq
  C2  the README's error tables, re-aggregated from the 384 + 96 per-assay records
  C3  the tiling energy ratios, from eigenvalues of each saved adjacency graph
  C4  the Legendre mean, variance and gradient-energy identities, by mpmath quadrature
  C5  the delay table, recounted, with exact paired (McNemar) tests against unit weights
  C6  a bridge to Experiment 07: on the cube {0,1}^n, Walsh characters are the Laplacian's
      eigenvectors, so a CNF energy's Dirichlet energy weights each level by 2k
  C7  the reference's one-sided-cap example, simulated with the same algebraic fit

    python experiments/09_spectral_crystals/integration_checks.py   ->  integration_checks.json
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial import Legendre

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "07_fourier_levels"))
sys.path.insert(0, str(ROOT / "experiments" / "05_counting_jewels"))

R0 = 50.0
README_TABLE = {  # mean absolute error of the radial SD estimate, from the delivered README
    12: {"latitude_longitude": 0.179, "fibonacci": 0.156, "random": 0.140, "adaptive_observed": 0.127},
    40: {"latitude_longitude": 0.081, "fibonacci": 0.059, "random": 0.077, "adaptive_observed": 0.081},
    200: {"latitude_longitude": 0.025, "fibonacci": 0.020, "random": 0.038, "adaptive_observed": 0.069},
}
README_ODD = {(3, "latitude_longitude"): 0.851, (13, "latitude_longitude"): 1.528,
              (3, "fibonacci"): 0.355, (13, "fibonacci"): 0.872}
README_TILING = {"hat": 118.54, "pinwheel": 2159.48, "square": 135.65}
README_DELAY = {"unit_weights": 13, "memory_lag_0": 17, "memory_lag_1": 19, "memory_lag_4": 17, "memory_lag_16": 20}


def c1_surfaces_and_refits():
    data = json.loads((HERE / "crystal_results.json").read_text())
    worst_surface = worst_center = worst_radius = worst_sd = 0.0
    cases = 0
    for ex in data["sphere_examples"]:
        ell, axis = ex["degree"], np.array(ex["axis"], dtype=float)
        P = Legendre.basis(ell)
        for case in ex["cases"]:
            pts = np.array(case["sample_points"], dtype=float)
            r = np.linalg.norm(pts, axis=1)
            u = pts / r[:, None]
            delta_expected = math.sqrt(2 * ell + 1) * P(u @ axis)
            worst_surface = max(worst_surface, float(np.max(np.abs((r - R0) - delta_expected))))
            # algebraic sphere through the normal equations: |p|^2 = 2 c.p + k
            A = np.column_stack((2 * pts, np.ones(len(pts))))
            sol = np.linalg.solve(A.T @ A, A.T @ np.sum(pts * pts, axis=1))
            c = sol[:3]
            radius = float(np.sqrt(np.mean(np.sum((pts - c) ** 2, axis=1))))
            worst_center = max(worst_center, float(np.max(np.abs(c - np.array(case["fitted_center"])))))
            worst_radius = max(worst_radius, abs(radius - case["fitted_radius"]))
            worst_sd = max(worst_sd, abs(float(np.std(r - R0, ddof=1)) - case["raw_sigma"]))
            cases += 1
    return {"cases": cases,
            "max_surface_error_mm": worst_surface,
            "max_center_difference_mm": worst_center,
            "max_radius_difference_mm": worst_radius,
            "max_radial_sd_difference_mm": worst_sd,
            "ok": worst_surface < 1e-9 and worst_center < 1e-6 and worst_radius < 1e-6 and worst_sd < 1e-9}


def c2_tables():
    data = json.loads((HERE / "crystal_results.json").read_text())
    groups = defaultdict(list)
    for run in data["sphere_runs"]:
        groups[(run["samples"], run["method"])].append(run["radial_sd_absolute_error"])
    table, mismatches = {}, []
    for n, row in README_TABLE.items():
        table[n] = {}
        for method, quoted in row.items():
            vals = groups[(n, method)]
            got = sum(vals) / len(vals)
            table[n][method] = {"shapes": len(vals), "mean_abs_error": round(got, 4), "readme": quoted}
            if len(vals) != 32 or abs(got - quoted) > 0.0005 + 1e-12:
                mismatches.append((n, method, got, quoted))
    odd = defaultdict(list)
    for run in data["odd_control_runs"]:
        if run["samples"] == 12:
            odd[(run["degree"], run["method"])].append(run["center_error"])
    odd_table = {}
    for key, quoted in README_ODD.items():
        got = sum(odd[key]) / len(odd[key])
        odd_table[f"degree {key[0]}, {key[1]}"] = {"mean_center_error_mm": round(got, 4), "readme": quoted}
        if abs(got - quoted) > 0.0005 + 1e-12:
            mismatches.append((key, got, quoted))
    return {"main_study": table, "odd_control_12_points": odd_table,
            "assays": len(data["sphere_runs"]) + len(data["odd_control_runs"]),
            "mismatches": mismatches, "ok": not mismatches}


def c3_tiling():
    templates = json.loads((ROOT / "experiments" / "03_golden_sweep" / "tiling_templates.json").read_text())
    out, ok = {}, True
    for name, quoted in README_TILING.items():
        nb = templates[name]["neighbors"]
        n = len(nb)
        L = np.zeros((n, n))
        for i, row in enumerate(nb):
            for j in row:
                L[i, j] -= 1
                L[i, i] += 1
        assert np.allclose(L, L.T), "adjacency must be symmetric"
        ev = np.linalg.eigvalsh(L)
        positive = ev[ev > 1e-9]
        ratio = float(positive[-1] / positive[0])
        out[name] = {"vertices": n, "components": int(np.sum(ev < 1e-9)), "lambda_low": float(positive[0]),
                     "lambda_high": float(positive[-1]), "ratio": round(ratio, 2), "readme": quoted}
        ok &= abs(ratio - quoted) < 0.006
    out["ok"] = bool(ok)
    return out


def c4_legendre():
    mp.mp.dps = 40
    rows, ok = {}, True
    for ell in (2, 3, 6, 12, 13, 24):
        f = lambda x: mp.sqrt(2 * ell + 1) * mp.legendre(ell, x)
        mean = mp.quad(f, [-1, 0, 1]) / 2
        var = mp.quad(lambda x: f(x) ** 2, [-1, 0, 1]) / 2
        # surface gradient energy of a zonal field g(cos t): mean of (1 - x^2) g'(x)^2 over x in [-1, 1]
        grad = mp.quad(lambda x: (1 - x * x) * mp.diff(f, x) ** 2, [-1, 0, 1]) / 2
        rows[ell] = {"mean": float(mean), "variance": float(var), "gradient_energy": float(grad),
                     "ell(ell+1)": ell * (ell + 1)}
        ok &= abs(mean) < 1e-25 and abs(var - 1) < 1e-25 and abs(grad - ell * (ell + 1)) < 1e-20
    rows["ok"] = bool(ok)
    return rows


def c5_delay():
    data = json.loads((HERE / "delay_results.json").read_text())
    runs = data["runs"]
    status = {(r["instance"], r["start"], r["configuration"]): r["status"] for r in runs}
    counts = {c: sum(1 for r in runs if r["configuration"] == c and r["status"] == "SAT") for c in README_DELAY}
    tests = {}
    for c in README_DELAY:
        if c == "unit_weights":
            continue
        pairs = {(i, s) for (i, s, cc) in status if cc == c}
        b = sum(1 for p in pairs if status[p + (c,)] == "SAT" and status[p + ("unit_weights",)] != "SAT")
        a = sum(1 for p in pairs if status[p + (c,)] != "SAT" and status[p + ("unit_weights",)] == "SAT")
        k, m = min(a, b), a + b
        p_two = min(1.0, 2 * sum(math.comb(m, j) for j in range(k + 1)) / 2 ** m) if m else 1.0
        tests[c] = {"solved_only_with_memory": b, "solved_only_with_unit_weights": a, "exact_McNemar_p_two_sided": round(p_two, 4)}
    pooled = sum(t["solved_only_with_memory"] for t in tests.values()), sum(t["solved_only_with_unit_weights"] for t in tests.values())
    return {"SAT_counts": counts, "readme": README_DELAY, "counts_match": counts == README_DELAY,
            "paired_tests_against_unit_weights": tests,
            "note": "Each memory configuration is tested once against unit weights on the same 26 (formula, start) pairs; with four comparisons, a Bonferroni threshold would be 0.0125.",
            "discordant_pairs_all_memory_configurations": {"memory_only": pooled[0], "unit_only": pooled[1]}}


def c6_bridge_to_experiment07():
    import levels as lv
    from formulas import planted_3xor, random_3sat
    # identity check by brute force on a small formula
    n = 10
    clauses = random_3sat(n, 43, 5)[0]
    E = lv.energy_vector(n, clauses)
    idx = np.arange(2 ** n)
    J = sum(float(np.sum((E - E[idx ^ (1 << i)]) ** 2)) for i in range(n)) / 2
    coef = lv.coefficients(clauses)
    predicted = 2 ** n * sum(2 * len(S) * c * c for S, c in coef.items() if S)
    identity_error = abs(J - predicted)
    # mean level = J / (2 * 2^n * Var): at most 3 for 3-CNF, with equality only when all variance is on level 3
    families = {}
    for label, maker in (("planted (q = 1)", lambda s: lv.hidden_3sat(200, 852, s, "q", 1.0)[0]),
                         ("golden-hidden (q = 1/phi)", lambda s: lv.hidden_3sat(200, 852, s, "q", lv.Q_GOLDEN)[0]),
                         ("two-hidden", lambda s: lv.hidden_3sat(200, 852, s, "two")[0]),
                         ("random 3-SAT, alpha = 4.26", lambda s: random_3sat(200, 852, s)[0]),
                         ("planted 3-XOR", lambda s: planted_3xor(200, 200, s)[1])):
        vals = []
        for s in range(10):
            w = lv.level_weights(lv.coefficients(maker(30_000 + s)))
            vals.append(sum(k * v for k, v in w.items()) / sum(w.values()))
        families[label] = round(sum(vals) / len(vals), 4)
    return {"identity": "sum over cube edges of (E(x) - E(x xor e_i))^2 = 2^n * sum_S 2|S| Ehat(S)^2",
            "brute_force_check_n10": {"J": J, "predicted": predicted, "abs_error": identity_error},
            "mean_spectral_level_n200": families,
            "ok": identity_error < 1e-6 * max(1.0, J)}


def c7_one_sided_caps():
    """The reference's one-sided-cap example reads large. Simulate the same algebraic fit on caps."""
    rng = np.random.default_rng(2026112911)
    rows = []
    for half_angle in (30, 45, 60):
        for noise in (0.1, 0.5):
            radii, shifts = [], []
            for _ in range(200):
                z = rng.uniform(math.cos(math.radians(half_angle)), 1, 130)
                phi = rng.uniform(0, 2 * math.pi, 130)
                u = np.column_stack((np.sqrt(1 - z * z) * np.cos(phi), np.sqrt(1 - z * z) * np.sin(phi), z))
                pts = (R0 + noise * rng.normal(size=130))[:, None] * u
                A = np.column_stack((2 * pts, np.ones(len(pts))))
                c = np.linalg.lstsq(A, np.sum(pts * pts, axis=1), rcond=None)[0][:3]
                radii.append(float(np.sqrt(np.mean(np.sum((pts - c) ** 2, axis=1)))))
                shifts.append(float(c[2]))
            rows.append({"cap_half_angle_deg": half_angle, "radial_noise_mm": noise, "points": 130, "trials": 200,
                         "mean_fitted_radius_mm": round(float(np.mean(radii)), 3),
                         "mean_center_shift_toward_cap_mm": round(float(np.mean(shifts)), 3)})
    return {"true_radius_mm": R0, "rows": rows,
            "all_read_small": all(r["mean_fitted_radius_mm"] < R0 for r in rows),
            "note": "The algebraic fit with an RMS radius reads one-sided caps small, the known short-arc bias of algebraic fits; the reference's example reads large."}


def main():
    out = {}
    for name, fn in (("C1_surfaces_and_refits", c1_surfaces_and_refits), ("C2_tables", c2_tables),
                     ("C3_tiling_ratios", c3_tiling), ("C4_legendre_identities", c4_legendre),
                     ("C5_delay_table", c5_delay), ("C6_bridge_to_experiment07", c6_bridge_to_experiment07),
                     ("C7_one_sided_caps", c7_one_sided_caps)):
        out[name] = fn()
        print(name, json.dumps(out[name])[:400])
    (HERE / "integration_checks.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
