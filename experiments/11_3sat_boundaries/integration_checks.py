"""
integration_checks.py -- checks run when Experiment 11 was integrated (2026-12-04).

Experiment 11 is four packages delivered for the Fang & Fox Lemma Office as Black Swan methods
experiments. These checks reach their claims by independent routes, with Black Swan's own tools.
Package code is used only to build instances (the DIMACS files, tree_flowers, the selector encoding)
and, in T1-T3, as the method under test.

  K1  model counts by Experiment 05's exact contraction: the affine package's four DIMACS inputs, the
      branching package's UNKNOWN example, twelve disjoint clauses, and the tree-of-flowers controls up
      to 1,537 variables against their recurrence. Zero counts are confirmed by Experiment 06's DPLL up to
      100 variables; above that the exact count is the certificate, and DPLL's node count on the bad-leaf trees
      (capped at 200,000) is recorded as a control: it has no component splitting.
  K2  Experiment 06's XOR kernel on the affine inputs: the odd tetrahedron's 0 = 1 certificate, kernel
      dimensions 3 and 41, and the counting lemma #F = 2^(k-r) sum_s [H(s)] rebuilt from the kernel basis
      that Experiment 06 returns
  K3  Experiment 07's Walsh levels and the signed Gram matrix: the even and odd tetrahedra agree on both
      and have 8 and 0 models
  K4  Experiment 10's boundary table on the tilings package's grid formula: F_(h+2) entries at every
      straight column cut, which the package's full-rank theorem makes the least any exact summary can
      keep there; grid counts against a transfer matrix and OEIS A006506
  T1  tripwire, backdoor sweep: the hitting-set budget of unplanted random 3-SAT at alpha = 4.26, by
      integer programming, against n; the package's own search agrees on small formulas
  T2  tripwire, combined jewel solver: smallest deciding depth and branch nodes on UNSAT threshold
      formulas, beside Experiment 06's DPLL nodes
  T3  tripwire, parity methods: residual rank for the affine counter and parity rank of the selector
      encoding for the closure solver, on the same formulas; within its rank cap a method must answer
      UNSAT, as DPLL does, and above it UNKNOWN

    python experiments/11_3sat_boundaries/integration_checks.py   ->  integration_checks.json

The JSON is rewritten after every section ("finished": false until the last one), so a slow step
never costs the rest. Progress and timings go to standard output only; the JSON has no timings.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import signal
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
TIL = HERE / "3sat-boundary-tilings"
BRA = HERE / "3sat-boundary-branching"
AFF = HERE / "3sat-affine-boundary"
PLA = HERE / "3sat-planar-holomorphic"
for folder in ("05_counting_jewels", "06_black_swan_hybrid", "07_fourier_levels", "10_boundaries_shadows"):
    sys.path.insert(0, str(EXP / folder))
import counting  # noqa: E402
import formulas  # noqa: E402
import levels  # noqa: E402
import xor_kernel  # noqa: E402
from boundary_dp import frontier_count  # noqa: E402

_spec = importlib.util.spec_from_file_location("hybrid11", EXP / "06_black_swan_hybrid" / "run_hybrid.py")
_hybrid = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _hybrid
_spec.loader.exec_module(_hybrid)

for folder in (BRA, TIL, AFF, PLA):          # appended: Black Swan's modules win any name clash
    sys.path.append(str(folder))
import affine_sat  # noqa: E402
from closure_parity import decide_closures  # noqa: E402
from jewel_solver import decide as jewel_decide  # noqa: E402
from run_adaptive import root_counts, tree_flowers  # noqa: E402
from symbolic_boundary import decide as backdoor_decide, selector_encoding  # noqa: E402

ALPHA = 4.26


def read_cnf(path):
    """Plain DIMACS reader, separate from the packages' own."""
    n, clauses = None, []
    for line in Path(path).read_text().splitlines():
        t = line.split()
        if not t or t[0] in ("c", "%"):
            continue
        if t[0] == "p":
            n = int(t[2])
            continue
        lits = [int(x) for x in t]
        assert lits[-1] == 0
        clauses.append(tuple(lits[:-1]))
    return n, clauses


def satisfied_by_bits(clause, bits):
    return any(((bits >> (abs(l) - 1)) & 1) == (l > 0) for l in clause)


def dpll_status(n, clauses):
    return _hybrid.dpll(n, clauses, node_cap=10 ** 7)["status"]


# ---------------------------------------------------------------------------
# K1  counts
# ---------------------------------------------------------------------------
DPLL_CONFIRM_MAX = 100   # Experiment 06's DPLL has no component splitting and thrashes on the larger trees of flowers


def k1_counts():
    rows = []

    def record(name, n, clauses, expected=None):
        exact = counting.count_solutions(n, clauses)
        row = {"instance": name, "variables": n, "clauses": len(clauses), "exp05_count": str(exact)}
        if expected is not None:
            row["expected"] = str(expected)
            row["agree"] = exact == expected
        if exact == 0 and n <= DPLL_CONFIRM_MAX:
            row["exp06_dpll"] = dpll_status(n, clauses)
            row["agree"] = row.get("agree", True) and row["exp06_dpll"] == "UNSAT"
        elif exact == 0:
            row["exp06_dpll"] = "not run: the exact count is the certificate"
        rows.append(row)
        return exact

    for name, want in (("tetrahedron_even", 8), ("tetrahedron_odd", 0),
                       ("prism_mixed", 7 * 2 ** 38), ("correlated", 48)):
        record(f"3sat-affine-boundary/{name}.cnf", *read_cnf(AFF / f"{name}.cnf"), want)
    n, cl = read_cnf(BRA / "default_unknown.cnf")
    count = record("3sat-boundary-branching/default_unknown.cnf", n, cl)
    rows[-1]["exp06_dpll"] = dpll_status(n, cl)
    rows[-1]["note"] = "the combined jewel solver returns UNKNOWN on it at depth 4 (replayed)"
    rows[-1]["agree"] = (count > 0) == (rows[-1]["exp06_dpll"] == "SAT")
    record("twelve disjoint positive clauses", 36, [(3 * i + 1, 3 * i + 2, 3 * i + 3) for i in range(12)], 7 ** 12)
    for height in (0, 2, 4, 6, 8):
        for bad in (False, True):
            clauses, meta = tree_flowers(height, bad)
            zero, one = root_counts(height)
            binary = 2 * ((1 << height) - 1) + (4 if bad else 0)
            want = 0 if bad else (zero + one) * 2 ** binary
            record(f"tree of flowers, height {height}{', bad leaf' if bad else ''}", meta["variables"], clauses, want)
    largest = max(int(r["exp05_count"]) for r in rows)
    # A control for the branching package: plain DPLL on the bad-leaf trees, capped (observed growth only).
    thrash = []
    for height in (2, 4, 6):
        clauses, meta = tree_flowers(height, True)
        r = _hybrid.dpll(meta["variables"], clauses, node_cap=200_000)
        thrash.append({"height": height, "variables": meta["variables"], "status": r["status"], "dpll_nodes": r["dpll_nodes"]})
    return {"rows": rows, "largest_count_bits": largest.bit_length(),
            "default_unknown_count": str(count), "dpll_on_bad_trees_cap_200000": thrash,
            "ok": all(r.get("agree", True) for r in rows)}


# ---------------------------------------------------------------------------
# K2  Experiment 06's XOR kernel and the counting lemma
# ---------------------------------------------------------------------------
def gf2_basis(vectors):
    """Reduced basis with distinct leading bits, kept in decreasing order."""
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis = sorted(basis + [v], reverse=True)
    return basis


def gf2_span(vectors):
    basis = gf2_basis(vectors)
    span = {0}
    for b in basis:
        span |= {s ^ b for s in span}
    return len(basis), span


def k2_xor_kernel():
    out = {}
    for name, want in (("tetrahedron_even", 8), ("tetrahedron_odd", 0),
                       ("prism_mixed", 7 * 2 ** 38), ("correlated", 48)):
        n, clauses = read_cnf(AFF / f"{name}.cnf")
        r = xor_kernel.analyze_cnf(n, clauses)
        xor_kernel.verify_result(n, clauses, r)
        row = {"status": r["status"], "equations": r["metadata"]["detected_equations"], "rank": r["rank"],
               "nullity": r["nullity"], "residual_clauses": len(r["uncovered_clauses"])}
        if r["status"] == "UNSAT":
            row["certificate_rows"] = bin(r["certificate"]["combination"]).count("1")
            row["count"] = "0"
        else:
            residual = [clauses[i] for i in r["uncovered_clauses"]]
            visible = sorted({abs(l) - 1 for c in residual for l in c})
            project = lambda x: sum(((x >> b) & 1) << j for j, b in enumerate(visible))
            rank, span = gf2_span([project(v) for v in r["nullspace_basis"]])
            base = project(r["particular_solution"])
            image = {base ^ s for s in span}
            local = [tuple((1 if l > 0 else -1) * (visible.index(abs(l) - 1) + 1) for l in c) for c in residual]
            passing = sum(all(satisfied_by_bits(c, s) for c in local) for s in image)
            row.update(projected_rank=rank, representatives=len(image), passing=passing,
                       count=str(passing * 2 ** (r["nullity"] - rank)))
        row["expected"] = str(want)
        row["agree"] = row["count"] == str(want)
        out[name] = row
    out["ok"] = all(v["agree"] for v in out.values() if isinstance(v, dict))
    return out


# ---------------------------------------------------------------------------
# K3  Walsh levels and the signed Gram matrix
# ---------------------------------------------------------------------------
def k3_levels_gram():
    out = {}
    for name in ("tetrahedron_even", "tetrahedron_odd"):
        n, clauses = read_cnf(AFF / f"{name}.cnf")
        coef = levels.coefficients(clauses)
        weights = {k: v for k, v in sorted(levels.level_weights(coef).items()) if v}
        L = np.zeros((len(clauses), n), dtype=int)
        for i, c in enumerate(clauses):
            for l in c:
                L[i, abs(l) - 1] = 1 if l > 0 else -1
        gram = (L.T @ L).tolist()
        out[name] = {"level_weights": weights, "level1_hint_zero": not np.any(levels.level1_vector(coef, n)),
                     "gram_is_8I": gram == (8 * np.eye(n, dtype=int)).tolist(),
                     "models": counting.count_solutions(n, clauses)}
    e, o = out["tetrahedron_even"], out["tetrahedron_odd"]
    out["ok"] = (e["level_weights"] == o["level_weights"] and set(e["level_weights"]) == {3}
                 and e["level1_hint_zero"] and o["level1_hint_zero"] and e["gram_is_8I"] and o["gram_is_8I"]
                 and (e["models"], o["models"]) == (8, 0))
    return out


# ---------------------------------------------------------------------------
# K4  Experiment 10's table on the straight grid seam
# ---------------------------------------------------------------------------
def grid_formula(h, w):
    """Vertex cover of the h x w grid, each edge as two strict clauses with a fresh guard."""
    vid = lambda i, j: i * w + j + 1
    clauses, guard, closing = [], h * w, {}
    for i in range(h):
        for j in range(w):
            for a in ((i, j - 1), (i - 1, j)):
                if a[0] >= 0 and a[1] >= 0:
                    guard += 1
                    u, v = vid(*a), vid(i, j)
                    clauses += [(u, v, guard), (u, v, -guard)]
                    closing.setdefault((i, j), []).append(guard)
    order, column_ends = [], []
    for j in range(w):                       # column-major, each vertex followed by the guards it closes
        for i in range(h):
            order.append(vid(i, j))
            order += closing.get((i, j), [])
        column_ends.append(len(order))
    return guard, clauses, order, column_ends, guard - h * w


def independent_sets(h, w):
    masks = [m for m in range(1 << h) if not m & (m >> 1)]
    ways = {m: 1 for m in masks}
    for _ in range(w - 1):
        ways = {b: sum(c for a, c in ways.items() if not a & b) for b in masks}
    return sum(ways.values())


def fib(k):
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a + b
    return a


A006506 = {1: 2, 2: 7, 3: 63, 4: 1234, 5: 55447, 6: 5598861, 7: 1280128950}


def k4_grid_seam():
    rows = []
    for h, w in [(k, k) for k in range(2, 8)] + [(10, 5), (12, 4)]:
        n, clauses, order, ends, edges = grid_formula(h, w)
        res = frontier_count(n, clauses, order=order, state_cap=None)
        cuts = [res["trace"][e - 1]["states"] for e in ends[:-1]]
        frontier_sizes = [res["trace"][e - 1]["frontier_size"] for e in ends[:-1]]
        iset = independent_sets(h, w)
        row = {"grid": f"{h}x{w}", "variables": n, "clauses": len(clauses),
               "straight_cut_states": sorted(set(cuts)), "straight_cut_frontier": sorted(set(frontier_sizes)),
               "F_h+2": fib(h + 2), "peak_states": res["stats"]["peak_states"],
               "count_bits": res["count"].bit_length(),
               "count_equals_2^E_times_independent_sets": res["count"] == 2 ** edges * iset,
               "exp05_agrees": counting.count_solutions(n, clauses) == res["count"]}
        if h == w:
            row["independent_sets"] = iset
            row["A006506"] = A006506[h]
        rows.append(row)
    ok = all(r["straight_cut_states"] == [r["F_h+2"]] and r["straight_cut_frontier"] == [int(r["grid"].split("x")[0])]
             and r["count_equals_2^E_times_independent_sets"] and r["exp05_agrees"]
             and r.get("A006506", r.get("independent_sets")) == r.get("independent_sets") for r in rows)
    return {"rows": rows, "F_42 (40-row seam)": fib(42), "ok": ok}


# ---------------------------------------------------------------------------
# T1-T3  tripwire controls on unplanted random 3-SAT at the threshold
# ---------------------------------------------------------------------------
def threshold_formula(n, seed):
    return formulas.random_3sat(n, round(ALPHA * n), seed=seed)[0]


def transversal(n, clauses):
    A = np.zeros((len(clauses), n))
    for i, c in enumerate(clauses):
        for l in c:
            A[i, abs(l) - 1] = 1
    r = milp(np.ones(n), constraints=LinearConstraint(A, 1, np.inf), integrality=np.ones(n), bounds=Bounds(0, 1))
    return int(round(r.fun))


def transversal_brute(n, clauses):
    masks = [sum(1 << (abs(l) - 1) for l in c) for c in clauses]
    return min(bin(s).count("1") for s in range(1 << n) if all(s & m for m in masks))


def t1_backdoor_budget():
    rows, small = [], []
    for n in (12, 16, 20):
        for s in range(3):
            cl = threshold_formula(n, 11_000 + 100 * n + s)
            tau = transversal(n, cl)
            below = backdoor_decide(cl, budget=tau - 1)["status"]
            at = backdoor_decide(cl, budget=tau)["status"]
            small.append({"n": n, "seed": 11_000 + 100 * n + s, "tau_milp": tau, "tau_brute": transversal_brute(n, cl) if n <= 16 else None,
                          "package_budget_tau_minus_1": below, "package_budget_tau": at, "dpll": dpll_status(n, cl)})
    for n in (20, 30, 40, 50, 60, 80, 100):
        taus = [transversal(n, threshold_formula(n, 11_000 + 100 * n + s)) for s in range(5)]
        rows.append({"n": n, "clauses": round(ALPHA * n), "tau": taus, "tau_over_n": round(statistics.mean(taus) / n, 3)})
    ok = (all(r["tau_brute"] in (None, r["tau_milp"]) and r["package_budget_tau_minus_1"] == "UNKNOWN"
              and r["package_budget_tau"] == r["dpll"] for r in small)
          and all(0.4 <= r["tau_over_n"] <= 0.55 for r in rows))
    return {"small_formulas": small, "rows": rows, "ok": ok}


class _TimeBox(Exception):
    pass


def _alarm(signum, frame):
    raise _TimeBox


def t2_jewel_depth(per_formula_seconds=120):
    signal.signal(signal.SIGALRM, _alarm)
    rows, formulas_used = [], {}
    for n in (20, 30, 40, 50, 60):
        found, s = [], 0
        while len(found) < 5 and s < 60:
            seed = 7_000 + 100 * n + s
            s += 1
            cl = threshold_formula(n, seed)
            dp = _hybrid.dpll(n, cl, node_cap=10 ** 7)
            if dp["status"] != "UNSAT":
                continue
            depth, attempt, t0 = 0, None, time.perf_counter()
            signal.alarm(per_formula_seconds)
            try:
                while True:
                    r = jewel_decide(cl, depth_limit=depth, chart_budget=1)
                    if r["status"] != "UNKNOWN":
                        assert r["status"] == "UNSAT"
                        attempt = r["attempts"][-1]
                        break
                    depth += 1
            except _TimeBox:
                pass
            finally:
                signal.alarm(0)
            found.append({"seed": seed, "deciding_depth": depth if attempt else None, "depth_reached": depth,
                          "branch_nodes": attempt and attempt["branch_nodes"], "calls": attempt and attempt["calls"],
                          "component_splits": attempt and attempt["component_splits"], "dpll_nodes": dp["dpll_nodes"]})
            formulas_used.setdefault(n, []).append(seed)
            print(f"  T2 n={n} seed={seed} depth={found[-1]['deciding_depth']} nodes={found[-1]['branch_nodes']} "
                  f"dpll={dp['dpll_nodes']} ({time.perf_counter() - t0:.1f} s)", flush=True)
        decided = [f for f in found if f["deciding_depth"] is not None]
        rows.append({"n": n, "clauses": round(ALPHA * n), "unsat_formulas": found,
                     "decided_within_time_box": len(decided),
                     "median_branch_nodes": statistics.median(f["branch_nodes"] for f in decided) if decided else None,
                     "median_dpll_nodes": statistics.median(f["dpll_nodes"] for f in found),
                     "deciding_depths": [f["deciding_depth"] for f in found]})
    fit = [r for r in rows if r["median_branch_nodes"]]
    xs = np.array([r["n"] for r in fit], float)
    ys = np.log2([r["median_branch_nodes"] for r in fit])
    slope = float(np.polyfit(xs, ys, 1)[0]) if len(fit) >= 2 else float("nan")
    return {"rows": rows, "time_box_seconds_per_formula": per_formula_seconds,
            "log2_median_branch_nodes_per_variable": round(slope, 4),
            "variables_per_doubling": round(1 / slope, 1) if slope > 0 else None,
            "ok": len(fit) == len(rows) and slope > 0}, formulas_used


AFFINE_CAP, CLOSURE_CAP = 20, 8              # the packages' default rank limits


def t3_parity_ranks(seeds_by_n):
    """The T2 formulas are UNSAT by DPLL: within its cap a method must say UNSAT, above it UNKNOWN."""
    rows = []
    for n, seeds in seeds_by_n.items():
        for seed in seeds[:2]:
            cl = threshold_formula(n, seed)
            aff = affine_sat.count_models(n, cl, rank_limit=AFFINE_CAP)
            triples, binary = selector_encoding(cl)
            total = n + 3 * len(cl)
            rank = len(gf2_basis([sum(1 << (v - 1) for v in t) for t in triples]))
            closure = decide_closures(total, binary, [(t, 1) for t in triples], rank_limit=CLOSURE_CAP)
            rows.append({"n": n, "seed": seed, "affine_residual_rank": aff.get("residual_rank"),
                         "affine_status": aff["status"], "parity_equations": len(triples),
                         "selector_triples_disjoint": len(set().union(*map(set, triples))) == 3 * len(triples),
                         "parity_rank": rank, "closure_status": closure["status"]})
            print(f"  T3 n={n} seed={seed} residual rank={rows[-1]['affine_residual_rank']} ({aff['status']}) "
                  f"parity rank={rank} ({closure['status']})", flush=True)
    expect = lambda rank, cap: "UNKNOWN" if rank > cap else "UNSAT"
    ok = all(r["affine_residual_rank"] == r["n"] and r["affine_status"] == expect(r["n"], AFFINE_CAP)
             and r["selector_triples_disjoint"] and r["parity_rank"] == r["parity_equations"]
             and r["closure_status"] == expect(r["parity_rank"], CLOSURE_CAP) for r in rows)
    return {"rows": rows, "affine_rank_cap": AFFINE_CAP, "closure_rank_cap": CLOSURE_CAP, "ok": ok}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=HERE / "integration_checks.json")
    ap.add_argument("--seconds", type=int, default=120, help="T2 time box per formula")
    args = ap.parse_args()
    out = {}

    def save(finished):
        out["all_ok"] = all(v["ok"] for v in out.values() if isinstance(v, dict)) if finished else None
        out["finished"] = finished
        args.out.write_text(json.dumps(out, indent=2) + "\n")

    used = {}
    sections = [("K1_counts", k1_counts), ("K2_xor_kernel", k2_xor_kernel), ("K3_levels_and_gram", k3_levels_gram),
                ("K4_grid_seam", k4_grid_seam), ("T1_backdoor_budget", t1_backdoor_budget),
                ("T2_jewel_depth", lambda: t2_jewel_depth(args.seconds)), ("T3_parity_ranks", lambda: t3_parity_ranks(used))]
    for name, run in sections:
        t0 = time.perf_counter()
        result = run()
        if name == "T2_jewel_depth":
            result, used = result
        out[name] = result
        save(finished=False)
        print(f"{name}: ok={result['ok']} ({time.perf_counter() - t0:.0f} s)", flush=True)
    save(finished=True)
    for k, v in out.items():
        print(k, json.dumps(v)[:400] if isinstance(v, dict) else v)


if __name__ == "__main__":
    main()
