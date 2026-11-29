"""
integration_checks.py -- checks run when Experiment 10 was integrated (2026-11-29).

Independent routes to the delivered claims, separate from the package's audit_experiment.py:

  B1  every completed boundary count, recounted by Experiment 05's exact contraction (a different
      elimination order, modular arithmetic and Chinese remaindering); every UNSAT label rechecked
      by Experiment 06's DPLL; every recorded witness rechecked against its clauses
  B2  frontier size against Experiment 05's elimination width on the same formulas
  S1  the shadow census rebuilt from discrete Fourier transforms instead of polynomial division
  S2  spectral (maximum clique of the shadow graph) against tiling (exact cover), with separate
      code, on every subset of Z_8 and Z_12 and on 3,000 seeded subsets of Z_16
  S3  the two highlighted unrealizable signatures, and the cheap filters never rejecting a realized pair
  A1  the seam matrices' characteristic polynomials and the quintic, by exact integer arithmetic
  G1  the labelled gluing collision

    python experiments/10_boundaries_shadows/integration_checks.py   ->  integration_checks.json
"""

from __future__ import annotations

import cmath
import importlib.util
import itertools
import json
import math
import random
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP / "05_counting_jewels"))
import counting  # noqa: E402

_spec = importlib.util.spec_from_file_location("hybrid10", EXP / "06_black_swan_hybrid" / "run_hybrid.py")
_hybrid = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _hybrid
_spec.loader.exec_module(_hybrid)


def satisfies(clauses, bits):
    return all(any((l > 0) == bool(bits[abs(l) - 1]) for l in c) for c in clauses)


def b1_b2_boundary():
    data = json.loads((HERE / "boundary_results.json").read_text())
    by_id = {d["id"]: d for d in data["dataset"]}
    recount, labels, witnesses, widths = [], [], 0, []
    seen = set()
    for run in data["runs"]:
        inst = by_id[run["instance"]]
        n, clauses = inst["n"], [tuple(c) for c in inst["clauses"]]
        if run["status"] == "SAT":
            assert satisfies(clauses, run["witness"]), "recorded witness fails"
            witnesses += 1
        if inst["id"] in seen:
            continue
        seen.add(inst["id"])
        statuses = {r["status"] for r in data["runs"] if r["instance"] == inst["id"]}
        counts = {int(r["count_decimal"]) for r in data["runs"] if r["instance"] == inst["id"] and r["status"] in ("SAT", "UNSAT")}
        exact = counting.energy_polynomial(n, clauses, L=1)
        N0 = int(exact["N"][0])
        widths.append({"instance": inst["id"], "family": inst["family"], "n": n,
                       "elimination_width": exact["width"],
                       "frontier_by_order": {r["order_name"]: [r["stats"]["maximum_frontier"], r["status"]]
                                             for r in data["runs"] if r["instance"] == inst["id"]}})
        recount.append({"instance": inst["id"], "family": inst["family"], "n": n, "exact_count": str(N0),
                         "frontier_counts": sorted(str(c) for c in counts), "statuses": sorted(statuses),
                         "agree": all(c == N0 for c in counts)})
        if N0 == 0 or "UNSAT" in statuses:
            lab = _hybrid.dpll(n, clauses, node_cap=10 ** 6)["status"]
            labels.append({"instance": inst["id"], "exact_count": N0, "dpll": lab, "frontier_statuses": sorted(statuses),
                           "agree": (lab == "UNSAT") == (N0 == 0) and (("UNSAT" in statuses) <= (N0 == 0))})
    return {
        "B1_counts": {"formulas": len(recount), "all_completed_counts_agree": all(r["agree"] for r in recount),
                      "formulas_left_unknown_by_every_order": [r["instance"] for r in recount if r["statuses"] == ["UNKNOWN"]],
                      "witnesses_checked": witnesses, "unsat_checks": labels, "rows": recount},
        "B2_frontier_vs_elimination_width": widths,
    }


def s1_census():
    data = json.loads((HERE / "shadow_results.json").read_text())
    out, ok = {}, True
    realized_sets = {}
    for census in data["censuses"]:
        N = census["N"]
        divs = [d for d in range(2, N + 1) if N % d == 0]
        realized = set()
        for mask in range(1, 2 ** N):
            a = np.array([(mask >> i) & 1 for i in range(N)], dtype=float)
            F = np.fft.fft(a)                       # F[j] = A(exp(-2 pi i j / N))
            shadow = frozenset(d for d in divs if abs(F[N // d]) < 1e-9)
            realized.add((bin(mask).count("1"), shadow))
        realized_sets[N] = realized
        quoted = census["realized_pairs"]
        out[f"Z_{N}"] = {"realized_pairs_fft": len(realized), "readme": quoted}
        ok &= len(realized) == quoted
    out["ok"] = bool(ok)
    return out, realized_sets


def shadow_of(N, subset):
    F = np.fft.fft(np.bincount(list(subset), minlength=N).astype(float))
    return frozenset(d for d in range(2, N + 1) if N % d == 0 and abs(F[N // d]) < 1e-9)


def spectral(N, A):
    S = shadow_of(N, A)
    k = len(A)
    nodes = list(range(N))
    adj = {x: {y for y in nodes if y != x and N // math.gcd((x - y) % N, N) in S} for x in nodes}
    best = 0

    def grow(clique, cands):
        nonlocal best
        best = max(best, len(clique))
        if best >= k:
            return
        for v in sorted(cands):
            if len(clique) + len(cands) <= best:
                return
            grow(clique + [v], cands & adj[v])
            cands = cands - {v}
    grow([0], adj[0])                                  # translation invariance: some maximum clique contains 0
    return best == k


def tiles(N, A):
    k = len(A)
    if N % k:
        return False
    A = sorted(A)
    covered = [False] * N

    def place(count):
        if count == N:
            return True
        x = covered.index(False)
        for a in A:                                    # x must be covered by some translate t + a
            t = (x - a) % N
            cells = [(t + b) % N for b in A]
            if all(not covered[c] for c in cells):
                for c in cells:
                    covered[c] = True
                if place(count + k):
                    return True
                for c in cells:
                    covered[c] = False
        return False
    return place(0)


def s2_fuglede_controls():
    rng = random.Random(2026112910)
    res = {}
    for N, sample in ((8, None), (12, None), (16, 3000)):
        masks = range(1, 2 ** N) if sample is None else rng.sample(range(1, 2 ** N), sample)
        agree = spec_count = tile_count = total = 0
        for mask in masks:
            A = [i for i in range(N) if mask >> i & 1]
            s, t = spectral(N, A), tiles(N, A)
            agree += s == t
            spec_count += s
            tile_count += t
            total += 1
        res[f"Z_{N}"] = {"subsets": total, "spectral": spec_count, "tiles": tile_count, "agree": agree == total}
    res["ok"] = all(v["agree"] for v in res.values())
    return res


def s3_cases(realized):
    # Z_12, k = 3: sets with the order-6 zero always also have the order-3 zero
    z12 = [A for A in itertools.combinations(range(12), 3) if 6 in shadow_of(12, A)]
    z12_with_3 = sum(1 for A in z12 if 3 in shadow_of(12, A))
    # Z_8, k = 2: no pair has an empty shadow
    z8 = [shadow_of(8, A) for A in itertools.combinations(range(8), 2)]
    # cheap filters 1 and 2 never reject a realized pair
    def passes(N, k, S):
        prod = 1
        for d in S:
            for p in (2, 3, 5, 7, 11, 13):
                q = p
                while q <= d:
                    if q == d:
                        prod *= p
                    q *= p
        phi = lambda d: sum(1 for j in range(1, d + 1) if math.gcd(j, d) == 1)
        s = N - sum(phi(d) for d in S)
        return k % prod == 0 and k * s >= N
    rejected_realized = [(N, k, sorted(S)) for N, pairs in realized.items() for k, S in pairs if not passes(N, k, S)]
    return {"Z12_k3_with_order6_zero": len(z12), "of_which_also_order3": z12_with_3,
            "Z12_k3_exact_shadow_6_realized": (3, frozenset({6})) in realized[12],
            "Z8_k2_pairs": len(z8), "Z8_k2_with_empty_shadow": sum(1 for S in z8 if not S),
            "Z8_k2_orders_common_to_all_pairs": sorted(set.intersection(*[set(S) for S in z8])),
            "filters_1_2_reject_a_realized_pair": rejected_realized,
            "ok": len(z12) == 16 and z12_with_3 == 16 and not any(not S for S in z8) and not rejected_realized}


def charpoly(M):
    """Exact characteristic polynomial det(qI - M) by the Faddeev-LeVerrier recursion (descending coefficients)."""
    n = len(M)
    M = [[Fraction(x) for x in row] for row in M]
    coeffs = [Fraction(1)]
    Mk = [[Fraction(0)] * n for _ in range(n)]
    I = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        Mk = [[sum(M[i][t] * (Mk[t][j] + coeffs[-1] * I[t][j]) for t in range(n)) for j in range(n)] for i in range(n)]
        c = -sum(Mk[i][i] for i in range(n)) / k
        coeffs.append(c)
    return [int(c) for c in coeffs]


def a1_seams():
    arcs = charpoly([[0, 2, 1], [1, 1, 1], [1, 4, 2]])
    bulk = charpoly([[7, 1], [6, 1]])
    def mul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out
    quintic = mul(mul([1, -1], [1, -8, 1]), [1, -4, -1])
    phi = (1 + 5 ** 0.5) / 2
    return {"three_arc_charpoly": arcs, "expected_(q+1)(q^2-4q-1)": mul([1, 1], [1, -4, -1]),
            "bulk_charpoly": bulk, "quintic": quintic,
            "dominant_arc_root": 2 + 5 ** 0.5, "phi_cubed": phi ** 3,
            "ok": arcs == mul([1, 1], [1, -4, -1]) and bulk == [1, -8, 1] and quintic == [1, -13, 44, -28, -5, 1]}


def g1_gluing():
    right = [1, 0]
    left_a, left_b = [1, 0], [0, 1]
    power = lambda v: sorted(abs(sum(v[b] * (-1) ** (b * j) for b in range(2))) ** 2 for j in range(2))
    return {"same_total": sum(left_a) == sum(left_b), "same_histogram": sorted(left_a) == sorted(left_b),
            "same_power_spectrum": power(left_a) == power(left_b),
            "glued": [sum(l * r for l, r in zip(left_a, right)), sum(l * r for l, r in zip(left_b, right))]}


def main():
    out = {}
    bd = b1_b2_boundary()
    out.update(bd)
    out["S1_census_by_fft"], realized = s1_census()
    out["S2_spectral_vs_tiling"] = s2_fuglede_controls()
    out["S3_cases_and_filters"] = s3_cases(realized)
    out["A1_seam_algebra"] = a1_seams()
    out["G1_gluing"] = g1_gluing()
    (HERE / "integration_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    for k, v in out.items():
        print(k, json.dumps(v)[:500])


if __name__ == "__main__":
    main()
