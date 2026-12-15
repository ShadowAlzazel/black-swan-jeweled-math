"""
integration_checks.py -- checks run when Experiment 12 was integrated (2026-12-15).

Experiment 12 is two Fang & Fox Lemma Office packages (topological transfer, tree discovery) and the
delivered part of a third (the transformation audit). These checks reach the packages' claims by
routes of our own. Package code is used only where it is the method under test (T1).

  K1  the 6 x 5 Kac-Ward control: the full cost distribution of all 2^30 assignments, recomputed by a
      row transfer matrix with polynomial entries (no determinants), against kw_results.json
  K2  the winding sectors: minimum costs on the 60 x 5 and weighted 63 x 5 tori by a column min-plus
      transfer of our own, against the README's table and formula; the transfer itself is checked by
      brute force on small tori
  K3  the three constants: Perrin numbers as counts of maximal independent sets of the cycle C_L (brute
      force), the trace of the length-2-or-3 transfer as their generating polynomial, the imaginary-axis
      trace zeros (numerical), the plastic constant, and the silver-ratio orbit (exact, in Q(sqrt 2))
  K4  the tree-discovery package: its standalone width oracle, and the internal consistency of the
      recorded replay data that cannot be rerun here (the audit stage's code was not delivered)
  T1  tripwire: unplanted random 3-SAT at alpha = 4.26 through the shared-anchor NAE reduction
      (Experiment 11's nae_reduction.py) and a fundamental-cycle repair compiler written here from the
      audit README's description, then the tree package's discover_tree; peak live dimension of the
      full and deferred plans against n
  T2  tripwire: the Euler lower bound on the genus of the same signed pair graphs, and so on the number
      4^g of Kac-Ward sectors a supplied embedding would need

    python experiments/12_topological_repair/integration_checks.py   ->  integration_checks.json

The JSON is rewritten after every section ("finished": false until the last one).
"""

from __future__ import annotations

import json
import math
import random
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
TOPO = HERE / "3sat-topological-transfer"
TREE = HERE / "3sat-tree-discovery"
BRANCH = EXP / "11_3sat_boundaries" / "3sat-boundary-branching"
OUT = HERE / "integration_checks.json"

sys.path.insert(0, str(EXP / "05_counting_jewels"))
import formulas  # noqa: E402

RESULTS: dict = {"finished": False}


def save():
    OUT.write_text(json.dumps(RESULTS, indent=1, sort_keys=True) + "\n")


def load_module(name, path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------- K1: Kac-Ward distribution

def torus_pair_edges(width, height):
    """Square torus edges (u, v, seam mask): u = y*width + x, as in the package's description."""
    edges = []
    for y in range(height):
        for x in range(width):
            u = y * width + x
            edges.append((u, y * width + (x + 1) % width, int(x == width - 1)))
            edges.append((u, ((y + 1) % height) * width + x, int(y == height - 1) << 1))
    return edges


def seam_twisted_costs(width, height, twist):
    """Cost (equal, different) per edge: an edge crossing an odd number of twisted seams prefers equal."""
    return [(u, v, (1, 0) if bin(twist & m).count("1") % 2 else (0, 1))
            for u, v, m in torus_pair_edges(width, height)]


def cost_distribution(width, height, edges):
    """Counts by total cost, by a row-to-row transfer with polynomial entries."""
    rows = 1 << width
    degree = sum(max(c) for _, _, c in edges)
    horizontal = [[0] * rows for _ in range(height)]
    vertical = [np.zeros((rows, rows), dtype=np.int64) for _ in range(height)]
    for u, v, (eq, diff) in edges:
        yu, xu = divmod(u, width)
        yv, xv = divmod(v, width)
        if yu == yv:
            for s in range(rows):
                horizontal[yu][s] += diff if ((s >> xu) ^ (s >> xv)) & 1 else eq
        else:
            for s in range(rows):
                for t in range(rows):
                    vertical[yu][s, t] += diff if ((s >> xu) ^ (t >> xv)) & 1 else eq
    total = np.zeros(degree + 1, dtype=np.int64)
    for first in range(rows):
        poly = np.zeros((rows, degree + 1), dtype=np.int64)
        poly[first, horizontal[0][first]] = 1
        for y in range(1, height):
            new = np.zeros_like(poly)
            for s in range(rows):
                if not poly[s].any():
                    continue
                for t in range(rows):
                    shift = int(vertical[y - 1][s, t]) + horizontal[y][t]
                    new[t, shift:] += poly[s, :degree + 1 - shift]
            poly = new
        for s in range(rows):
            shift = int(vertical[height - 1][s, first])
            total[shift:] += poly[s, :degree + 1 - shift]
    return [int(c) for c in total]


def brute_distribution(width, height, edges):
    degree = sum(max(c) for _, _, c in edges)
    counts = [0] * (degree + 1)
    for a in range(1 << (width * height)):
        counts[sum(c[((a >> u) ^ (a >> v)) & 1] for u, v, c in edges)] += 1
    return counts


def k1():
    small = []
    for w, h, tw in ((3, 3, 0), (3, 3, 3), (4, 3, 1), (3, 4, 2)):
        e = seam_twisted_costs(w, h, tw)
        assert cost_distribution(w, h, e) == brute_distribution(w, h, e)
        small.append([w, h, tw])
    recorded = json.loads((TOPO / "kw_results.json").read_text())["large_control"]
    assert (recorded["width"], recorded["height"], recorded["twist"]) == (6, 5, 3)
    ours = cost_distribution(6, 5, seam_twisted_costs(6, 5, 3))
    theirs = [0] * recorded["offset"] + recorded["counts"]
    ours = ours + [0] * (len(theirs) - len(ours))
    assert ours[:len(theirs)] == theirs, "Kac-Ward distribution differs"
    minimum = next(c for c, k in enumerate(ours) if k)
    assert sum(ours) == 2 ** 30 and minimum == 11 and ours[11] == 4980
    return dict(transfer_vs_brute_force_tori=small, assignments=sum(ours), minimum_cost=minimum,
                minimizers=ours[11], agrees_with_kw_results=True, distinct_costs=sum(1 for k in ours if k))


# ---------------------------------------------------------------- K2: winding sectors

def sector_minimum(length, width, cost, twist):
    """Min-plus column transfer on a length x width torus.

    cost(x, y, direction, label) gives an edge's cost; label is the twisted spin difference.
    x-edges leaving column length-1 are flipped by twist[0], y-edges leaving row width-1 by twist[1].
    """
    states = 1 << width
    inf = float("inf")

    def column_cost(x, s):
        total = 0
        for y in range(width):
            label = ((s >> y) ^ (s >> ((y + 1) % width))) & 1
            if y == width - 1:
                label ^= twist[1]
            total += cost(x, y, "y", label)
        return total

    def step_cost(x, s, t):
        total = 0
        for y in range(width):
            label = ((s >> y) ^ (t >> y)) & 1
            if x == length - 1:
                label ^= twist[0]
            total += cost(x, y, "x", label)
        return total

    best = inf
    for first in range(states):
        row = [inf] * states
        row[first] = column_cost(0, first)
        for x in range(1, length):
            row = [min(row[s] + step_cost(x - 1, s, t) for s in range(states) if row[s] < inf)
                   + column_cost(x, t) for t in range(states)]
        best = min(best, min(row[s] + step_cost(length - 1, s, first) for s in range(states)))
    return best


def sector_brute(length, width, cost, twist):
    best = None
    for a in range(1 << (length * width)):
        spin = lambda x, y: (a >> (x * width + y)) & 1  # noqa: E731
        total = 0
        for x in range(length):
            for y in range(width):
                lx = spin(x, y) ^ spin((x + 1) % length, y) ^ (twist[0] if x == length - 1 else 0)
                ly = spin(x, y) ^ spin(x, (y + 1) % width) ^ (twist[1] if y == width - 1 else 0)
                total += cost(x, y, "x", lx) + cost(x, y, "y", ly)
        best = total if best is None else min(best, total)
    return best


def preferred_costs(length, width, weighted):
    """Preferred difference 1 only on x-edges leaving the last column and y-edges leaving the last row."""
    def cost(x, y, d, label):
        if d == "x":
            w = (2 if x == 2 else 5) if weighted else 1
            pref = int(x == length - 1)
        else:
            w = (3 if y == 1 else 7) if weighted else 1
            pref = int(y == width - 1)
        return 0 if label == pref else w
    return cost


def k2():
    rng = random.Random(1215)
    small = 0
    for length, width in ((3, 3), (4, 3), (3, 4)):
        table = {(x, y, d): (rng.randint(0, 3), rng.randint(0, 3))
                 for x in range(length) for y in range(width) for d in "xy"}
        cost = lambda x, y, d, label, t=table: t[x, y, d][label]  # noqa: E731
        for tw in product((0, 1), repeat=2):
            assert sector_minimum(length, width, cost, tw) == sector_brute(length, width, cost, tw)
            small += 1
    out = {}
    for length, weighted in ((60, False), (63, True)):
        cost = preferred_costs(length, 5, weighted)
        got = {f"{a}{b}": sector_minimum(length, 5, cost, (a, b)) for a, b in product((0, 1), repeat=2)}
        wx, wy = (2, 3) if weighted else (1, 1)
        formula = {f"{a}{b}": 5 * wx * (a ^ 1) + length * wy * (b ^ 1) for a, b in product((0, 1), repeat=2)}
        assert got == formula
        out[f"{length}x5{' weighted' if weighted else ''}"] = got
    assert out["60x5"] == {"00": 65, "01": 5, "10": 60, "11": 0}
    recorded = json.loads((TOPO / "torus_results.json").read_text())["large_tori"]
    assert [r["expected_minima"] for r in recorded] == [out["60x5"], out["63x5 weighted"]]
    return dict(brute_force_sector_checks=small, sector_minima=out, agrees_with_torus_results=True)


# ---------------------------------------------------------------- K3: constants

def maximal_independent_sets(length):
    found = []
    for mask in range(1 << length):
        bits = [(mask >> i) & 1 for i in range(length)]
        if any(bits[i] and bits[(i + 1) % length] for i in range(length)):
            continue
        if any(not bits[i] and not bits[(i - 1) % length] and not bits[(i + 1) % length]
               for i in range(length)):
            continue
        found.append(sum(bits))
    return found


def trace_polynomial(length):
    """Coefficients (in z) of trace T^L for the companion matrix of lambda^3 = lambda + z."""
    # Power sums p_L of the roots of lambda^3 - lambda - z: p_L = p_{L-2} + z p_{L-3}.
    p = [[3], [0], [2]]
    while len(p) <= length:
        a, b = p[-2], p[-3]
        n = max(len(a), len(b) + 1)
        c = [0] * n
        for i, v in enumerate(a):
            c[i] += v
        for i, v in enumerate(b):
            c[i + 1] += v
        p.append(c)
    return p[length]


def k3():
    perrin = []
    zero_report = []
    for length in range(3, 21):
        sizes = maximal_independent_sets(length)
        gens = [0] * (length + 1)
        for k in sizes:
            gens[length - 2 * k] += 1            # number of length-three gaps
        poly = trace_polynomial(length)
        poly = poly + [0] * (len(gens) - len(poly))
        assert poly[:len(gens)] == gens, length
        perrin.append(len(sizes))
    for length in range(5, 41):
        coeffs = trace_polynomial(length)
        nz = [c for c in coeffs]
        while nz and nz[0] == 0:
            nz = nz[1:]
        while nz and nz[-1] == 0:
            nz = nz[:-1]
        if len(nz) < 2:
            continue
        roots = np.roots(nz[::-1])
        worst = max(abs(r.real) for r in roots)
        distinct = min((abs(a - b) for a, b in combinations(roots, 2)), default=1.0)
        zero_report.append([length, len(roots), float(worst), float(distinct)])
        assert worst < 1e-6 and distinct > 1e-6, length
    plastic = max(r.real for r in np.roots([1, 0, -1, -1]) if abs(r.imag) < 1e-12)
    assert abs(plastic - 1.324717957244746) < 1e-12
    # Silver orbit in Q(sqrt2): numbers a + b sqrt2 as pairs of Fractions.
    def mul(x, y):
        return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def inv(x):
        n = x[0] ** 2 - 2 * x[1] ** 2
        return (x[0] / n, -x[1] / n)

    x = (Fraction(-1), Fraction(1))                     # sqrt2 - 1
    one = (Fraction(1), Fraction(0))
    assert mul(x, (Fraction(1), Fraction(1))) == one    # (sqrt2 - 1)(1 + sqrt2) = 1
    xx = mul(x, x)
    image = mul((2 * x[0], 2 * x[1]), inv((1 - xx[0], -xx[1])))
    assert image == one                                 # 2x/(1-x^2) = 1, then 1 -> infinity -> 0
    on_circle = mul((x[0] + 1, x[1]), (x[0] + 1, x[1])) == (Fraction(2), Fraction(0))  # |x+1|^2 = 2
    assert on_circle
    return dict(perrin_from_maximal_independent_sets=perrin, trace_equals_gap_polynomial="L = 3..20",
                imaginary_simple_trace_zeros=dict(lengths="5..40", worst_real_part=max(r[2] for r in zero_report),
                                                  smallest_root_separation=min(r[3] for r in zero_report)),
                plastic_constant=plastic, silver_orbit_exact=True, silver_inverse_on_circle="|x + 1| = sqrt 2")


# ---------------------------------------------------------------- K4: tree discovery package

def k4():
    import subprocess
    run = subprocess.run([sys.executable, "-B", "width_oracle.py"], cwd=TREE, capture_output=True,
                         text=True, timeout=600)
    assert run.returncode == 0 and "Verified 100 small cases" in run.stdout
    data = json.loads((TREE / "discovery_results.json").read_text())
    gaps = data["oracle"]["gap_counts"]
    assert sum(gaps.values()) == 120 and gaps == {"0": 99, "1": 21}
    assert data["random_costs"]["comparisons"] == 570
    sat, unsat = data["strict_3sat"]
    assert sat["status"] == "SAT" and unsat["status"] == "UNSAT" and unsat["minimum_violations"] == 1
    blocked = subprocess.run([sys.executable, "-B", "run_discovery.py", "--verify"], cwd=TREE,
                             capture_output=True, text=True, timeout=600)
    missing = "mixed_repair" in blocked.stderr and blocked.returncode != 0
    return dict(width_oracle_self_check=run.stdout.strip(), oracle_gap_counts=gaps,
                recorded_exhaustive_comparisons=570,
                strict_3sat_controls=[[r["status"], r["peak_width"], r["candidates"]["full"]["peak_width"],
                                       r["candidates"].get("deferred", {}).get("peak_width")] for r in (sat, unsat)],
                main_replay_blocked_by_missing_audit_code=missing)


# ---------------------------------------------------------------- T1, T2: tripwire

def gf2_basis(vectors):
    pivots = {}
    for v in vectors:
        while v:
            p = v.bit_length() - 1
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return pivots


def gf2_rank(vectors):
    return len(gf2_basis(vectors))


def compile_pairs(nae_factors):
    """Signed NAE triangles -> aggregated pair objective: {(u, v): (weight, preferred difference)}."""
    tally = {}
    for factor in nae_factors:
        for a, b in combinations(factor, 2):
            u, v = sorted((abs(a), abs(b)))
            neg = int(a < 0) ^ int(b < 0)
            prefer = 1 ^ neg                     # the literal values are equal when x_u ^ x_v == neg
            w = tally.setdefault((u, v), [0, 0])
            w[prefer] += 1
    return {e: (abs(w[1] - w[0]), int(w[1] > w[0])) for e, w in tally.items() if w[0] != w[1]}


def cycle_columns(edges):
    """Fundamental-cycle repair columns over a BFS spanning forest."""
    adj = {}
    for j, (u, v) in enumerate(edges):
        adj.setdefault(u, []).append((v, j))
        adj.setdefault(v, []).append((u, j))
    parent, depth, tree = {}, {}, set()
    for root in adj:
        if root in parent:
            continue
        parent[root], depth[root] = (None, None), 0
        queue = [root]
        for x in queue:
            for y, j in adj[x]:
                if y not in parent:
                    parent[y], depth[y] = (x, j), depth[x] + 1
                    tree.add(j)
                    queue.append(y)
    columns = [0] * len(edges)
    check = 0
    for j, (u, v) in enumerate(edges):
        if j in tree:
            continue
        bit = 1 << check
        check += 1
        columns[j] |= bit
        a, b = u, v
        while a != b:
            if depth[a] < depth[b]:
                a, b = b, a
            p, k = parent[a]
            columns[k] |= bit
            a = p
    return columns, check, len(adj)


def plan_widths(full, projected, discover):
    """Peak cut width of the discovered tree, by the audit's rank formula (as in make_plan)."""
    tree = discover.discover_tree(full, projected)
    if tree is None:
        return 0
    total = gf2_rank(projected)
    everyone = (1 << len(full)) - 1
    peak = 0

    def visit(node):
        nonlocal peak
        mask = (1 << node) if isinstance(node, int) else visit(node[0]) | visit(node[1])
        inside = [full[j] for j in range(len(full)) if mask >> j & 1]
        outside = [projected[j] for j in range(len(full)) if (everyone ^ mask) >> j & 1]
        width = gf2_rank(inside) - total + gf2_rank(outside)
        peak = max(peak, width)
        return mask

    sys.setrecursionlimit(10000)
    visit(tree)
    return peak


def tripwire(sizes=(8, 10, 12, 15, 20, 25, 30, 40, 50, 60), per_size=3, time_box=1500):
    nae = load_module("nae_reduction_exp11", BRANCH / "nae_reduction.py")
    discover = load_module("discover_tree_exp12", TREE / "discover_tree.py")
    # Cross-check the compiler written here against the package's recorded strict 3SAT controls
    # (the eight-clause contradiction on three variables, and the same minus one clause).
    source = list(product((1, -1), (2, -2), (3, -3)))
    recorded = json.loads((TREE / "discovery_results.json").read_text())["strict_3sat"]
    cross = []
    for formula, rec in zip((source[:-1], source), recorded):
        edges = list(compile_pairs(nae.encode(formula)["nae_factors"]))
        columns, checks, _ = cycle_columns(edges)
        distinct = sorted(set(c for c in columns if c))
        heavy = [c for c in distinct if bin(c).count("1") > 2]
        ours = dict(columns=len(distinct), checks=checks, heavy=len(heavy), heavy_rank=gf2_rank(heavy),
                    full_peak=plan_widths(distinct, distinct, discover))
        theirs = dict(columns=rec["candidates"]["full"]["columns"],
                      checks=rec["candidates"]["full"]["projected_rank"],
                      heavy=rec["candidates"]["deferred"]["columns"],
                      heavy_rank=rec["candidates"]["deferred"]["root_width"],
                      full_peak=rec["candidates"]["full"]["peak_width"])
        assert all(ours[k] == theirs[k] for k in ("columns", "checks", "heavy", "heavy_rank"))
        cross.append(dict(ours=ours, recorded=theirs))
    rows = []
    start = time.time()
    for n in sizes:
        m = round(4.26 * n)
        for seed in range(per_size):
            if time.time() - start > time_box:
                break
            clauses, _ = formulas.random_3sat(n, m, seed=12000 + 97 * n + seed)
            source = [tuple(lit for lit in c) for c in clauses]
            source = [c for c in source if len({abs(v) for v in c}) == 3]
            encoded = nae.encode(source)
            pairs = compile_pairs(encoded["nae_factors"])
            edges = list(pairs)
            columns, checks, vertices = cycle_columns(edges)
            distinct = sorted(set(c for c in columns if c))
            ordinary = [c for c in distinct if bin(c).count("1") <= 2]
            heavy = [c for c in distinct if bin(c).count("1") > 2]
            full_peak = plan_widths(distinct, distinct, discover)
            pivots = sorted(gf2_basis(ordinary).items(), reverse=True)

            def project(v):
                for bit, row in pivots:
                    if v >> bit & 1:
                        v ^= row
                return v
            deferred_peak = plan_widths(heavy, [project(c) for c in heavy], discover)
            genus = max(0, math.ceil((len(edges) - 3 * vertices + 6) / 6))
            rows.append(dict(n=n, clauses=len(source), pair_edges=len(edges), vertices=vertices,
                             cycle_checks=checks, full_peak=full_peak, deferred_peak=deferred_peak,
                             heavy_rank=gf2_rank(heavy), genus_lower_bound=genus))
            print(f"  T n={n} seed={seed}: edges {len(edges)} checks {checks} full {full_peak} "
                  f"deferred {deferred_peak} genus>={genus} ({time.time() - start:.0f}s)", flush=True)
    by_n = {}
    for r in rows:
        by_n.setdefault(r["n"], []).append(r)
    summary = []
    for n, rs in sorted(by_n.items()):
        summary.append(dict(n=n, formulas=len(rs),
                            best_peak=[min(r["full_peak"], r["deferred_peak"]) for r in rs],
                            genus_lower_bound=[r["genus_lower_bound"] for r in rs],
                            cycle_checks=[r["cycle_checks"] for r in rs]))
    xs = [r["n"] for r in rows]

    def slope(key):
        ys = [r[key] for r in rows]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    for r in rows:
        r["best_peak"] = min(r["full_peak"], r["deferred_peak"])
    return dict(compiler_cross_check=cross, rows=rows, summary=summary, alpha=4.26,
                fitted_slope_per_variable=dict(best_peak=slope("best_peak"),
                                               genus_lower_bound=slope("genus_lower_bound")))


def main():
    for name, fn in (("K1_kac_ward_distribution", k1), ("K2_winding_sectors", k2), ("K3_constants", k3),
                     ("K4_tree_discovery", k4), ("T1_T2_tripwire", tripwire)):
        t = time.time()
        print(f"{name} ...", flush=True)
        RESULTS[name] = fn()
        save()
        print(f"{name} passed ({time.time() - t:.1f}s)", flush=True)
    RESULTS["finished"] = True
    save()


if __name__ == "__main__":
    main()
