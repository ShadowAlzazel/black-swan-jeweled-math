"""Reproduce the planar, reweighting and ring controls and build the offline lab."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import random

from penrose_patch import make_patch
from planar_matching import solve_nae, solve_pairs
from reweight import certify_weights, decode_witness, reweight_clauses
from ring_dynamics import ring_factors, run_checks

HERE = Path(__file__).resolve().parent


def square(twisted):
    h = 4
    xy = {h*i+j+1: (j, -i) for i in range(h) for j in range(h)}
    triangles = []
    for i in range(h-1):
        for j in range(h-1):
            a = h*i+j+1
            triangles.extend(((a, a+1, a+h+1), (a, a+h, a+h+1)))
    ring = [1, 2, 3, 4, 8, 12, 16, 15, 14, 13, 9, 5]
    boundary = list(zip(ring, ring[1:]+ring[:1]))
    petals, factors = [], list(triangles)
    for i, (u, v) in enumerate(boundary):
        x, y = xy[u]
        s, t = xy[v]
        z = h*h+1+i
        xy[z] = ((x+s)/2-(t-y)*.28, (y+t)/2+(s-x)*.28)
        petals.append((u, v, z))
        v = -v if i == 0 and twisted else v
        factors.extend(((u, v, z), (u, v, -z)))
    return dict(coordinates=xy, triangles=triangles, petals=petals, factors=factors,
                tile_types=["acute"]*len(triangles), twisted_edge=boundary[0] if twisted else None,
                known_max_satisfied=len(factors)-int(twisted))


def direct_violations(factors, witness):
    return [i for i, row in enumerate(factors)
            if len({witness[abs(v)] ^ (v < 0) for v in row}) == 1]


def checked_patch(label, fixture):
    solution = solve_nae(fixture["factors"])
    assert solution["maximum_satisfied"] == fixture["known_max_satisfied"]
    failed = direct_violations(fixture["factors"], solution["witness"])
    assert len(failed) == solution["minimum_violations"]
    stats = {k: solution[k] for k in ("status", "minimum_violations", "maximum_satisfied",
                                    "factors", "input_pairs", "canceled_pairs",
                                    "cycle_rank", "repair_cost")}
    stats.update(vertices=len(fixture["coordinates"]), mesh_triangles=len(fixture["triangles"]),
                 odd_face_count=len(solution["odd_faces"]))
    view = {k: fixture[k] for k in ("coordinates", "triangles", "tile_types", "petals", "twisted_edge")}
    view.update(stats=stats, witness=solution["witness"], repair_edges=solution["repair_edges"],
                violated_factors=[list(map(abs, fixture["factors"][i])) for i in failed])
    return dict(label=label, **stats), view


def exact_controls():
    rng = random.Random(376345)
    outcomes = Counter()
    for _ in range(160):
        pool = [(1, 2, 3), (1, 3, 4), (1, 4, 5), (1, 5, 2), (2, 6, 3)]
        factors = [tuple(v if rng.getrandbits(1) else -v for v in rng.choice(pool))
                   for _ in range(rng.randint(1, 22))]
        minimum = min(len(direct_violations(factors, dict(enumerate(bits, 1))))
                      for bits in product((0, 1), repeat=6))
        result = solve_nae(factors)
        assert result["minimum_violations"] == minimum
        outcomes[result["status"]] += 1
    for n in (5, 9, 12):
        edges = [1]*n
        assert solve_nae(ring_factors(edges))["minimum_violations"] == n % 2
        edges[0] ^= 1
        assert solve_nae(ring_factors(edges))["minimum_violations"] == 1-n % 2
    nonplanar = solve_pairs({edge: (0, 1) for edge in combinations(range(1, 6), 2)})
    assert nonplanar["status"] == "NONPLANAR"
    signed = solve_pairs({(1, 2): (2, -7), (2, 1): (1, 9), (3, 4): (-3, 2)},
                         constant=-8, variables=(10**20,))
    assert signed["minimum_cost"] == -9 and signed["witness"][10**20] == 0
    return dict(seed=376345, random_formulas=dict(outcomes), rings_checked=6,
                nonplanar_status=nonplanar["status"], signed_sparse_minimum=signed["minimum_cost"])


def algebra_controls():
    cancellation = [row for z, (a,b) in enumerate(combinations(range(1, 9), 2), 9)
                    for row in ((a,b,z),(-a,b,z))]
    reduced = solve_nae(cancellation)
    assert reduced["status"] == "SAT" and reduced["cycle_rank"] == 0
    assert reduced["canceled_pairs"] == 56
    clauses = [(1,2,3),(-1,2,3),(1,-2,-3)]
    support = [(1,2),(1,3),(2,3),(2,4),(3,4)]
    assert certify_weights(clauses, support, [1]*3)["status"] == "UNKNOWN"
    reweighted = reweight_clauses(clauses, support)
    assert reweighted["status"] == "CERTIFIED"
    cases = [(clauses, reweighted),
             (list(product((1,-1),(2,-2),(3,-3))),
              reweight_clauses(list(product((1,-1),(2,-2),(3,-3))), []))]
    output = []
    for formula, objective in cases:
        assert objective["status"] == "CERTIFIED"
        lifted = solve_pairs(objective["pair_costs"], objective["constant"],
                             (*objective["variables"], objective["anchor"]))
        witness = decode_witness(objective, lifted["witness"])
        assert lifted["minimum_cost"] == objective["penalty_scale"] * sum(
            w for clause, w in zip(formula, objective["weights"])
            if not any(witness[abs(v)] == (v > 0) for v in clause))
        output.append(dict(status="SAT" if lifted["minimum_cost"] == 0 else "UNSAT",
                           weights=list(map(str, objective["weights"])),
                           scaled_minimum=lifted["minimum_cost"], scale=objective["penalty_scale"]))
    assert [r["status"] for r in output] == ["SAT","UNSAT"]
    return dict(canceled_family=dict(status="SAT", original_pairs=reduced["input_pairs"],
                                     canceled_pairs=56, effective_pairs=len(reduced["active_edges"]),
                                     effective_cycle_rank=0, models=256),
                certified_reweighting=output,
                singleton_cubic=reweight_clauses([(1,2,3)], [])["status"])


def run():
    checks, views = [], {}
    for name, make in (("Triangular grid", square),
                       ("Penrose • depth 2", lambda twist: make_patch(2, twisted=twist)),
                       ("Penrose • depth 4", lambda twist: make_patch(4, twisted=twist)),
                       ("Penrose • depth 5", lambda twist: make_patch(5, twisted=twist))):
        views[name] = []
        for twist in (False, True):
            report, view = checked_patch(name, make(twist))
            checks.append(dict(twisted=twist, **report))
            views[name].append(view)
    assert views["Penrose • depth 4"][0]["coordinates"] == views["Penrose • depth 4"][1]["coordinates"]
    return dict(planar_patches=checks, exhaustive=exact_controls(), algebra=algebra_controls(),
                dynamics=run_checks()), views


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    results, views = run()
    evidence = json.dumps(results, indent=2, sort_keys=True) + "\n"
    page = (HERE / "lab.template.html").read_text().replace(
        "__LAB_DATA__", json.dumps(views, separators=(",", ":")).replace("<", "\\u003c"))
    for name, content in (("planar_results.json", evidence), ("planar_holomorphic_lab.html", page)):
        path = HERE / name
        if args.verify:
            if path.read_text() != content:
                raise SystemExit(f"{name} differs from the deterministic replay")
        else:
            path.write_text(content)
    print("Planar, reweighting and ring controls passed. Explorer data checked.")
