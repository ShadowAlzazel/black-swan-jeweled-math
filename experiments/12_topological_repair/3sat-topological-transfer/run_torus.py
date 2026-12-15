"""Replay toroidal min-plus transfers and independent compact truth checks."""

import argparse
import json
from itertools import product
from pathlib import Path
import random

from torus_transfer import edge_ends, edge_label, grid_edges, inspect_labels, solve_nae, solve_torus

HERE = Path(__file__).resolve().parent
SEED = 84245


def exhaustive_costs(length, width, costs, diagonal):
    edges = grid_edges(length, width, diagonal)
    endpoints = [(left[0] * width + left[1], right[0] * width + right[1])
                 for left, right in (edge_ends(length, width, edge) for edge in edges)]
    output = {}
    for a, b in product((0, 1), repeat=2):
        charges = []
        for x, y, direction in edges:
            wrap_x = x == length - 1 and direction != "y"
            wrap_y = y == width - 1 and direction != "x"
            charges.append((a and wrap_x) ^ (b and wrap_y))
        minimum = None
        terms = [(u, v, shift, costs[edge]) for edge, (u, v), shift in
                 zip(edges, endpoints, charges)]
        for bits in product((0, 1), repeat=length * width):
            score = sum(pair[bits[u] ^ bits[v] ^ shift] for u, v, shift, pair in terms)
            if minimum is None or score < minimum:
                minimum = score
        output[f"{a}{b}"] = minimum
    return output


def optima(result):
    return {key: sector["minimum_cost"] for key, sector in result["sectors"].items()}


def preferred_grid(length, width, charge, weighted):
    edges = grid_edges(length, width)
    weights = {"x": (2, 5), "y": (3, 7)} if weighted else {"x": (1, 1), "y": (1, 1)}
    costs, preferred = {}, {}
    for x, y, direction in edges:
        if direction == "x":
            preferred[x, y, direction] = int(x == length-1 and charge[0])
            weight = weights["x"][int(x != 2)]
        else:
            preferred[x, y, direction] = int(y == width-1 and charge[1])
            weight = weights["y"][int(y != 1)]
        costs[x, y, direction] = (weight, 0) if preferred[x, y, direction] else (0, weight)
    expected = {f"{a}{b}": width*weights["x"][0]*(a ^ charge[0])
                + length*weights["y"][0]*(b ^ charge[1]) for a,b in product((0,1), repeat=2)}
    return costs, preferred, expected


def control(length, width, charge, weighted, show_witness=True):
    costs, preferred, expected = preferred_grid(length, width, charge, weighted)
    result = solve_torus(length, width, costs)
    assert optima(result) == expected
    assert result["preferred_checks"]["holonomy"] == list(charge)
    assert not result["preferred_checks"]["odd_faces"]
    result.update(expected_minima=expected, weighted=weighted,
                  preferred_seams=[list(edge) for edge,value in preferred.items() if value])
    if not show_witness:
        for sector in result["sectors"].values():
            del sector["spins"]
    return result


def triangular_control(length, width, unsat=False):
    variables = lambda x, y: 1 + (x % length) * width + y % width
    planted = {variables(x, y): (x+y) % 2 for x in range(length) for y in range(width)}
    factors = []
    for x in range(length):
        for y in range(width):
            a, b = variables(x, y), variables(x+1, y)
            c, d = variables(x,y+1), variables(x+1,y+1)
            for u, v, w in ((a,b,d), (a,c,d)):
                factors.append((u,v,-w if planted[u] == planted[v] == planted[w] else w))
    if unsat:
        u,v,w = map(abs, factors[0])
        factors[0:1] = [(u, s*v, t*w) for s,t in product((1,-1), repeat=2)]
    result = solve_nae(length, width, factors)
    expected = int(unsat)
    assert result["minimum_violations"] == expected
    assert sum(len({planted[abs(v)] ^ (v < 0) for v in factor}) == 1
               for factor in factors) == expected
    return {k:result[k] for k in ("width","length","factors","status","minimum_violations",
                                "maximum_satisfied","boundary_states")}


def gauge_control(rng, length=7, width=4):
    costs, _, _ = preferred_grid(length, width, (1, 1), True)
    spins = [[rng.randrange(2) for row in range(width)] for column in range(length)]
    shifted = {}
    for edge,pair in costs.items():
        reversal = edge_label(length, width, edge, spins, (0, 0))
        shifted[edge] = pair[::-1] if reversal else pair
    original, changed = solve_torus(length,width,costs), solve_torus(length,width,shifted)
    assert optima(original) == optima(changed)
    assert original["preferred_checks"] == changed["preferred_checks"]
    return dict(length=length,width=width,transformed_sector_costs=optima(changed),
                preferred_face_checks=changed["preferred_checks"])


def run():
    rng = random.Random(SEED)
    comparisons = 0
    for k in range(48):
        diagonal = bool(k % 2)
        costs = {edge:(rng.randrange(-3,5),rng.randrange(-3,5))
                 for edge in grid_edges(3,3,diagonal)}
        actual = solve_torus(3,3,costs,diagonal=diagonal)
        assert optima(actual) == exhaustive_costs(3,3,costs,diagonal)
        comparisons += 4
    checked_labelings = 0
    for diagonal in (False,True):
        edges = grid_edges(3,3,diagonal)
        distinct = set()
        for tail, twist in product(product((0,1),repeat=8),product((0,1),repeat=2)):
            bits = (0,*tail)
            spins = [bits[i:i+3] for i in range(0,9,3)]
            labels = {edge:edge_label(3,3,edge,spins,twist) for edge in edges}
            checks = inspect_labels(3,3,labels,diagonal=diagonal)
            assert not checks["odd_faces"] and checks["holonomy"] == list(twist)
            assert checks["lifts"] == (twist == (0,0))
            distinct.add(tuple(labels.values()))
            checked_labelings += 1
        assert len(distinct) == 1024
    large = [control(60,5,(1,1),False,False),control(63,5,(1,1),True,False)]
    return dict(seed=SEED, exhaustive_signed_cost_checks=comparisons,
                face_holonomy_label_checks=checked_labelings,
                visual_tori=[control(9,5,charge,True) for charge in product((0,1),repeat=2)],
                large_tori=large, triangular_controls=[triangular_control(13,5,b) for b in (False,True)],
                gauge_control=gauge_control(rng))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "torus_results.json"
    output = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if output != path.read_text():
            raise SystemExit("Torus replay differs from saved evidence")
        print("Exact torus transfer and all winding-sector checks passed.")
    else:
        path.write_text(output)
        print(f"Wrote {path.name}.")
