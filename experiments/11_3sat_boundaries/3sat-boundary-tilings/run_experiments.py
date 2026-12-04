"""Rebuild the evidence with Python's standard library. Run from any directory."""

import argparse
import json
import random
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from grid_boundaries import (
    adjacency, grid_edges, independent_neighborhoods, live_types, optimal_sweep,
    seam_matrix, submasks,
)
from symbolic_boundary import decide, eliminate, normalize, selector_encoding

HERE = Path(__file__).resolve().parent
SEED = 317031


def true_under(clauses, mask):
    return all(any(bool(mask & (1 << (abs(lit) - 1))) == (lit > 0) for lit in clause)
               for clause in clauses)


def truth_status(clauses, n):
    return "SAT" if any(true_under(clauses, a) for a in range(1 << n)) else "UNSAT"


def signed_triples(triple):
    return [tuple(v * s for v, s in zip(triple, signs))
            for signs in product((1, -1), repeat=3)]


def parity_row(triple, target):
    return [c for c in signed_triples(triple) if sum(lit < 0 for lit in c) % 2 != target]


def pad_binary(clauses, last_var):
    strict = []
    for i, (a, b) in enumerate(clauses, last_var + 1):
        strict.extend(((a, b, i), (a, b, -i)))
    return strict


def grid_fixture(k, relation):
    binary = []
    for i, (a, b) in enumerate(grid_edges(k, k)):
        u, v = a + 1, b + 1
        if relation == "cover":
            binary.append((u, v))
        else:
            if relation == "one_twist" and i == 0:
                v = -v
            binary.extend(((-u, v), (u, -v)))
    return pad_binary(binary, k * k)


def decision_record(formula, budget, order=None):
    result = decide(formula, budget, order)
    witness = result.pop("witness")
    if witness is not None:
        mask = sum(1 << (v - 1) for v, bit in witness.items() if bit)
        assert true_under(formula, mask)
    result["witness_checked"] = witness is not None
    return result


def audit_grid_cuts():
    out = {}
    for h, w in ((2, 2), (2, 3), (3, 3)):
        n = h * w
        whole = (1 << n) - 1
        edges = grid_edges(h, w)
        valid = [all((zeros & (1 << u) == 0) or (zeros & (1 << v) == 0)
                     for u, v in edges) for zeros in range(1 << n)]
        neighborhoods = independent_neighborhoods(adjacency(n, edges))
        for past in range(whole + 1):
            future = whole ^ past
            suffixes = list(submasks(future))
            rows = {tuple(valid[p | s] for s in suffixes) for p in submasks(past)}
            count = sum(any(row) for row in rows)
            assert count == live_types(past, future, neighborhoods)
        out[f"{h}x{w}"] = 1 << n
    return out


def audit_binary_projection():
    pairs = [(s * a, t * b) for a, b in combinations((1, 2, 3), 2)
             for s, t in product((1, -1), repeat=2)]
    tests = 0
    for choice in range(1 << len(pairs)):
        formula = [c for i, c in enumerate(pairs) if choice >> i & 1]
        normalized = normalize(formula)
        for variable in (1, 2, 3):
            projected, _, _ = eliminate(normalized, variable)
            bit = 1 << (variable - 1)
            for mask in range(8):
                if mask & bit:
                    continue
                expected = true_under(formula, mask) or true_under(formula, mask | bit)
                assert true_under(projected, mask) == expected
                tests += 1
    return tests


def audit_decision():
    triples = signed_triples((1, 2, 3))
    for choice in range(256):
        f = [c for i, c in enumerate(triples) if choice >> i & 1]
        assert decision_record(f, 3)["status"] == truth_status(f, 3)
    # Edge cases for existential projection, duplicate literals and both polarities.
    for f in ([], [()], [(1,), (-1,)], [(1, -1), (2, 2)], [(3, -3, 7)]):
        assert decision_record(f, 0)["status"] == truth_status(f, 7)
    rng = random.Random(SEED)
    pool = [c for triple in combinations(range(1, 9), 3) for c in signed_triples(triple)]
    outcomes = Counter()
    by_budget = {k: Counter() for k in (0, 1, 2, 3, 4, 8)}
    for _ in range(160):
        f = rng.sample(pool, 34)
        expected = truth_status(f, 8)
        outcomes[expected] += 1
        order = sorted({abs(lit) for c in f for lit in c})
        rng.shuffle(order)
        for k, histogram in by_budget.items():
            result = decision_record(f, k, order)["status"]
            assert result == expected or (result == "UNKNOWN" and k < 8)
            histogram[result] += 1
    return dict(one_triple_formulas=256, edge_cases=5, random_seed=SEED,
                random_n=8, random_clauses=34, random_truth_counts=dict(outcomes),
                random_status_by_budget=by_budget)


def parity_chain(m):
    if m < 3:
        raise ValueError("at least three boundary bits are needed")
    previous = 1
    f, auxiliary = [], []
    for i in range(2, m - 1):
        pivot = m + i - 1
        f.extend(parity_row((previous, i, pivot), 0))
        auxiliary.append(pivot)
        previous = pivot
    f.extend(parity_row((previous, m - 1, m), 0))
    return f, auxiliary


def audit_parity():
    results = []
    for m in range(3, 12):
        original, auxiliary = parity_chain(m)
        f = normalize(original)
        for v in auxiliary:
            f, _, _ = eliminate(f, v)
        expected = {tuple(-i if mask >> (i - 1) & 1 else i for i in range(1, m + 1))
                    for mask in range(1 << m) if mask.bit_count() % 2}
        assert f == normalize(expected)
        if m <= 7:
            fibers = [0] * (1 << m)
            for mask in range(1 << (m + len(auxiliary))):
                fibers[mask % (1 << m)] += int(true_under(original, mask))
            assert all(count == int(mask.bit_count() % 2 == 0)
                       for mask, count in enumerate(fibers))
        results.append(dict(boundary_bits=m, strict_input_clauses=len(original),
                            eliminated_auxiliaries=len(auxiliary), output_clauses=len(f)))
    return results


def audit_selector_reduction():
    cases = 0
    multiplicities = {}
    for clause in signed_triples((1, 2, 3)):
        rows, binary = selector_encoding([clause])
        encoded = parity_row(rows[0], 1) + binary
        for values in range(8):
            lifts = sum(true_under(encoded, (selectors << 3) | values) for selectors in range(8))
            t = sum(true_under([(lit,)], values) for lit in clause)
            assert lifts == (1 << (t - 1) if t else 0)
            assert bool(lifts) == true_under([clause], values)
            multiplicities[t] = lifts
            cases += 1
    multis = [[(1, 2, 3), (-1, 2, -3)], [(1, 2, -3), (-2, 3, 4), (-1, -3, -4)]]
    mult_bits = 0
    for formula in multis:
        n = max(abs(lit) for clause in formula for lit in clause)
        rows, binary = selector_encoding(formula)
        encoded = binary + [c for row in rows for c in parity_row(row, 1)]
        for mask in range(1 << n):
            lifts = sum(true_under(encoded, (aux << n) | mask) for aux in range(1 << (3 * len(rows))))
            expected = 1
            for clause in formula:
                t = sum(true_under([(lit,)], mask) for lit in clause)
                expected *= 1 << (t - 1) if t else 0
            assert lifts == expected and bool(lifts) == true_under(formula, mask)
            mult_bits += 1
    return dict(signed_clause_and_input_cases=cases, selector_vectors_per_case=8,
                overlapping_formula_assignments=mult_bits,
                lifts_by_number_of_true_literals=multiplicities)


def fibonacci(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def run():
    sweeps = [optimal_sweep(h, w) for h, w in ((2, 2), (2, 4), (3, 3), (3, 5), (4, 4))]
    ranks = [seam_matrix(h) for h in range(1, 13)]
    assert all(r["rank_mod_two"] == r["distinct_rows"] == r["masks"] == fibonacci(r["height"] + 2)
               for r in ranks)
    grid_runs = []
    for k, relation in ((8, "cover"), (20, "cover"), (40, "cover"), (12, "equal"), (12, "one_twist")):
        f = grid_fixture(k, relation)
        result = decision_record(f, 0)
        assert result["status"] == ("UNSAT" if relation == "one_twist" else "SAT")
        grid_runs.append(dict(side=k, relation=relation, strict_clauses=len(f),
                              straight_seam_types=fibonacci(k + 2) if relation == "cover" else None,
                              **result))
    tet = ((1, 2, 3), (1, 4, 5), (2, 4, 6), (3, 5, 6))
    tetrahedra = []
    for charge in (0, 1):
        f = [c for i, scope in enumerate(tet) for c in parity_row(scope, charge if i == 0 else 0)]
        before = decision_record(f, 1)
        at = decision_record(f, 2)
        assert before["status"] == "UNKNOWN"
        assert at["status"] == truth_status(f, 6) == ("UNSAT" if charge else "SAT")
        tetrahedra.append(dict(charge=charge, budget_one=before, budget_two=at))
    chain = [tuple(s * j for j in range(i, i + 3)) for i in range(1, 119) for s in (1, -1)]
    chain_result = decision_record(chain, 39)
    assert chain_result["status"] == "UNKNOWN"
    return dict(all_order_grid_sweeps=sweeps, independent_cut_truth_checks=audit_grid_cuts(),
                straight_seam_ranks=ranks, grid_symbolic_runs=grid_runs, tetrahedra=tetrahedra,
                nae_chain_120_budget_39=chain_result, symbolic_step_truth_checks=audit_binary_projection(),
                decision_checks=audit_decision(), parity_projections=audit_parity(),
                mixed_selector_reduction=audit_selector_reduction())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="compare against the saved JSON")
    args = parser.parse_args()
    path = HERE / "results.json"
    evidence = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.verify:
        if evidence != path.read_text():
            raise SystemExit("replay differs from results.json")
        print("All exact checks passed and results.json matches.")
    else:
        path.write_text(evidence)
        print(f"Wrote {path.name}.")
