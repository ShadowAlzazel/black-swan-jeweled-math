"""Check positive clause reweighting against every assignment on small formulas."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

from reweight import certify_weights, decode_witness, reweight_clauses

HERE = Path(__file__).resolve().parent


def objective_check(clauses, objective):
    assert objective["status"] == "CERTIFIED"
    names = objective["variables"]
    checked = 0
    minimum = None
    source_models = 0
    for bits in product((False, True), repeat=len(names) + 1):
        lifted = dict(zip((*names, objective["anchor"]), bits))
        source = decode_witness(objective, lifted)
        violations = [
            not any(source[abs(lit)] == (lit > 0) for lit in clause)
            for clause in clauses
        ]
        expected = objective["penalty_scale"] * sum(
            weight for weight, violated in zip(objective["weights"], violations) if violated
        )
        actual = objective["constant"] + sum(
            costs[lifted[u] ^ lifted[v]]
            for (u, v), costs in objective["pair_costs"].items()
        )
        assert actual == expected
        source_models += not any(violations)
        checked += 1
        minimum = actual if minimum is None else min(minimum, actual)
    assert source_models % 2 == 0
    return dict(assignments_checked=checked, minimum_scaled_penalty=minimum,
                source_models=source_models // 2)


def record(objective):
    result = dict(objective)
    result["weights"] = [str(w) for w in objective["weights"]]
    result["pair_costs"] = [dict(edge=edge, costs=costs)
                            for edge, costs in sorted(objective["pair_costs"].items())]
    return result


def run():
    clauses = [(1, 2, 3), (-1, 2, 3), (1, -2, -3)]
    allowed = [(1, 2), (1, 3), (2, 3), (2, 4), (3, 4)]
    unit = certify_weights(clauses, allowed, [1, 1, 1])
    assert unit["status"] == "UNKNOWN"
    candidate = reweight_clauses(clauses, allowed)
    assert candidate["weights"] == (1, 2, 1)
    assert set(candidate["pair_costs"]) == set(allowed)
    fractional = certify_weights(clauses, allowed, [Fraction(1, 3), Fraction(2, 3), Fraction(1, 3)])
    assert fractional["penalty_scale"] == 24
    assert fractional["pair_costs"] == candidate["pair_costs"]
    options = list(product((1, -1), (2, -2), (3, -3)))
    impossible = reweight_clauses([(1, 2, 3)], allowed)
    assert impossible["status"] == "IMPOSSIBLE"
    # Allow every pair here so that only the unmatched cubic can obstruct.
    all_edges = list(combinations(range(1, 5), 2))
    unique_cubic = reweight_clauses([(1, 2, 3)], all_edges)
    assert unique_cubic["obstruction"]["monomial"] == (1, 2, 3)
    unsat = reweight_clauses(options, [])
    assert objective_check(options, unsat)["minimum_scaled_penalty"] == 8
    orphan_anchor = certify_weights([(1, 2, 3), (-1, -2, -3)], [(1, 2), (1, 3), (2, 3)],
                                    [7, 7], anchor=10**21)
    assert objective_check([(1, 2, 3), (-1, -2, -3)], orphan_anchor)["source_models"] == 6
    observed = Counter()
    exact_assignments = 0
    for mask in range(1, 256):
        selected = [clause for i, clause in enumerate(options) if mask >> i & 1]
        for edges in (all_edges, allowed):
            result = reweight_clauses(selected, edges)
            observed[result["status"]] += 1
            if result["status"] == "CERTIFIED":
                exact_assignments += objective_check(selected, result)["assignments_checked"]
    return dict(
        nonuniform=dict(clauses=clauses, allowed_edges=allowed,
                        unit_weights_status=unit["status"], **record(candidate),
                        **objective_check(clauses, candidate)),
        exact_fractional=dict(**record(fractional), **objective_check(clauses, fractional)),
        unique_cubic_obstruction=unique_cubic,
        zero_edge_unsat=dict(**record(unsat), **objective_check(options, unsat)),
        one_triple_support_audit=dict(formulas=255, edge_supports_per_formula=2,
                                     status_counts=observed,
                                     certified_assignment_checks=exact_assignments),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "reweight_results.json"
    evidence = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.verify:
        if path.read_text() != evidence:
            raise SystemExit("clause reweighting replay differs from saved results")
        print("Exact clause reweighting checks passed and saved results match.")
    else:
        path.write_text(evidence)
        print(f"Wrote {path.name}.")
