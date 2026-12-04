"""Deterministic adaptive-depth controls and exact truth-table comparisons."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import random

from adaptive_boundary import decide
from symbolic_boundary import fold_pairs, normalize, satisfied

HERE = Path(__file__).resolve().parent
SEED = 382403


def truth_status(clauses):
    names = sorted({abs(literal) for clause in clauses for literal in clause})
    for bits in product((False, True), repeat=len(names)):
        if satisfied(clauses, dict(zip(names, bits))):
            return "SAT"
    return "UNSAT"


def checked(clauses, depth):
    result = decide(clauses, depth)
    witness = result.pop("witness")
    if witness is not None:
        assert satisfied(clauses, witness)
    result["witness_checked"] = witness is not None
    return result


def tree_flowers(height, bad_leaf=False):
    if type(height) is not int or height < 0:
        raise ValueError("height must be a nonnegative integer")
    leaves = 1 << height
    separator_count = 2 * leaves - 1
    fresh = separator_count + 1
    strict, leaf_scopes = [], []
    binary = [(parent, child) for parent in range(1, leaves)
              for child in (2 * parent, 2 * parent + 1)]
    for leaf in range(leaves, 2 * leaves):
        b, c = fresh, fresh + 1
        fresh += 2
        strict.extend(((leaf, b, c), (-leaf, -b, -c)))
        leaf_scopes.append((leaf, b, c))
        if bad_leaf and leaf == 2 * leaves - 1:
            binary.extend(((-leaf, b), (leaf, -b), (-leaf, c), (leaf, -c)))
    for a, b in binary:
        strict.extend(((a, b, fresh), (a, b, -fresh)))
        fresh += 1
    return strict, dict(height=height, leaves=leaves, variables=fresh - 1,
                        clauses=len(strict), static_hit_lower_bound=leaves,
                        certified_depth_upper_bound=height + 1,
                        disjoint_leaf_scopes=leaf_scopes)


def root_counts(height):
    zero, one = 3, 3
    for _ in range(height):
        zero, one = one * one, (zero + one) ** 2
    return zero, one


def run():
    # Every subset of the eight signed clauses on one variable triple.
    triple = [tuple(v * s for v, s in zip((1, 2, 3), signs))
              for signs in product((1, -1), repeat=3)]
    exhaustive = Counter()
    for mask in range(256):
        formula = [c for i, c in enumerate(triple) if mask >> i & 1]
        expected = truth_status(formula)
        assert checked(formula, 3)["status"] == expected
        exhaustive[expected] += 1
    rng = random.Random(SEED)
    random_counts, capped_counts = Counter(), Counter()
    comparisons = 0
    for case in range(150):
        n = rng.randint(3, 9)
        formula = [tuple(v if rng.randrange(2) else -v
                         for v in rng.sample(range(1, n + 1), 3))
                   for _ in range(4 * n + case % 3)]
        expected = truth_status(formula)
        random_counts[expected] += 1
        for depth in range(n + 1):
            result = checked(formula, depth)
            assert result["status"] == expected or (depth < n and result["status"] == "UNKNOWN")
            assert result["maximum_branch_depth"] <= depth
            comparisons += 1
            if depth == 1:
                capped_counts[result["status"]] += 1
    trees = []
    for height in (0, 2, 4, 6, 8):
        for bad in (False, True):
            formula, meta = tree_flowers(height, bad)
            result = checked(formula, height + 1)
            assert result["status"] == ("UNSAT" if bad else "SAT")
            assert result["maximum_branch_depth"] <= height + 1
            assert len(set(v for scope in meta["disjoint_leaf_scopes"] for v in scope)) == 3 * meta["leaves"]
            meta.pop("disjoint_leaf_scopes")
            trees.append(dict(meta, bad_leaf=bad, **result))
    count_checks = []
    for height in range(3):
        formula, meta = tree_flowers(height)
        core = fold_pairs(normalize(formula))
        names = sorted({abs(v) for c in core for v in c})
        count = sum(satisfied(core, dict(zip(names, bits)))
                    for bits in product((False, True), repeat=len(names)))
        zero, one = root_counts(height)
        assert count == zero + one
        count_checks.append(dict(height=height, normalized_variables=len(names),
                                 root_zero_models=zero, root_one_models=one, total=count))
    # The first alternative reaches UNKNOWN, while its sibling supplies SAT.
    switch = []
    for a, b, c in ((2, 3, 4), (5, 6, 7)):
        switch.extend(((-1, a), (a, b, c), (-a, -b, -c)))
    switched = checked(switch, 1)
    assert switched["status"] == "SAT" and switched["unknown_leaves"] > 0
    # An UNKNOWN independent component must not hide an UNSAT component.
    conjunction = [(1, 2, 3), (-1, -2, -3), (4, 5), (4, -5), (-4, 5), (-4, -5)]
    combined = checked(conjunction, 0)
    assert combined["status"] == "UNSAT" and combined["unknown_leaves"] > 0
    sparse = checked([(10**22, 10**22 - 11, 1), (-10**22, -(10**22 - 11), -1)], 1)
    assert sparse["status"] == "SAT" and sparse["occurring_variables"] == 3
    edge_formulas = ([], [()], [(1,), (-1,)], [(1, -1), (2, 2)], [(3, -3, 7)])
    for formula in edge_formulas:
        assert checked(formula, 3)["status"] == truth_status(formula)
    return dict(seed=SEED, one_triple_formulas=dict(exhaustive),
                random_formulas=dict(random_counts), random_depth_comparisons=comparisons,
                random_depth_one=dict(capped_counts), tree_flower_controls=trees,
                normalized_count_checks=count_checks,
                unknown_then_sat=switched, unknown_component_then_unsat=combined,
                sparse_identifier_control=sparse, edge_cases=len(edge_formulas))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    target = HERE / "adaptive_results.json"
    evidence = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if target.read_text() != evidence:
            raise SystemExit("adaptive replay differs from saved results")
        print("All adaptive-depth controls passed and saved results match.")
    else:
        target.write_text(evidence)
        print(f"Wrote {target.name}.")
