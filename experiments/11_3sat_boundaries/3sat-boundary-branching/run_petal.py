"""Checks for the strict-3SAT private-petal recognizer and exact counter."""

import argparse
from collections import Counter
import json
from pathlib import Path
import random

from petal_dual import count_petal_forest
from affine_sat import parity_block
from dual_parity import count_dual_forest

HERE = Path(__file__).resolve().parent
SEED = 263167


def checked(formula):
    result = count_petal_forest(formula)
    witness = result.pop("witness")
    result["witness_checked"] = witness is not None
    if witness is not None:
        assert all(any(witness[abs(v)] == (v > 0) for v in c) for c in formula)
    return result


def brute(formula):
    variables = sorted({abs(v) for c in formula for v in c})
    position = {v: i for i, v in enumerate(variables)}
    return sum(all(any(bool(state >> position[abs(v)] & 1) == (v > 0) for v in c)
                   for c in formula) for state in range(1 << len(variables)))


def endpoint_path(size):
    visible = 2 * size + 1
    rows = []
    for i in range(size):
        row = [i + 1]
        if i:
            row.append(size + i)
        if i + 1 < size:
            row.append(size + i + 1)
        if i == 0:
            row.append(2 * size)
        if i + 1 == size:
            row.append(2 * size + 1)
        assert len(row) == 3
        rows.append(row)
    rhs = [int(i % 3 == 1) for i in range(size)]
    formula = [c for row, b in zip(rows, rhs) for c in parity_block(row, b)]
    for v in range(1, visible + 1):
        formula.append((v, visible + 2 * v - 1, visible + 2 * v))
    return formula, rows, rhs


def primal_endpoint_count(rhs):
    values = [1, 0]
    for i, b in enumerate(rhs):
        factor = (25, 24) if i in (0, len(rhs) - 1) else (3, 4)
        next_values = [0, 0]
        for left in (0, 1):
            for right in ((0, 1) if i + 1 < len(rhs) else (0,)):
                value = values[left] * factor[b ^ left ^ right]
                if i + 1 < len(rhs):
                    value *= (3, 4)[right]
                next_values[right] += value
        values = next_values
    return values[0]


def run():
    rng = random.Random(SEED)
    outcomes = Counter()
    for case in range(120):
        visible = 3 if rng.randrange(2) else 5
        rows = [(1, 2, 3)]
        if visible == 5:
            rows.append((3, 4, 5))
        rhs = [rng.randrange(2) for _ in rows]
        formula = [c for row, b in zip(rows, rhs) for c in parity_block(row, b)]
        if case % 7 == 0:
            formula.extend(parity_block(rows[0], rhs[0] ^ 1))
        fresh = visible + 1
        for _ in range(rng.randrange(4)):
            triple = (rng.randrange(1, visible + 1), fresh, fresh + 1)
            formula.append(tuple(v if rng.randrange(2) else -v for v in triple))
            fresh += 2
        if case % 5 == 0:
            formula.append(formula[-1])
        if case % 3 == 0:
            formula = [tuple((10**20 + abs(v)) * (1 if v > 0 else -1) for v in c)
                       for c in formula]
        result = checked(formula)
        assert result["recognized"] and result["count_status"] == "EXACT"
        assert result["count"] == brute(formula)
        outcomes[result["status"]] += 1
    large = []
    for size in (2, 120, 1000):
        formula, rows, rhs = endpoint_path(size)
        visible = 2 * size + 1
        result = checked(formula)
        dual = count_dual_forest([(3, 4)] * visible, [[v - 1 for v in row] for row in rows], rhs)
        assert result["count"] == dual["count"] == primal_endpoint_count(rhs)
        assert result["private_petals"] == visible
        if size == 2:
            assert result["count"] == brute(formula)
        large.append(dict(supplied_rows=size, kernel_dimension=size + 1, **result))
    contradiction = parity_block((1, 2, 3), 0) + parity_block((1, 2, 3), 1)
    no = checked(contradiction)
    assert no["status"] == "UNSAT" and no["count"] == 0
    unknown = checked([(1, 2, 3)])
    assert unknown["status"] == "UNKNOWN" and not unknown["recognized"]
    shared = parity_block((1, 2, 3), 0) + [(1, 4, 5), (2, 4, 6)]
    sharing = checked(shared)
    assert not sharing["recognized"] and sharing["status"] == "UNKNOWN"
    empty = checked([])
    assert empty["count"] == 1 and empty["witness_checked"]
    # Three pair-overlapping core rows form a cycle in the supplied row graph.
    cyclic = [c for row in ((1, 2, 4), (2, 3, 5), (3, 1, 6)) for c in parity_block(row, 0)]
    cyclic.extend((v, 2 * v + 5, 2 * v + 6) for v in range(1, 7))
    unsupported_count = checked(cyclic)
    assert unsupported_count["recognized"] and unsupported_count["status"] == "UNKNOWN"
    assert unsupported_count["decision_status"] == "SAT" and unsupported_count["witness_checked"]
    return dict(seed=SEED, random_strict_formula_checks=dict(outcomes),
                endpoint_path_controls=large, contradictory_core=no,
                no_parity_core=unknown, shared_leaf_rejected=sharing,
                empty_formula=empty, cyclic_count_with_sat_witness=unsupported_count)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "petal_results.json"
    evidence = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if path.read_text() != evidence:
            raise SystemExit("petal replay differs")
        print("Every strict petal check passed and petal_results.json matches.")
    else:
        path.write_text(evidence)
        print(f"Wrote {path.name}.")
