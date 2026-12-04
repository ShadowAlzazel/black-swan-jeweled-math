"""Exact small truth tables and large path controls for dual parity contraction."""

import argparse
from collections import Counter
import json
from pathlib import Path
import random

from dual_parity import count_dual_forest, witness_dual_forest

HERE = Path(__file__).resolve().parent
SEED = 263151


def brute(weights, rows, rhs):
    total = 0
    for state in range(1 << len(weights)):
        if any(sum(state >> v & 1 for v in row) % 2 != b for row, b in zip(rows, rhs)):
            continue
        value = 1
        for v, pair in enumerate(weights):
            value *= pair[state >> v & 1]
        total += value
    return total


def path_system(size, unary=True):
    rows = [[] for _ in range(size)]
    weights = []
    if unary:
        for i in range(size):
            rows[i].append(len(weights))
            weights.append((3, 4))
    for i in range(size - 1):
        variable = len(weights)
        weights.append((3, 4))
        rows[i].append(variable)
        rows[i + 1].append(variable)
    return weights, rows


def primal_path_count(rhs):
    values = [1, 0]
    for i, b in enumerate(rhs):
        next_values = [0, 0]
        for left in (0, 1):
            for right in ((0, 1) if i + 1 < len(rhs) else (0,)):
                value = values[left] * (3, 4)[b ^ left ^ right]
                if i + 1 < len(rhs):
                    value *= (3, 4)[right]
                next_values[right] += value
        values = next_values
    return values[0]


def run():
    full = Counter()
    for matrix in range(1 << 9):
        rows = [[v for v in range(3) if matrix >> (3 * r + v) & 1] for r in range(3)]
        for target in range(8):
            rhs = [target >> r & 1 for r in range(3)]
            result = count_dual_forest([(3, 4)] * 3, rows, rhs)
            if result["status"] != "UNKNOWN":
                assert result["count"] == brute([(3, 4)] * 3, rows, rhs)
                checked = witness_dual_forest([(3, 4)] * 3, rows, rhs)
                assert checked["status"] == result["status"]
            full[result["status"]] += 1
    rng = random.Random(SEED)
    random_outcomes = Counter()
    for _ in range(180):
        size = rng.randrange(7)
        columns = []
        for r in range(1, size):
            if rng.randrange(4):
                column = (r, rng.randrange(r))
                columns.extend([column] * rng.randrange(1, 3))
        for _ in range(rng.randrange(4)):
            columns.append((rng.randrange(size),) if size else ())
        if rng.randrange(2):
            columns.append(())
        weights = [(rng.randrange(5), rng.randrange(5)) for _ in columns]
        rows = [[v for v, column in enumerate(columns) if r in column] for r in range(size)]
        rhs = [rng.randrange(2) for _ in range(size)]
        result = witness_dual_forest(weights, rows, rhs)
        assert result["status"] != "UNKNOWN"
        assert result["count"] == brute(weights, rows, rhs)
        random_outcomes[result["status"]] += 1
    large = []
    for size in (120, 1000):
        weights, rows = path_system(size)
        rhs = [int(r % 3 == 1) for r in range(size)]
        result = count_dual_forest(weights, rows, rhs)
        assert result["count"] == primal_path_count(rhs)
        assert result["status"] == "SAT"
        large.append(dict(kind="private_and_shared_bits", affine_rank=size,
                          kernel_dimension=size - 1, **result))
        weights, rows = path_system(size, unary=False)
        rhs = [0] * size
        even = count_dual_forest(weights, rows, rhs)
        assert even["count"] == 3**(size - 1)
        rhs[0] = 1
        odd = count_dual_forest(weights, rows, rhs)
        assert odd["status"] == "UNSAT" and odd["signed_numerator"] == 0
        large.append(dict(kind="dependent_rows_consistent", affine_rank=size - 1,
                          kernel_dimension=0, **even))
        large.append(dict(kind="dependent_rows_odd_charge", affine_rank=size - 1,
                          kernel_dimension=0, **odd))
    parallel = count_dual_forest([(3, 4), (2, 5)], [[0, 1], [0, 1]], [1, 1])
    assert parallel["dual_edges"] == 1 and parallel["count"] == 23
    repeated = count_dual_forest([(3, 4)], [[0, 0]], [0])
    assert repeated["count"] == 7
    empty = count_dual_forest([], [], [])
    assert empty["count"] == 1
    unsupported = [
        count_dual_forest([(1, 1)], [[0], [0], [0]], [0, 0, 0]),
        count_dual_forest([(1, 1)] * 3, [[0, 2], [0, 1], [1, 2]], [0, 0, 0]),
    ]
    assert all(r["status"] == "UNKNOWN" for r in unsupported)
    return dict(seed=SEED, full_three_by_three_matrix_cases=dict(full),
                random_forest_cases=dict(random_outcomes), large_path_controls=large,
                parallel_columns=parallel, repeated_row_index=repeated, empty_system=empty,
                unsupported_controls=unsupported)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "dual_results.json"
    evidence = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.verify:
        if path.read_text() != evidence:
            raise SystemExit("dual replay differs")
        print("Every dual count passed and dual_results.json matches.")
    else:
        path.write_text(evidence)
        print(f"Wrote {path.name}.")
