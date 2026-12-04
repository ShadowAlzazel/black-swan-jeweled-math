"""Reproduce exact phase channels, brute-force controls and cycle recurrences."""

import argparse
import json
from pathlib import Path
import random

from phase_tree import cycle_counts, forest_counts

HERE = Path(__file__).resolve().parent
SEED = 263137
COVER = 0, 1, 1, 1
EQUAL = 1, 0, 0, 1
UNEQUAL = 0, 1, 1, 0


def brute_counts(weights, edges, support):
    size = len(weights)
    counts = [0, 0]
    for mask in range(1 << size):
        value = 1
        for v, pair in enumerate(weights):
            value *= pair[(mask >> v) & 1]
        for u, v, table in edges:
            value *= table[2 * ((mask >> u) & 1) + ((mask >> v) & 1)]
        parity = sum((mask >> v) & 1 for v in support) % 2
        counts[parity] += value
    return counts


def lucas(n):
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def signed_petal_trace(n):
    a, b = 2, -4
    for _ in range(n):
        a, b = b, -4 * b - 12 * a
    return a


def explicit_petals(n):
    counts = [0, 0]
    for state in range(1 << (3 * n)):
        x = state & ((1 << n) - 1)
        if any(not ((x >> v & 1) or (x >> ((v + 1) % n) & 1)) for v in range(n)):
            continue
        if all((x >> v & 1) or (state >> (n + 2 * v) & 1)
               or (state >> (n + 2 * v + 1) & 1) for v in range(n)):
            counts[x.bit_count() % 2] += 1
    return counts


def run():
    rows = []
    for n in range(3, 11):
        tables = [COVER] * n
        edges = [(v, (v + 1) % n, COVER) for v in range(n)]
        for weights, label in (([(1, 1)] * n, "unweighted"), ([(3, 4)] * n, "private_petals")):
            result = cycle_counts(weights, tables, range(n))
            assert [result["even"], result["odd"]] == brute_counts(weights, edges, range(n))
            plus = lucas(n) if label == "unweighted" else 6**n + (-2)**n
            minus = (2 if n % 3 == 0 else -1) if label == "unweighted" else signed_petal_trace(n)
            assert result["ordinary_channel"] == plus and result["phase_channel"] == minus
            rows.append(dict(vertices=n, model=label, **result))
    rng = random.Random(SEED)
    random_trees = 0
    random_cycles = 0
    zeros = 0
    for test in range(160):
        n = rng.randrange(1, 11)
        weights = [(rng.randrange(1, 5), rng.randrange(1, 5)) for _ in range(n)]
        support = [v for v in range(n) if rng.randrange(2)]
        edges = [(v, rng.randrange(v), tuple(rng.randrange(2) for _ in range(4)))
                 for v in range(1, n) if rng.randrange(5)]
        result = forest_counts(weights, edges, support)
        expected = brute_counts(weights, edges, support)
        assert [result["even"], result["odd"]] == expected
        random_trees += 1
        zeros += sum(value == 0 for value in expected)
        if n >= 3:
            tables = [tuple(rng.randrange(2) for _ in range(4)) for _ in range(n)]
            edges = [(v, (v + 1) % n, table) for v, table in enumerate(tables)]
            result = cycle_counts(weights, tables, support)
            expected = brute_counts(weights, edges, support)
            assert [result["even"], result["odd"]] == expected
            random_cycles += 1
            zeros += sum(value == 0 for value in expected)
    even = cycle_counts([(3, 4)] * 12, [EQUAL] * 12, range(12))
    assert even["ordinary_channel"] == even["phase_channel"] == 3**12 + 4**12
    assert even["odd"] == 0
    twisted = cycle_counts([(3, 4)] * 12, [EQUAL] * 11 + [UNEQUAL], range(12))
    assert twisted["even"] == twisted["odd"] == 0
    for n in range(3, 7):
        weighted = cycle_counts([(3, 4)] * n, [COVER] * n, range(n))
        assert explicit_petals(n) == [weighted["even"], weighted["odd"]]
    empty = forest_counts([], [], [])
    assert empty["even"] == 1 and empty["odd"] == 0
    duplicate = forest_counts([(3, 4)], [], [0, 0])
    assert duplicate["even"] == 7 and duplicate["odd"] == 0
    try:
        forest_counts([(1, 1)] * 3, [(0, 1, COVER), (1, 2, COVER), (2, 0, COVER)], [])
    except ValueError:
        pass
    else:
        raise AssertionError("forest contraction must reject a cycle")
    large = []
    for n in (120, 1000):
        result = cycle_counts([(3, 4)] * n, [COVER] * n, range(n))
        assert result["ordinary_channel"] == 6**n + (-2)**n
        assert result["phase_channel"] == signed_petal_trace(n)
        large.append(dict(vertices=n, **result))
    return dict(seed=SEED, exhaustive_cycles=rows, random_forest_checks=random_trees,
                random_cycle_checks=random_cycles, zero_parity_counts_in_random_checks=zeros,
                equality_cycle_even=even, twisted_cycle=twisted,
                large_exact_recurrence_controls=large, explicit_strict_petals_vertices=[3, 4, 5, 6],
                edge_checks=3)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "phase_results.json"
    evidence = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.verify:
        if path.read_text() != evidence:
            raise SystemExit("phase replay differs")
        print("Every phase count passed and phase_results.json matches.")
    else:
        path.write_text(evidence)
        print(f"Wrote {path.name}.")
