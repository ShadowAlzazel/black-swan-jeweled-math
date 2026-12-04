"""Truth checks and wide-grid controls for the single-parity binary solver."""

import argparse
import json
import random
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from grid_boundaries import grid_edges
from one_xor_2sat import decide_one_xor
from symbolic_boundary import selector_encoding

HERE = Path(__file__).resolve().parent
SEED = 820263


def holds(clauses, mask):
    return all(any(bool(mask & (1 << (abs(lit) - 1))) == (lit > 0) for lit in clause)
               for clause in clauses)


def expected(clauses, n, support, rhs):
    return any(holds(clauses, mask) and sum((mask >> (v - 1)) & 1 for v in support) % 2 == rhs
               for mask in range(1 << n))


def checked(n, clauses, support, rhs):
    result = decide_one_xor(n, clauses, support, rhs)
    witness = result.pop("witness")
    if witness is not None:
        assert all(any(witness[abs(lit)] == (lit > 0) for lit in clause) for clause in clauses)
        assert sum(witness[v] for v in support) % 2 == rhs
    result["witness_checked"] = witness is not None
    return result


def small_exhaustive():
    # Every subset of these eight signed binary clauses, each parity support,
    # and both right sides. The remaining variable pair occurs in random tests.
    clauses = [(s * a, t * b) for a, b in ((1, 2), (2, 3))
               for s, t in product((1, -1), repeat=2)]
    statuses = Counter()
    for choice in range(1 << len(clauses)):
        formula = [c for j, c in enumerate(clauses) if choice >> j & 1]
        for mask in range(8):
            support = [v for v in range(1, 4) if mask >> (v - 1) & 1]
            for rhs in (0, 1):
                result = checked(3, formula, support, rhs)
                answer = "SAT" if expected(formula, 3, support, rhs) else "UNSAT"
                assert result["status"] == answer
                statuses[answer] += 1
    return dict(formulas=256, supports_per_formula=8, right_sides_per_support=2,
                decisions=dict(statuses))


def random_checks():
    rng = random.Random(SEED)
    counts = Counter()
    tested = 0
    attempts = 0
    max_closures = 0
    while min(counts.get(s, 0) for s in ("SAT", "UNSAT")) < 120:
        attempts += 1
        n = rng.randrange(3, 10)
        pool = [(s * a, t * b) for a, b in combinations(range(1, n + 1), 2)
                for s, t in product((1, -1), repeat=2)]
        formula = rng.sample(pool, min(len(pool), rng.randrange(n, 3 * n + 1)))
        if rng.random() < 0.3:
            v = rng.randrange(1, n + 1)
            formula.append((v if rng.random() < 0.5 else -v,))
        support = rng.sample(range(1, n + 1), rng.randrange(n + 1))
        rhs = rng.randrange(2)
        answer = "SAT" if expected(formula, n, support, rhs) else "UNSAT"
        if counts[answer] >= 120:
            continue
        result = checked(n, formula, support, rhs)
        assert result["status"] == answer
        assert result["closures_tested"] <= n
        max_closures = max(max_closures, result["closures_tested"])
        counts[answer] += 1
        tested += 1
    return dict(seed=SEED, variables_min=3, variables_max=9, tested=tested,
                generated=attempts, decisions=dict(counts), maximum_closures=max_closures)


def paired_grid(k):
    """A grid of free bits, each paired to a signed duplicate."""
    vertices = k * k
    clauses = []
    charge = 0
    for v in range(1, vertices + 1):
        u = vertices + v
        sign = int(v % 3 == 0)
        charge ^= sign
        if sign:
            clauses.extend(((v, u), (-v, -u)))
        else:
            clauses.extend(((-v, u), (v, -u)))
    clauses.extend((u + 1, v + 1) for u, v in grid_edges(k, k))
    return clauses, charge


def wide_controls():
    records = []
    for k in (8, 16, 24):
        clauses, charge = paired_grid(k)
        n = 2 * k * k
        support = list(range(1, n + 1))
        for rhs in (charge, charge ^ 1):
            result = checked(n, clauses, support, rhs)
            assert result["status"] == ("SAT" if rhs == charge else "UNSAT")
            records.append(dict(side=k, variables=n, binary_clauses=len(clauses),
                                parity_rhs=rhs, forced_total_parity=charge,
                                affine_projection_rank=n - 1, **result))
    # An arbitrary support can vary even when the total parity is fixed.
    clauses, charge = paired_grid(16)
    for rhs in (0, 1):
        result = checked(512, clauses, [1], rhs)
        assert result["status"] == "SAT"
        records.append(dict(side=16, variables=512, binary_clauses=len(clauses),
                            parity_support=[1], parity_rhs=rhs, **result))
    return records


def edge_checks():
    large = 10**20
    cases = [
        (0, [], [], 0, "SAT"), (0, [], [], 1, "UNSAT"),
        (2, [()], [1], 0, "UNSAT"),
        (2, [(1, -1)], [2, 2], 0, "SAT"),
        (2, [(1,), (-1,)], [2], 1, "UNSAT"),
        (3, [(1, 2), (-1, -2)], [1, 2], 0, "UNSAT"),
        (3, [(1, 2), (-1, -2)], [1, 2], 1, "SAT"),
        (large, [], [], 0, "SAT"),
        (large, [(-large, large - 11)], [large], 1, "SAT"),
        (large, [(-large,)], [large], 1, "UNSAT"),
        (large, [(1, -1)], [large, large], 0, "SAT"),
    ]
    for n, formula, support, rhs, answer in cases:
        result = decide_one_xor(n, formula, support, rhs)
        assert result["status"] == answer
        occurring = {abs(lit) for clause in formula for lit in clause} | set(support)
        assert result["occurring_variables"] == len(occurring)
        if result["witness"] is not None:
            assert set(result["witness"]) == occurring
            assert all(any(result["witness"][abs(lit)] == (lit > 0) for lit in clause)
                       for clause in formula)
            assert sum(result["witness"][v] for v in support) % 2 == rhs
    return len(cases)


def vector_span_obstruction():
    """Two reachable-set syndrome vectors span an infeasible target."""
    formula = [(-1, 2)]
    closures = ({2}, {1, 2})
    vectors = [[int(v in reached) for v in (1, 2)] for reached in closures]
    assert vectors == [[0, 1], [1, 1]]
    assert all(holds(formula, sum(1 << (v - 1) for v in reached)) for reached in closures)
    target = [a ^ b for a, b in zip(*vectors)]
    assert target == [1, 0] and not holds(formula, 1)
    return dict(binary_clause=[-1, 2], feasible_closure_syndromes=vectors,
                target_in_their_linear_span=target, target_feasible=False)


def exchange_blind_spot():
    """A and H have no useful messages of the other's type, yet A and H is UNSAT."""
    source = [tuple(s * v for v, s in zip((1, 2, 3), signs))
              for signs in product((1, -1), repeat=3)]
    rows, binary = selector_encoding(source)
    n = 3 + 3 * len(source)
    assert not any(holds(source, mask) for mask in range(8))
    # H has the all-zero model and all coordinate directions in its affine hull.
    assert holds(binary, 0)
    directions = set()
    for v in range(1, 4):
        assert holds(binary, 1 << (v - 1))
        directions.add(1 << (v - 1))
    for selector_row, clause in zip(rows, source):
        for selector, literal in zip(selector_row, clause):
            fixed = 1 << (literal - 1) if literal > 0 else 0
            moved = fixed | (1 << (selector - 1))
            assert holds(binary, fixed) and holds(binary, moved)
            directions.add(fixed ^ moved)
    assert directions == {1 << v for v in range(n)}
    # Every assignment on every pair extends to A. Hence A has no nontrivial
    # binary or unary implicate, including between two bits in one parity row.
    pair_checks = 0
    for a, b in combinations(range(1, n + 1), 2):
        for va, vb in product((0, 1), repeat=2):
            values = dict.fromkeys(range(1, n + 1), 0)
            values[a], values[b] = va, vb
            for row in rows:
                free = next(v for v in row if v not in (a, b))
                values[free] ^= 1 ^ (sum(values[v] for v in row) % 2)
            assert values[a] == va and values[b] == vb
            assert all(sum(values[v] for v in row) % 2 == 1 for row in rows)
            pair_checks += 1
    return dict(source_variables=3, source_clauses=8, source_models=0,
                transformed_variables=n, disjoint_parity_rows=len(rows),
                binary_implications=len(binary), affine_hull_rank_of_binary_models=n,
                affine_pair_projection_checks=pair_checks,
                nontrivial_binary_implicates_of_affine_part=0)


def run():
    return dict(exhaustive=small_exhaustive(), random=random_checks(),
                wide_controls=wide_controls(), edge_cases=edge_checks(),
                exchange_blind_spot=exchange_blind_spot(),
                vector_span_obstruction=vector_span_obstruction())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--output", type=Path, default=HERE / "one_xor_results.json")
    args = parser.parse_args()
    serialized = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.verify:
        if args.output.read_text() != serialized:
            raise SystemExit("single-parity replay differs from saved results")
        print("Every single-parity check passed and saved results match.")
    else:
        args.output.write_text(serialized)
        print(f"Wrote {args.output.name}.")
