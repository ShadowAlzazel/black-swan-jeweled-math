"""Replay exact closure-union controls and independent truth tables."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import random
import sys

from closure_parity import decide_closures

HERE = Path(__file__).resolve().parent
BRANCHING = HERE.parent / "3sat-boundary-branching"
if str(BRANCHING) not in sys.path:
    sys.path.append(str(BRANCHING))
from difference_transport import decide_difference, transport
from symbolic_boundary import binary_sweep, normalize

SEED = 647320


def word(values, supports):
    return tuple(sum(values[v] for v in support) % 2 for support in supports)


def accepts(values, clauses):
    return all(any(values[abs(lit)] == (lit > 0) for lit in clause)
               for clause in clauses)


def truth_syndromes(n, clauses, supports):
    syndromes = set()
    for bits in product((0, 1), repeat=n):
        values = dict(enumerate(bits, 1))
        if accepts(values, clauses):
            syndromes.add(word(values, supports))
    return syndromes


def checked(n, clauses, supports, charges, **limits):
    report = decide_closures(n, clauses, zip(supports, charges), **limits)
    witness = report["witness"]
    if report["status"] == "SAT":
        assert accepts(witness, clauses)
        assert word(witness, supports) == tuple(charges)
    else:
        assert witness is None
    return report


def fano_control():
    lines = ((1, 2, 3), (1, 4, 5), (1, 6, 7), (2, 4, 6),
             (2, 5, 7), (3, 4, 7), (3, 5, 6))
    formula = [clause for line in lines for clause in (line, tuple(-v for v in line))]
    assert not truth_syndromes(7, formula, [])
    old = decide_difference(7, formula)
    assert old["status"] == "UNKNOWN"
    data = transport(7, formula)
    assert len(data["components"]) == 1
    component = data["components"][0]
    binary = component["binary"]
    support = component["cycles"]
    model, _, _ = binary_sweep(normalize(binary), component["edges"])
    assert model is not None
    report = checked(len(data["edges"]), binary, support, [0] * len(support))
    assert report["status"] == "UNSAT" and report["parity_rank"] == 8
    limited = checked(len(data["edges"]), binary, support, [0] * len(support), rank_limit=7)
    assert limited["status"] == "UNKNOWN" and limited["candidates_checked"] == 0
    return dict(source_clauses=len(formula), source_variables=7,
                previous_transport_status=old["status"], binary_relaxation="SAT",
                lift_status="UNSAT", solver=report, capped_rank_seven=limited["status"])


def small_census():
    rng = random.Random(SEED)
    outcomes, ranks, minimum_closures = Counter(), Counter(), Counter()
    formulas = 200
    for test in range(formulas):
        n = rng.randrange(2, 9)
        planted = [rng.getrandbits(1) for _ in range(n)]
        clauses = []
        for _ in range(rng.randrange(0, 3 * n + 1)):
            clause = tuple(v if rng.getrandbits(1) else -v
                           for v in rng.sample(range(1, n + 1), rng.randrange(1, 3)))
            if test % 4 or any(planted[abs(v) - 1] == (v > 0) for v in clause):
                clauses.append(clause)
        supports = [tuple(rng.randrange(1, n + 1) for _ in range(rng.randrange(n + 1)))
                    for _ in range(rng.randrange(1, 5))]
        feasible = truth_syndromes(n, clauses, supports)
        for charges in product((0, 1), repeat=len(supports)):
            expected = "SAT" if charges in feasible else "UNSAT"
            report = checked(n, clauses, supports, charges)
            assert report["status"] == expected
            outcomes[expected] += 1
            ranks[report["parity_rank"]] += 1
            if expected == "SAT":
                minimum_closures[report["witness_closures"]] += 1
    return dict(formulas=formulas, seed=SEED, syndrome_decisions=sum(outcomes.values()),
                status_counts=dict(outcomes), rank_counts=dict(ranks),
                minimum_closure_counts=dict(minimum_closures))


def run():
    # Positive variables x,y both imply the shared z. The witness is the union,
    # while the symmetric difference of the two closures omits z.
    clauses = [(-1, 3), (-2, 3)]
    supports, charges = [[1, 3], [2]], [0, 1]
    overlap = checked(3, clauses, supports, charges)
    assert overlap["witness"] == {1: True, 2: True, 3: True}
    assert overlap["witness_closures"] == 2
    cap = checked(3, clauses, supports, charges, candidate_limit=0)
    assert cap["status"] == "UNKNOWN" and cap["candidates_checked"] == 0

    sparse = 10**30
    sparse_case = checked(sparse, [(-sparse, 1)], [[sparse - 1, sparse - 1, sparse]], [1])
    assert sparse_case["occurring_variables"] == 3
    assert sparse_case["witness"][sparse] and sparse_case["witness"][1]
    duplicate = checked(2, [], [[1, 2], [2, 1]], [1, 1], rank_limit=1)
    assert duplicate["status"] == "SAT" and duplicate["parity_rank"] == 1
    contradiction = checked(2, [], [[1], [2], [2, 1]], [0, 1, 0], rank_limit=0)
    assert contradiction["status"] == "UNSAT" and contradiction["conflicting_row_indices"] == [0, 1, 2]
    empty = checked(0, [], [], [])
    assert empty["status"] == "SAT" and empty["witness"] == {}
    binary_conflict = checked(1, [(1,), (-1,)], [[1]], [1], rank_limit=0)
    assert binary_conflict["status"] == "UNSAT"
    cancel_conflict = checked(1, [], [[1, 1]], [1])
    assert cancel_conflict["status"] == "UNSAT" and cancel_conflict["parity_rank"] == 0
    return dict(overlapping_rank_two=overlap, zero_candidate_limit=cap,
                sparse_labels=sparse_case, dependent_rows=duplicate,
                conflicting_rows=contradiction, empty_input=empty,
                binary_conflict=binary_conflict, repeated_index_conflict=cancel_conflict,
                fano_plane=fano_control(), truth_census=small_census())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "closure_results.json"
    serialized = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if path.read_text() != serialized:
            raise SystemExit("parity closure replay differs")
        print("All parity closure controls passed and saved results match.")
    else:
        path.write_text(serialized)
        print(f"Wrote {path.name}.")
