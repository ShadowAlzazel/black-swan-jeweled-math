"""Exhaustive and sampled controls for the universal signed-NAE transport."""

import argparse
import json
from pathlib import Path
import random

from nae_reduction import (
    all_small_skeleton_ranks, encode, extend_source, holds, lift_source, skeleton_rank,
)

HERE = Path(__file__).resolve().parent
SEED = 641903


def assignment(mask, variables):
    return {v: bool(mask >> i & 1) for i, v in enumerate(variables)}


def run():
    local = 0
    for pattern in range(8):
        clause = tuple(-v if pattern >> (v - 1) & 1 else v for v in (1, 2, 3))
        encoded = encode([clause])
        for mask in range(8):
            source = assignment(mask, (1, 2, 3))
            expected = holds([clause], source)
            for anchor in (False, True):
                lifts = []
                for selector in (False, True):
                    candidate = {i: value ^ anchor for i, value in source.items()}
                    candidate[encoded["anchor"]] = anchor
                    candidate[encoded["selectors"][0]] = selector
                    if holds(encoded["clauses"], candidate):
                        assert lift_source(encoded, candidate) == source
                        lifts.append(candidate)
                assert bool(lifts) == expected
                if expected:
                    assert lift_source(encoded, extend_source(encoded, source, anchor)) == source
                local += 1
    rng = random.Random(SEED)
    formula_cases, assignment_cases = 0, 0
    for _ in range(60):
        n = rng.randrange(3, 6)
        source = [tuple(v if rng.randrange(2) else -v for v in rng.sample(range(1, n + 1), 3))
                  for _ in range(rng.randrange(1, 6))]
        encoded = encode(source)
        recovered = set()
        for mask in range(1 << encoded["variables"]):
            values = assignment(mask, range(1, encoded["variables"] + 1))
            if holds(encoded["clauses"], values):
                witness = lift_source(encoded, values)
                recovered.add(tuple(witness[v] for v in encoded["original_variables"]))
            assignment_cases += 1
        expected = set()
        used = encoded["original_variables"]
        for mask in range(1 << len(used)):
            values = assignment(mask, used)
            if holds(source, values):
                expected.add(tuple(values[v] for v in used))
                for anchor in (False, True):
                    assert lift_source(encoded, extend_source(encoded, values, anchor)) == values
        assert recovered == expected
        formula_cases += 1
    source_no = [tuple(-v if mask >> (v - 1) & 1 else v for v in (1, 2, 3))
                 for mask in range(8)]
    encoded_no = encode(source_no)
    assert not any(holds(encoded_no["clauses"],
                         assignment(mask, range(1, encoded_no["variables"] + 1)))
                   for mask in range(1 << encoded_no["variables"]))
    skeletons = []
    for count in range(1, 5):
        encoded = encode(source_no[:count])
        ranks = all_small_skeleton_ranks(encoded)
        skeletons.append(dict(source_clauses=count, source_variables=3,
                              local_pair_choices=len(ranks), minimum_cycle_rank=min(ranks),
                              maximum_cycle_rank=max(ranks),
                              proved_lower_bound=encoded["cycle_rank_lower_bound"]))
    high = []
    for n in (6, 12, 24):
        source = set()
        while len(source) < 4 * n:
            clause = tuple(sorted((v if rng.randrange(2) else -v
                                   for v in rng.sample(range(1, n + 1), 3)), key=abs))
            source.add(clause)
        encoded = encode(source)
        ranks = [skeleton_rank(encoded, [rng.randrange(3) for _ in encoded["nae_factors"]])
                 for _ in range(120)]
        high.append(dict(source_variables=len(encoded["original_variables"]),
                         source_clauses=len(encoded["source_clauses"]),
                         encoded_variables=encoded["variables"],
                         encoded_clauses=len(encoded["clauses"]),
                         proved_all_choices_cycle_lower_bound=encoded["cycle_rank_lower_bound"],
                         sampled_choices=len(ranks), sampled_minimum=min(ranks),
                         sampled_maximum=max(ranks)))
    sparse = encode([(1, -(10**25), 10**25 - 1)])
    assert sparse["variables"] == 5
    return dict(seed=SEED, signed_clause_fixed_anchor_cases=local,
                whole_formula_truth_table_cases=formula_cases,
                whole_encoded_assignments_checked=assignment_cases,
                unsat_control=dict(source_variables=3, source_clauses=8,
                                   encoded_variables=encoded_no["variables"],
                                   encoded_clauses=len(encoded_no["clauses"]),
                                   encoded_models=0,
                                   all_choices_cycle_lower_bound=encoded_no["cycle_rank_lower_bound"]),
                all_pair_choices_small=skeletons, larger_sampled_skeletons=high,
                sparse_original_identifiers_preserved=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "reduction_results.json"
    output = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if path.read_text() != output:
            raise SystemExit("NAE reduction replay differs")
        print("NAE reduction checks passed and saved results match.")
    else:
        path.write_text(output)
        print(f"Wrote {path.name}.")
