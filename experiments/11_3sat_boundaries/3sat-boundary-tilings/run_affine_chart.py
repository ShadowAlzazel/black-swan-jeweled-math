"""Exact controls for the observable-coordinate transformation."""

import argparse
import json
from pathlib import Path
import random

from affine_chart import decide_affine
from affine_sat import parity_block, count_models
from run_experiments import pad_binary, signed_triples, truth_status
from symbolic_boundary import selector_encoding, satisfied

HERE = Path(__file__).resolve().parent
SEED = 119771


def checked(n, clauses, budget):
    result = decide_affine(n, clauses, budget)
    witness = result.pop("witness")
    result["witness_checked"] = witness is not None
    if witness is not None:
        assert satisfied(clauses, witness)
    return result


def dense_chart(q, twisted):
    rng = random.Random(SEED + q)
    rows = [1 << i for i in range(q)]
    for _ in range(4 * q * q):
        i, j = rng.sample(range(q), 2)
        rows[i] ^= rows[j]
    assert min(map(int.bit_count, rows)) >= 2
    private_count = sum(mask.bit_count() - 2 for mask in rows)
    latent_start = q + private_count + 1
    fresh = q + 1
    formula = []
    for output, mask in enumerate(rows, 1):
        inputs = [latent_start + i for i in range(q) if mask >> i & 1]
        previous = inputs[0]
        for variable in inputs[1:-1]:
            formula.extend(parity_block((previous, variable, fresh), 0))
            previous = fresh
            fresh += 1
        formula.extend(parity_block((previous, inputs[-1], output), rng.randrange(2)))
    assert fresh == latent_start
    n = latent_start + q - 1
    binary = []
    for variable in range(1, q + 1):
        neighbor = variable + 1 if variable < q else 1
        if twisted and variable == q:
            neighbor = -neighbor
        binary.extend(((-variable, neighbor), (variable, -neighbor)))
    formula.extend(pad_binary(binary, n))
    return n + len(binary), formula


def mixed_encoding(clauses):
    triples, binary = selector_encoding(clauses)
    last = max(v for triple in triples for v in triple)
    strict = [c for triple in triples for c in parity_block(triple, 1)]
    strict.extend(pad_binary(binary, last))
    return last + len(binary), strict


def run():
    triple = signed_triples((1, 2, 3))
    for mask in range(256):
        f = [c for i, c in enumerate(triple) if mask >> i & 1]
        assert checked(3, f, 3)["status"] == truth_status(f, 3)
    rng = random.Random(SEED)
    random_counts = {"SAT": 0, "UNSAT": 0}
    capped = {"SAT": 0, "UNSAT": 0, "UNKNOWN": 0}
    for test in range(180):
        n = rng.randint(3, 9)
        f = [tuple(v if rng.randrange(2) else -v for v in rng.sample(range(1, n + 1), 3))
             for _ in range(4 * n + test % 3)]
        for _ in range(test % 4):
            f.extend(parity_block(tuple(rng.sample(range(1, n + 1), 3)), rng.randrange(2)))
        expected = truth_status(f, n)
        random_counts[expected] += 1
        assert checked(n, f, n)["status"] == expected
        limited = checked(n, f, 1)["status"]
        assert limited in (expected, "UNKNOWN")
        capped[limited] += 1
    dense = []
    for q in (12, 32):
        for twist in (False, True):
            n, f = dense_chart(q, twist)
            r = checked(n, f, 0)
            assert r["status"] == ("UNSAT" if twist else "SAT")
            assert r["chart_maximum_factor_bits"] == 2
            old = count_models(n, f, rank_limit=12)
            assert old["status"] == "UNKNOWN"
            dense.append(dict(observables=q, twisted=twist, variables=n, **r,
                              previous_joint_rank=old["residual_rank"],
                              previous_joint_status_at_rank_12=old["status"]))
    cases = []
    pool = [tuple(v if rng.randrange(2) else -v for v in rng.sample(range(1, 7), 3))
            for _ in range(1000)]
    for _ in range(20):
        original = rng.sample(pool, 26)
        expected = truth_status(original, 6)
        n, encoded = mixed_encoding(original)
        limited = checked(n, encoded, 0)
        enough = checked(n, encoded, 6)
        assert enough["status"] == expected
        assert limited["status"] in (expected, "UNKNOWN")
        cases.append(dict(original_status=expected, budget_zero=limited["status"],
                          budget_six_status=enough["status"], branches=enough["branches"],
                          found_cut_size=len(enough["cut"] or [])))
    empty = checked(5, [], 0)
    assert empty["status"] == "SAT"
    sparse = checked(10**20, [(1, 10**20 - 1, 10**20)], 1)
    assert sparse["status"] == "SAT" and sparse["occurring_variables"] == 3
    return dict(seed=SEED, one_triple_formulas=256, random_truth_counts=random_counts,
                random_budget_one=capped, dense_affine_controls=dense,
                selector_cases=cases, empty_formula=empty, sparse_labels=sparse)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "affine_chart_results.json"
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if path.read_text() != text:
            raise SystemExit("affine chart replay differs")
        print("All affine chart checks passed and saved results match.")
    else:
        path.write_text(text)
        print(f"Wrote {path.name}.")
