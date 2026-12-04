"""Truth-table and complementary-family checks through the combined entry point."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import random

from jewel_solver import decide
from nae_reduction import encode
from run_adaptive import tree_flowers, truth_status
from run_difference import paired
from run_affine_chart import dense_chart
from symbolic_boundary import satisfied

HERE = Path(__file__).resolve().parent
SEED = 871351


def checked(clauses, depth, chart):
    result = decide(clauses, depth, chart)
    witness = result.pop("witness")
    result["witness_checked"] = witness is not None
    if witness is not None:
        assert satisfied(clauses, witness)
    return result


def run():
    families = []
    chain = [c for start in range(1, 119) for c in paired((start, start + 1, start + 2))]
    result = checked(chain, 0, 0)
    assert result["status"] == "SAT" and result["method"] == "difference_transport"
    families.append(dict(name="chain_120", result=result))
    for twisted in (False, True):
        _, f = dense_chart(12, twisted)
        result = checked(f, 0, 0)
        assert result["status"] == ("UNSAT" if twisted else "SAT")
        assert result["method"] == "affine_chart"
        families.append(dict(name="affine_cycle_twisted" if twisted else "affine_cycle", result=result))
    for bad in (False, True):
        clauses, _ = tree_flowers(6, bad)
        result = checked(clauses, 7, 0)
        assert result["status"] == ("UNSAT" if bad else "SAT")
        assert result["method"] == "adaptive_components"
        families.append(dict(name="separator_tree_no" if bad else "separator_tree_yes", result=result))
    rng = random.Random(SEED)
    outcomes = Counter()
    capped = Counter()
    for _ in range(100):
        n = rng.randrange(3, 9)
        f = [tuple(v if rng.randrange(2) else -v for v in rng.sample(range(1, n + 1), 3))
             for _ in range(4 * n + 1)]
        answer = truth_status(f)
        result = checked(f, n, 0)
        assert result["status"] == answer
        outcomes[answer] += 1
        limited = checked(f, 1, 0)["status"]
        assert limited in (answer, "UNKNOWN")
        capped[limited] += 1
    source_no = [tuple(-v if mask >> (v - 1) & 1 else v for v in (1, 2, 3))
                 for mask in range(8)]
    encoded_no = encode(source_no)
    control_no = checked(encoded_no["clauses"], 12, 0)
    assert control_no["status"] == "UNSAT"
    unresolved_rng = random.Random(20261204)
    unresolved = [tuple(v if unresolved_rng.randrange(2) else -v
                        for v in unresolved_rng.sample(range(1, 19), 3)) for _ in range(77)]
    limited = checked(unresolved, 4, 1)
    assert limited["status"] == "UNKNOWN"
    increased = checked(unresolved, 6, 1)
    assert increased["status"] == "SAT"
    known_witness = next(dict(zip(range(1, 19), bits))
                         for bits in product((False, True), repeat=18)
                         if satisfied(unresolved, dict(zip(range(1, 19), bits))))
    assert satisfied(unresolved, known_witness)
    return dict(seed=SEED, complementary_families=families,
                random_truth_counts=dict(outcomes), random_depth_one=dict(capped),
                arbitrary_3sat_encoding_no=control_no,
                default_limit_control=dict(seed=20261204, clauses=unresolved,
                                           known_status="SAT", checked_witness=known_witness,
                                           combined_result=limited,
                                           depth_six_result=increased))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "jewel_results.json"
    output = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    evidence = json.loads(output)
    control = evidence["default_limit_control"]["clauses"]
    dimacs = "p cnf 18 77\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in control)
    fixture = HERE / "default_unknown.cnf"
    if args.verify:
        if path.read_text() != output or fixture.read_text() != dimacs:
            raise SystemExit("combined-solver replay differs")
        print("Combined-solver checks passed and saved results match.")
    else:
        path.write_text(output)
        fixture.write_text(dimacs)
        print(f"Wrote {path.name}.")
