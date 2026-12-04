"""Reproduce signed-NAE difference transport and basis-invariant lower bounds."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
import json
from pathlib import Path
import random

from difference_transport import decide_difference, transport
from symbolic_boundary import binary_sweep, normalize, satisfied

HERE = Path(__file__).resolve().parent
SEED = 393106


def paired(literals):
    return [tuple(literals), tuple(-v for v in literals)]


def binary_as_nae(triple, signs):
    """The two signed difference literals give the specified binary polarities."""
    first, second = (not positive for positive in signs)
    negated = (False, first, first != second)
    return paired(tuple(-v if sign else v for v, sign in zip(triple, negated)))


def truth_status(n, clauses):
    for values in product((False, True), repeat=n):
        if satisfied(clauses, dict(enumerate(values, 1))):
            return "SAT"
    return "UNSAT"


def checked(n, clauses):
    result = decide_difference(n, clauses)
    witness = result.pop("witness")
    result["witness_checked"] = witness is not None
    if witness is not None:
        assert satisfied(clauses, witness)
    return result


def one_cycle(twisted):
    formula = []
    for signs in ((True, True), (True, False), (False, True)):
        formula.extend(binary_as_nae((1, 2, 3), signs))
    for signs in ((twisted, True), (twisted, False)):
        formula.extend(binary_as_nae((1, 3, 4), signs))
    return formula


def binary_relaxation(n, formula):
    data = transport(n, formula)
    values = {}
    for component in data["components"]:
        model, _, _ = binary_sweep(normalize(component["binary"]), component["edges"])
        if model is None:
            return "UNSAT"
        values.update(model)
    return "SAT"


def small_checks():
    path_pool = [c for triple in ((1, 2, 3), (1, 3, 4))
                 for signs in product((False, True), repeat=2)
                 for c in [binary_as_nae(triple, signs)]]
    statuses = Counter()
    for choice in range(1 << len(path_pool)):
        formula = [c for i, pair in enumerate(path_pool) if choice >> i & 1 for c in pair]
        expected = truth_status(4, formula)
        result = checked(4, formula)
        assert result["status"] == expected
        statuses[expected] += 1
    rng = random.Random(SEED)
    random_results = Counter()
    unknown_truths = Counter()
    for _ in range(300):
        n = rng.randrange(3, 10)
        formula = []
        for _ in range(rng.randrange(1, 3 * n + 1)):
            triple = sorted(rng.sample(range(1, n + 1), 3))
            formula.extend(binary_as_nae(triple, (bool(rng.getrandbits(1)), bool(rng.getrandbits(1)))))
        expected = truth_status(n, formula)
        result = checked(n, formula)
        assert result["status"] in (expected, "UNKNOWN")
        random_results[result["status"]] += 1
        if result["status"] == "UNKNOWN":
            unknown_truths[expected] += 1
    return dict(exhaustive_four_variable_subsets=256, exhaustive_statuses=dict(statuses),
                random_formulas=300, random_seed=SEED, random_statuses=dict(random_results),
                unknown_truth_statuses=dict(unknown_truths))


def basis_of(space):
    pivots = {}
    result = []
    for value in sorted(space):
        original = value
        while value:
            at = value.bit_length() - 1
            if at not in pivots:
                pivots[at] = value
                result.append(original)
                break
            value ^= pivots[at]
    return result


def subspace_audit():
    """Every subspace of dimensions zero through two in the six-bit dual space."""
    levels = [{frozenset({0})}]
    for _ in range(2):
        following = set()
        for space in levels[-1]:
            for value in range(1, 64):
                if value not in space:
                    following.add(space | frozenset(value ^ old for old in space))
        levels.append(following)
    assert [len(level) for level in levels] == [1, 63, 651]
    block_spaces = (frozenset(range(8)), frozenset(8 * v for v in range(8)))
    records = []
    fiber_checks = 0
    for dimension, level in enumerate(levels):
        hits_both = 0
        for space in level:
            basis = basis_of(space)
            fibers = defaultdict(list)
            for state in range(64):
                signature = tuple((state & form).bit_count() % 2 for form in basis)
                fibers[signature].append(state)
            hits_both += int(all(len(space & block) > 1 for block in block_spaces))
            for block_id, block in enumerate(block_spaces):
                intersection_dimension = (len(space & block)).bit_length() - 1
                for states in fibers.values():
                    images = Counter((state >> (3 * block_id)) & 7 for state in states)
                    assert len(images) == 1 << (3 - intersection_dimension)
                    if intersection_dimension == 0:
                        assert images[0] * 8 == len(states)
                    fiber_checks += 1
        records.append(dict(conditioned_rank=dimension, subspaces=len(level), hits_both=hits_both))
    assert [r["hits_both"] for r in records] == [0, 0, 49]
    return dict(ambient_bits=6, disjoint_clause_normal_dimensions=[3, 3],
                subspace_levels=records, clause_fiber_checks=fiber_checks)


def run():
    chain = [c for i in range(1, 119) for c in paired((i, i + 1, i + 2))]
    chain_result = checked(120, chain)
    assert chain_result["status"] == "SAT" and chain_result["maximum_cycle_rank"] == 0
    certificate = [list(range(i, i + 3)) for i in range(1, 119, 3)]
    certificate_rows = {1 << (v - 1) for triple in certificate for v in triple}
    certificate_rank = len(basis_of(certificate_rows))
    attaining_cut = list(range(3, 121, 3))
    assert certificate_rank == 3 * len(certificate) == 120
    assert all(set(range(i, i + 3)) & set(attaining_cut) for i in range(1, 119))
    cycles = []
    for twist in (False, True):
        formula = one_cycle(twist)
        result = checked(4, formula)
        expected = "UNSAT" if twist else "SAT"
        assert result["status"] == truth_status(4, formula) == expected
        assert binary_relaxation(4, formula) == "SAT"
        cycles.append(dict(twisted=twist, binary_relaxation="SAT", **result))
    fano_lines = ((1, 2, 3), (1, 4, 5), (1, 6, 7), (2, 4, 6),
                  (2, 5, 7), (3, 4, 7), (3, 5, 6))
    fano = [c for line in fano_lines for c in paired(line)]
    fano_result = checked(7, fano)
    assert truth_status(7, fano) == "UNSAT"
    assert binary_relaxation(7, fano) == "SAT" and fano_result["status"] == "UNKNOWN"
    sparse = checked(10**20, paired((1, 10**20 - 1, 10**20)))
    assert sparse["status"] == "SAT"
    unsupported = checked(3, [(1, 2, 3)])
    assert unsupported["status"] == "UNKNOWN"
    return dict(truth_checks=small_checks(), six_bit_all_subspace_audit=subspace_audit(),
                chain_120=dict(per_original_factor_cut_minimum_over_all_bases=len(certificate),
                               direct_sum_triples=certificate, certificate_rank=certificate_rank,
                               attaining_coordinate_cut=attaining_cut, **chain_result),
                one_cycle_controls=cycles,
                fano_plane=dict(truth_status="UNSAT", binary_relaxation="SAT", **fano_result),
                sparse_identifiers=sparse, unpaired_input=unsupported)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    target = HERE / "difference_results.json"
    serialized = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.verify:
        if target.read_text() != serialized:
            raise SystemExit("difference transport replay differs")
        print("Difference transport and all-bases checks passed and saved results match.")
    else:
        target.write_text(serialized)
        print(f"Wrote {target.name}.")
