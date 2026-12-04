"""Exact symmetry and labelled-future controls. Uses only the standard library."""

import argparse
import json
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent


def future_relation(prefix, m, future, mode):
    """Evaluate the formula directly, with low future bits w,z followed by petals."""
    w, z = future & 1, (future >> 1) & 1
    if prefix.bit_count() % 2 != w or (prefix == 0 and z == 0):
        return False
    pairs = 1 if mode in ("base", "single") else m
    for i in range(pairs):
        if mode == "base":
            continue
        x = (prefix >> i) & 1
        u = (future >> (2 + 2 * i)) & 1
        v = (future >> (3 + 2 * i)) & 1
        if not (x or u or v):
            return False
    return True


def quotient_summary(m, mode):
    """Build every exact row, keeping all future variable labels fixed."""
    future_bits = 4 if mode in ("base", "single") else 2 * m + 2
    rows = Counter()
    by_parity = [0, 0]
    for prefix in range(1 << m):
        row = 0
        extensions = 0
        for future in range(1 << future_bits):
            if future_relation(prefix, m, future, mode):
                row |= 1 << future
                extensions += 1
        assert row
        rows[row] += 1
        by_parity[prefix.bit_count() % 2] += extensions
    count = sum(row.bit_count() * weight for row, weight in rows.items())
    profiles = Counter((weight, row.bit_count()) for row, weight in rows.items())
    return dict(prefix_bits=m, mode=mode, prefix_assignments=1 << m,
                future_bits=future_bits, live_rows=len(rows), count=count,
                counts_by_parity=by_parity,
                row_profiles=[dict(prefixes_per_row=a, completions_per_prefix=b,
                                   number_of_rows=number)
                              for (a, b), number in sorted(profiles.items())])


def closed_form(m):
    """Counts for a free parity output w, and for w fixed to each of its two values."""
    return dict(prefix_bits=m, prefix_assignments=1 << m,
                base_live_rows=3, single_live_rows=5 if m >= 3 else 4,
                all_petals_live_rows=1 << m,
                base_count_with_free_uv=4 * ((1 << (m + 1)) - 1),
                single_count=7 * (1 << m) - 3,
                all_petals_count=2 * 7**m - 3**m,
                all_petals_fixed_w_counts=[
                    7**m + (-1)**(m + p) - (3**m if p == 0 else 0)
                    for p in (0, 1)])


def run():
    local = []
    for m in range(2, 11):
        for mode in ("base", "single"):
            result = quotient_summary(m, mode)
            expected = closed_form(m)
            assert result["live_rows"] == expected[f"{mode}_live_rows"]
            count_key = "base_count_with_free_uv" if mode == "base" else "single_count"
            assert result["count"] == expected[count_key]
            local.append(result)
    petals = []
    for m in range(1, 6):
        result = quotient_summary(m, "all")
        assert result["live_rows"] == 1 << m
        assert result["count"] == 2 * 7**m - 3**m
        assert result["counts_by_parity"] == [
            7**m + (-1)**(m + p) - (3**m if p == 0 else 0) for p in (0, 1)]
        petals.append(result)
    # The old quotient fails on these two prefixes after just one local clause.
    m, a, b = 3, 0b011, 0b110
    old_a = tuple(future_relation(a, m, f, "base") for f in range(16))
    old_b = tuple(future_relation(b, m, f, "base") for f in range(16))
    # w=0, z=1, u=v=0. Both prefixes have positive even parity.
    witness_future = 0b0010
    assert old_a == old_b
    assert future_relation(a, m, witness_future, "single")
    assert not future_relation(b, m, witness_future, "single")
    return dict(local_truth_tables=local, all_petals_truth_tables=petals,
                local_perturbation_witness=dict(prefix_bits=m, first_prefix=a,
                                                second_prefix=b, future=witness_future,
                                                old_rows_equal=True, new_rows_differ=True),
                larger_exact_formula_values=[closed_form(m) for m in (12, 40, 120)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true",
                        help="recompute the truth tables and compare the saved evidence")
    args = parser.parse_args()
    evidence = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "orbit_results.json"
    if args.verify:
        if evidence != target.read_text():
            raise SystemExit("orbit_results.json differs from the exact replay")
        print("Exact orbit controls passed and orbit_results.json matches.")
    else:
        target.write_text(evidence)
        print(f"Wrote {target.name}.")
