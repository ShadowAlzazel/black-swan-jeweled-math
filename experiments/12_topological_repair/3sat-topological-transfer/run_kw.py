"""Reproduce exact torus cost spectra and independent small controls."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import random

import numpy as np

from kw_torus import (
    _determinant,
    _root_of_unity,
    count_nae,
    count_pair_costs,
    torus_edges,
    transition_tables,
)

HERE = Path(__file__).resolve().parent
SEED = 184827


def seam_costs(width, height, twist, diagonal=False):
    return {tuple(sorted((u,v))): (1,0) if (twist & mask).bit_count()%2 else (0,1)
            for u,v,_,mask in torus_edges(width,height,diagonal=diagonal)}


def check_counts(result, reference):
    assert len(result["counts"]) == result["degree"] + 1
    assert sum(result["counts"]) == sum(reference.values())
    assert result["minimum_cost"] == min(reference)
    assert result["counts"] == [reference[result["offset"]+d]
                                for d in range(len(result["counts"]))]


def brute_pair_costs(width, height, costs):
    reference = Counter()
    for assignment in range(1 << (width*height)):
        cost = sum(values[((assignment >> u) ^ (assignment >> v)) & 1]
                   for (u,v),values in costs.items())
        reference[cost] += 1
    return reference


def brute_nae(width, height, factors):
    reference = [0]*(len(factors)+1)
    for bits in product((0,1),repeat=width*height):
        violations = sum(len({bits[abs(v)-1] ^ (v<0) for v in row}) == 1 for row in factors)
        reference[violations] += 1
    return reference


def triangles(width, height):
    def name(x, y):
        return (y%height)*width + x%width + 1
    result = []
    for y in range(height):
        for x in range(width):
            a = name(x,y)
            b = name(x+1,y)
            c = name(x,y+1)
            d = name(x+1,y+1)
            result.extend(((a,b,d),(a,c,d)))
    return result


def uniform_mode_audit():
    """Check all four 4x4 Fourier factorizations in exact modular arithmetic."""
    p = 998244353
    zeta = _root_of_unity(p)
    rows, columns, turns, seams = transition_tables(torus_edges(4,4))
    trials = []
    for twist in range(4):
        phases = [pow(zeta, turn, p) * (-1)**((twist & seam).bit_count() % 2)
                  for turn, seam in zip(turns,seams)]
        momenta = [
            [pow(zeta, 4*k + 2*((twist >> axis) & 1), p) for k in range(4)]
            for axis in range(2)
        ]
        for x in (0,1,2,4,14832):
            matrix = np.eye(64, dtype=np.int64)
            matrix[rows,columns] = [(-x*phase) % p for phase in phases]
            block_product = 1
            for r,s in product(*momenta):
                trace = (r+s+pow(r,-1,p)+pow(s,-1,p)) % p
                block = (1+x*x)**2 - x*(1-x*x)*trace
                block_product = block_product * block % p
            assert _determinant(matrix,p) == block_product
        trials.append(dict(twist=twist, fourier_blocks=16, exact_evaluation_points=5))
    return trials


def build():
    seam_checks = []
    for diagonal in (False, True):
        for twist in range(4):
            costs = seam_costs(3,3,twist,diagonal)
            result = count_pair_costs(3,3,costs,diagonal=diagonal)
            check_counts(result,brute_pair_costs(3,3,costs))
            seam_checks.append(dict(diagonal=diagonal,twist=twist,**result))
    rng = random.Random(SEED)
    random_checked = []
    for _ in range(8):
        diagonal = bool(rng.getrandbits(1))
        costs = {tuple(sorted((u,v))): (rng.randint(-1,1),rng.randint(-1,1))
                 for u,v,_,_ in torus_edges(3,3,diagonal=diagonal)}
        result = count_pair_costs(3,3,costs,diagonal=diagonal)
        check_counts(result,brute_pair_costs(3,3,costs))
        random_checked.append(dict(diagonal=diagonal,**result))
    nae_checks = []
    tiling = triangles(3,3)
    a,b,c = tiling[0]
    contradiction = [(a,s*b,t*c) for s,t in product((1,-1),repeat=2)]
    for factors in (tiling,tiling+contradiction):
        result = count_nae(3,3,factors)
        assert result["violation_counts"] == brute_nae(3,3,factors)
        nae_checks.append(dict(factors=len(factors),**result))
    assert [r["status"] for r in nae_checks] == ["SAT","UNSAT"]
    cost = seam_costs(6,5,3)
    large = count_pair_costs(6,5,cost)
    assert large["minimum_cost"] == 11
    assert len(large["moduli"]) >= 2
    return dict(seed=SEED, exact_assignments_in_small_audits=18*(1<<9),
                seam_controls=seam_checks, random_signed_controls=random_checked,
                nae_controls=nae_checks, uniform_mode_factorization_audit=uniform_mode_audit(),
                large_control=dict(width=6,height=5,twist=3,**large))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    output = json.dumps(build(),indent=2,sort_keys=True)+"\n"
    path = HERE / "kw_results.json"
    if args.verify:
        if path.read_text() != output:
            raise SystemExit("Kac–Ward replay differs")
        print("All Kac–Ward spectra match the deterministic evidence.")
    else:
        path.write_text(output)
        print(f"Wrote {path.name}.")
