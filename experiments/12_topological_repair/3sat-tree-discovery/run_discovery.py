"""Replay the blinded discovery, exact optima and certified heuristic misses."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import random
import sys

from repair_tree import solve_nae_tree, solve_tree
from width_oracle import optimal_tree_width

HERE = Path(__file__).resolve().parent
SEED = 691507


def support(bits):
    return tuple(i+1 for i in range(bits.bit_length()) if bits>>i&1)


def packed(row):
    value = 0
    for check in row:
        value ^= 1<<(check-1)
    return value


def shuffle(columns,costs,target,rng):
    """Give the solver no original order, original labels, or group identifiers."""
    names = sorted({x for row in (*columns,target) for x in row})
    remap = dict(zip(names,rng.sample(range(10**9,10**9+8*len(names)),len(names))))
    zipped = [(tuple(remap[x] for x in row),cost) for row,cost in zip(columns,costs)]
    rng.shuffle(zipped)
    rows,weights = zip(*zipped)
    return rows,weights,tuple(remap[x] for x in target)


def small_summary(result):
    return {key:val for key,val in result.items() if key not in ("selected_repairs","tree")}


def tree_leaves(tree):
    if isinstance(tree,int):
        yield tree
    elif tree is not None:
        for child in tree:
            yield from tree_leaves(child)


def shared_case(groups,independent=False):
    edges = [(6*groups+1+2*i,6*groups+2+2*i)
             for i in range(groups if independent else 1)]
    columns = list(edges)
    weights = [4]*len(edges)
    if independent:
        columns.extend((a[1],b[0]) for a,b in zip(edges,edges[1:]))
        weights.extend([1]*(len(edges)-1))
    target = []
    for i in range(groups):
        a,b,c,d,e,f = range(6*i+1,6*i+7)
        core = edges[i if independent else 0]
        columns.extend(((a,b,c,d),(c,d,e,f),(a,b,e,f,*core)))
        weights.extend((1,2,2))
        target.extend((a,b,e,f))
    return columns,weights,tuple(target)


def discovery_controls():
    trials = []
    for groups,independent,seeds in ((31,False,5),(128,False,5),(128,True,5)):
        truth = 3*groups if independent else 2*groups+groups%2
        for trial in range(seeds):
            data = shuffle(*shared_case(groups,independent),random.Random(SEED+trial))
            result = solve_tree(*data,frontier_limit=2)
            assert result["status"]=="OPTIMAL" and result["minimum_cost"]==truth
            assert result["peak_live_states"]==2
            if independent:
                assert result["mode"]=="full"
                assert sorted(tree_leaves(result["tree"]))==list(range(len(data[0])))
                assert result["candidates"]["deferred"]["root_width"]==groups
                assert result["candidates"]["full"]["component_sizes"].count(4)==groups
            else:
                assert sorted(tree_leaves(result["tree"]))==[
                    j for j,column in enumerate(data[0]) if len(column)>2]
                assert result["candidates"]["deferred"]["component_sizes"]==[3]*groups
            trials.append(dict(groups=groups,independent_neutral_bits=independent,trial=trial,
                               **small_summary(result)))
    return trials


def connected_controls():
    n = 91
    bundles = [(2*i+1,2*i+2) for i in range(n)]
    columns = [bundles[i]+bundles[j] for i in range(n) for j in (i+1,i+2) if j<n]
    output = []
    for trial in range(8):
        fixture = shuffle(columns,[1]*len(columns),bundles[0]+bundles[-1],random.Random(SEED+trial))
        found = solve_tree(*fixture,frontier_limit=6,mode="full")
        assert found["minimum_cost"]==45
        assert found["candidates"]["full"]["component_sizes"]==[len(columns)]
        output.append(dict(trial=trial,**small_summary(found)))
    return output


def brute_cost(columns,weights,target):
    wanted = packed(target)
    states = [(0,0)]
    for row,weight in zip(columns,weights):
        vector = packed(row)
        states += [(s^vector,c+weight) for s,c in states]
    return min((c for s,c in states if s==wanted),default=None)


def random_controls():
    rng = random.Random(SEED)
    counts = Counter()
    for _ in range(190):
        columns = [rng.choices(range(1,9),k=rng.randrange(0,8))
                   for _ in range(rng.randrange(1,12))]
        costs = [rng.randrange(15) for _ in columns]
        target = rng.choices(range(1,9),k=rng.randrange(9))
        expected = brute_cost(columns,costs,target)
        for mode in ("full","deferred","auto"):
            found = solve_tree(columns,costs,target,mode=mode,frontier_limit=None)
            assert found["status"] == ("INFEASIBLE" if expected is None else "OPTIMAL")
            assert found["minimum_cost"] == expected
            counts[found["status"]] += 1
    # The deferred path must really call the prior integer matching backend.
    columns = list(combinations(range(1,5),2))
    costs = [10**38+i for i in (2,3,7,8,9,1)]
    found = solve_tree(columns,costs,[1,2,3,4],mode="deferred")
    assert found["matching_calls"]==1 and found["minimum_cost"]==2*10**38+3
    return dict(comparisons=sum(counts.values()),outcomes=dict(counts),matching=small_summary(found))


def oracle_controls():
    rng = random.Random(475126)
    pool = [i for i in range(1,128) if i.bit_count()>=3]
    gaps = Counter()
    example = None
    for _ in range(120):
        vectors = rng.sample(pool,rng.randrange(4,10))
        columns = list(map(support,vectors))
        target = support(vectors[0]^vectors[1])
        truth = optimal_tree_width(vectors,vectors)
        result = solve_tree(columns,[1]*len(columns),target,mode="full",frontier_limit=truth)
        gap = result["peak_width"]-truth
        assert gap>=0 and result["status"]==("UNKNOWN" if gap else "OPTIMAL")
        gaps[gap] += 1
        if gap and example is None:
            example = dict(columns=columns,target=target,minimum_possible_width=truth,
                           heuristic_width=result["peak_width"],cap_status=result["status"])
    assert example is not None
    return dict(gap_counts=gaps,first_miss=example)


def coordinate_controls():
    """Test what check-row signatures recover even if every raw tree is wide."""
    output = []
    for n in (6, 12, 20):
        columns = [(2*u-1, 2*u, 2*v-1, 2*v)
                   for u,v in combinations(range(1,n+1),2)]
        columns,costs,target = shuffle(columns,[1]*len(columns),columns[0],
                                       random.Random(SEED+n))
        raw = solve_tree(columns,costs,target,frontier_limit=1)
        assert raw["status"] == "UNKNOWN"

        # Group check labels by their coefficients across the input columns.
        rows = {}
        for j,column in enumerate(columns):
            for check in column:
                rows[check] = rows.get(check,0) ^ (1<<j)
        representatives = {}
        aliases = {check: representatives.setdefault(signature,check)
                   for check,signature in sorted(rows.items())}
        assert all((check in target)==(canonical in target)
                   for check,canonical in aliases.items())
        compressed = [sorted({aliases[check] for check in column}) for column in columns]
        demand = sorted({aliases[check] for check in target})
        found = solve_tree(compressed,costs,demand,frontier_limit=0)
        assert len(representatives) == n and found["minimum_cost"] == 1
        assert found["peak_live_states"] == found["matching_calls"] == 1
        check = set()
        for j in found["selected_repairs"]:
            check.symmetric_difference_update(columns[j])
        assert check == set(target)
        output.append(dict(vertices=n,raw_cap=1,raw=small_summary(raw),compressed=small_summary(found)))
    return output


def formula_controls():
    sys.path.append(str(HERE.parent/"3sat-boundary-branching"))
    from nae_reduction import encode, lift_source

    source = list(product((1,-1),(2,-2),(3,-3)))
    output = []
    for formula,expected in ((source[:-1],"SAT"),(source,"UNSAT")):
        compiled = encode(formula)
        found = solve_nae_tree(compiled["nae_factors"])
        assert found["status"]==expected
        if expected=="SAT":
            assert lift_source(compiled,found["witness"])
        output.append(small_summary(found))
    return output


def run():
    return dict(seed=SEED,hidden_groups=discovery_controls(),
                connected_block=connected_controls(),random_costs=random_controls(),
                oracle=oracle_controls(),duplicate_checks=coordinate_controls(),
                strict_3sat=formula_controls())


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    path = HERE/"discovery_results.json"
    data = json.dumps(run(),indent=2,sort_keys=True)+"\n"
    if args.verify:
        if path.read_text()!=data:
            raise SystemExit("The discovery replay differs from the saved results")
    else:
        path.write_text(data)
    print("Blinded discovery, exact costs, minimum-width controls and lifted SAT cases passed.")
