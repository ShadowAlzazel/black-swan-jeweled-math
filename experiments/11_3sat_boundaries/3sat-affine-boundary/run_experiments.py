"""Rebuild the exact tables using direct truth tables as a separate reference."""
from itertools import combinations, product
from pathlib import Path
import json
import random
from affine_sat import count_by_components, count_models, graph_formula, parity_block, pattern_clause, signed_gram, tetrahedron


def direct_count(n, clauses):
    # A variable tuple and Python booleans provide an independent reference.
    return sum(all(any((row[abs(v)-1] if v > 0 else not row[abs(v)-1]) for v in c)
                   for c in clauses) for row in product((False, True), repeat=n))


def prism(length):
    ring = [(i, (i + 1) % length) for i in range(length)]
    return ring + [(a+length,b+length) for a,b in ring] + [(i,i+length) for i in range(length)]


def dimacs(n, clauses):
    return f"p cnf {n} {len(clauses)}\n"+''.join(' '.join(map(str,c))+' 0\n' for c in clauses)


def run():
    folder=Path(__file__).resolve().parent
    hist = {"single_support_exhaustive":0, "mixed_seeded":0, "tetrahedral_charges":0}
    sat_mixed=0
    for subset in range(256):
        clauses=[pattern_clause((1,2,3),p) for p in range(8) if (subset>>p)&1]
        assert count_models(3,clauses)["count"] == direct_count(3,clauses) == 8-subset.bit_count()
        assert count_by_components(3,clauses)["count"]==8-subset.bit_count()
        hist["single_support_exhaustive"]+=1
    rng=random.Random(20261201)
    for index in range(160):
        n=rng.randint(4,10)
        clauses=[]
        for _ in range(rng.randrange(n+1)):
            clauses += parity_block(sorted(rng.sample(range(1,n+1),3)),rng.randrange(2))
        for _ in range(rng.randrange(1,4*n+1)):
            clauses.append(tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)))
        if index%3==0: clauses.extend(clauses[:2])  # duplicates preserve semantics
        rng.shuffle(clauses)
        result=count_models(n,clauses)
        truth=direct_count(n,clauses)
        assert result["count"]==count_by_components(n,clauses)["count"]==truth
        if result["witness"] is not None:
            bits=result["witness"]
            assert all(any(bool(bits & (1<<(abs(v)-1))) == (v>0) for v in clause) for clause in clauses)
        sat_mixed += truth>0
        hist["mixed_seeded"]+=1
    matrix=[[8*int(i==j) for j in range(6)] for i in range(6)]
    pair={}
    for charge in product(range(2),repeat=4):
        clauses=tetrahedron(charge)
        result=count_models(6,clauses)
        assert result["count"]==direct_count(6,clauses)==(0 if sum(charge)%2 else 8)
        assert count_by_components(6,clauses)["count"]==result["count"]
        assert signed_gram(6,clauses)==matrix
        hist["tetrahedral_charges"]+=1
        if charge in ((0,0,0,0),(0,0,0,1)):
            label="even" if sum(charge)==0 else "odd"
            pair[label]=dict(charges=charge,**result)
            (folder/f'tetrahedron_{label}.cnf').write_text(dimacs(6,clauses))
    length=40
    edges=prism(length)
    chosen=tuple(2*length+i for i in (1,2,3))
    connected_clauses=graph_formula(edges,[0]*(2*length))+[chosen]
    connected=count_models(len(edges),connected_clauses)
    expected=7*2**(length-2)
    assert connected['count']==expected and connected['residual_rank']==3 and connected['kernel_dimension']==41
    (folder/'prism_mixed.cnf').write_text(dimacs(len(edges),connected_clauses))
    control=[]
    for blocks in (1,2,3,4,12):
        cs=[tuple(range(3*i+1,3*i+4)) for i in range(blocks)]
        row=count_models(3*blocks,cs,rank_limit=14)
        assert row['residual_rank']==3*blocks
        assert row['count']==(7**blocks if 3*blocks<=14 else None)
        factored=count_by_components(3*blocks,cs,rank_limit=3)
        assert factored["count"]==7**blocks and factored["representatives_examined"]==8*blocks
        control.append(dict(blocks=blocks,analytic_count=7**blocks,factored=factored,**row))
    coupled=parity_block((1,7,8),0)+parity_block((4,7,8),0)+[(1,2,3),(-4,5,6)]
    coupled_result=count_by_components(8,coupled)
    assert coupled_result["mode"]=="correlated_joint_image" and coupled_result["joint_rank"]==5
    assert coupled_result["component_ranks"]==[3,3] and coupled_result["count"]==direct_count(8,coupled)==48
    (folder/'correlated.cnf').write_text(dimacs(8,coupled))
    return dict(correlated_control=dict(incorrect_independence_guess=49,**coupled_result),seed=20261201, direct_truth_table_checks=hist, total_direct_comparisons=sum(hist.values()),
                mixed_counts=dict(sat=sat_mixed,unsat=hist['mixed_seeded']-sat_mixed),
                gram_for_all_16_charges=matrix, tetrahedron=pair,
                connected_prism=dict(ring_size=length,selected_rungs=chosen,**connected),
                independent_disjoint_clause_control=control)


if __name__ == "__main__":
    report=run()
    Path(__file__).with_name("sat_results.json").write_text(json.dumps(report,indent=2)+'\n')
    print(report["total_direct_comparisons"],'truth table comparisons;',report['connected_prism']['count'],'prism models')
