#!/usr/bin/env python3
"""Exact frontier counting with labelled boundary states (Experiment 10).

The frontier is a linear-order vertex-separation boundary, not treewidth.
If its table cap is reached the result is UNKNOWN, with no partial count.
Only standard-library modules are needed; saved tiling inputs are optional.
"""
from __future__ import annotations

from collections import Counter, deque
import itertools
import json
import math
from pathlib import Path
import random
import time

HERE = Path(__file__).resolve().parent
SEED = 2026112910
CAP = 4096


def satisfies(clauses, assignment):
    return all(any((lit > 0) == bool(assignment[abs(lit)-1]) for lit in clause)
               for clause in clauses)


def normalized_cnf(n, clauses):
    result = []
    for clause in clauses:
        if any(not isinstance(lit, int) or lit == 0 or abs(lit) > n for lit in clause):
            raise ValueError('literal outside the encoded variable range')
        values = set(clause)
        if any(-lit in values for lit in values):
            continue
        result.append(tuple(sorted(values, key=lambda x: (abs(x), x))))
    return result


def frontier_count(n, clauses, order=None, state_cap=CAP):
    """Return exact #SAT and a witness on completion, otherwise UNKNOWN.

    Each key is the assignment on the labelled live frontier, represented by
    global variable bits. Each value stores a count and one full partial
    witness. A completed clause is checked as soon as its last variable enters.
    Counts only merge when every variable needed by later clauses agrees.
    """
    if not isinstance(n, int) or n < 0:
        raise ValueError('n must be a nonnegative integer')
    order = list(range(1, n+1)) if order is None else list(order)
    if sorted(order) != list(range(1, n+1)):
        raise ValueError('order must contain every variable exactly once')
    if state_cap is not None and (not isinstance(state_cap, int) or state_cap < 1):
        raise ValueError('state_cap must be positive or None')
    original = [tuple(c) for c in clauses]
    clauses = normalized_cnf(n, original)
    position = {v: i for i, v in enumerate(order)}
    closing = [[] for _ in range(n)]
    last = {v: position[v] for v in order}
    for clause in clauses:
        if not clause:
            return dict(status='UNSAT', count=0, count_decimal='0', witness=None,
                        reason='empty clause', trace=[],
                        stats=dict(maximum_frontier=0, peak_states=1, transitions=0,
                                   clause_checks=0, literal_checks=0, integer_additions=0,
                                   maximum_count_bits=1, potential_frontier_states_decimal='1'))
        end = max(position[abs(lit)] for lit in clause)
        closing[end].append(clause)
        for lit in clause:
            last[abs(lit)] = max(last[abs(lit)], end)
    frontiers = [[v for v in order[:i+1] if last[v] > i] for i in range(n)]
    maximum_frontier = max(map(len, frontiers), default=0)
    statistics = dict(maximum_frontier=maximum_frontier, peak_states=1, transitions=0,
                      clause_checks=0, literal_checks=0, integer_additions=0,
                      maximum_count_bits=1,
                      potential_frontier_states_decimal=str(1 << maximum_frontier))
    table = {0: (1, 0)}
    trace = []
    for step, variable in enumerate(order):
        bit = 1 << (variable-1)
        frontier = frontiers[step]
        mask = sum(1 << (v-1) for v in frontier)
        next_table = {}
        for boundary, (count, witness) in table.items():
            for value in (0, 1):
                statistics['transitions'] += 1
                candidate = boundary | (bit if value else 0)
                accepted = True
                for clause in closing[step]:
                    statistics['clause_checks'] += 1
                    ok = False
                    for lit in clause:
                        statistics['literal_checks'] += 1
                        if bool(candidate & (1 << (abs(lit)-1))) == (lit > 0):
                            ok = True
                            break
                    if not ok:
                        accepted = False
                        break
                if not accepted:
                    continue
                key = candidate & mask
                extended_witness = witness | (bit if value else 0)
                if key in next_table:
                    previous, representative = next_table[key]
                    combined = previous + count
                    next_table[key] = (combined, representative)
                    statistics['integer_additions'] += 1
                    statistics['maximum_count_bits'] = max(statistics['maximum_count_bits'], combined.bit_length())
                else:
                    if state_cap is not None and len(next_table) >= state_cap:
                        statistics['peak_states'] = max(statistics['peak_states'], len(next_table))
                        trace.append(dict(step=step+1, variable=variable, frontier=frontier,
                                          frontier_size=len(frontier), states=len(next_table),
                                          attempted_new_state_count=len(next_table)+1,
                                          partial_assignments_decimal=None, cap_reached=True))
                        return dict(status='UNKNOWN', count=None, count_decimal=None, witness=None,
                                    reason='frontier state cap; incomplete table discarded',
                                    trace=trace, stats=statistics)
                    next_table[key] = (count, extended_witness)
        table = next_table
        statistics['peak_states'] = max(statistics['peak_states'], len(table))
        trace.append(dict(step=step+1, variable=variable, frontier=frontier,
                          frontier_size=len(frontier), states=len(table),
                          partial_assignments_decimal=str(sum(c for c, _ in table.values())),
                          cap_reached=False))
        if not table:
            return dict(status='UNSAT', count=0, count_decimal='0', witness=None,
                        reason='all partial assignments excluded by completed clauses',
                        trace=trace, stats=statistics)
    count, representative = table.get(0, (0, 0))
    witness = [bool(representative >> i & 1) for i in range(n)] if count else None
    if witness is not None:
        assert satisfies(original, witness)
    return dict(status='SAT' if count else 'UNSAT', count=count, count_decimal=str(count),
                witness=witness, reason='complete exact frontier count', trace=trace, stats=statistics)


def brute_count(n, clauses):
    total, witness = 0, None
    for state in range(1 << n):
        bits = [bool(state >> i & 1) for i in range(n)]
        if satisfies(clauses, bits):
            total += 1
            witness = bits
    return total, witness


def primal_edges(clauses):
    return sorted({tuple(sorted((a, b))) for clause in clauses
                   for a, b in itertools.combinations({abs(lit) for lit in clause}, 2)})


def planted_clause(variables, hidden, rng):
    while True:
        clause = tuple(v if rng.random() < .5 else -v for v in variables)
        if any((lit > 0) == hidden[abs(lit)-1] for lit in clause):
            return clause


def strip_formula(width, height, seed):
    n = width*height
    rng = random.Random(seed)
    hidden = [rng.random() < .5 for _ in range(n)]
    clauses = []
    at = lambda x, y: y*width+x+1
    for y in range(height-1):
        for x in range(width-1):
            for triangle in ((at(x,y),at(x+1,y),at(x,y+1)),
                             (at(x+1,y),at(x,y+1),at(x+1,y+1))):
                clauses.append(planted_clause(triangle, hidden, rng))
    shuffled = list(range(1, n+1)); rng.shuffle(shuffled)
    return dict(family='strip', n=n, width=width, height=height, seed=seed,
                clauses=clauses, known_witness=hidden,
                points=[[x, y] for y in range(height) for x in range(width)],
                edges=primal_edges(clauses),
                orders=dict(row_major=list(range(1,n+1)),
                            column_major=[at(x,y) for x in range(width) for y in range(height)],
                            random=shuffled))


def random_formula(n, seed):
    rng = random.Random(seed)
    clauses, seen = [], set()
    while len(clauses) < round(4.26*n):
        clause = tuple(v if rng.random() < .5 else -v
                       for v in sorted(rng.sample(range(1,n+1),3)))
        if clause not in seen:
            seen.add(clause); clauses.append(clause)
    shuffled = list(range(1,n+1)); rng.shuffle(shuffled)
    return dict(family='unplanted', n=n, seed=seed, clauses=clauses,
                points=[[math.cos(2*math.pi*i/n),math.sin(2*math.pi*i/n)] for i in range(n)],
                edges=primal_edges(clauses),
                orders=dict(index=list(range(1,n+1)), reverse=list(range(n,0,-1)), random=shuffled))


def tiling_formula(name, size, seed, template):
    neighbors = template['neighbors']
    center = min(range(len(neighbors)), key=lambda i: sum(x*x for x in template['centroids'][i]))
    queue, seen, selected = deque([center]), {center}, []
    while queue and len(selected) < size:
        vertex = queue.popleft(); selected.append(vertex)
        for adjacent in neighbors[vertex]:
            if adjacent not in seen:
                seen.add(adjacent); queue.append(adjacent)
    assert len(selected) == size
    mapping = {old:i+1 for i,old in enumerate(selected)}
    rng = random.Random(seed)
    hidden = [rng.random() < .5 for _ in selected]
    triples = set()
    for old in selected:
        local = [mapping[j] for j in neighbors[old] if j in mapping]
        candidates = list(itertools.combinations(local,2)); rng.shuffle(candidates)
        for a,b in candidates[:2]:
            triples.add(tuple(sorted((mapping[old],a,b))))
    clauses = [planted_clause(triple,hidden,rng) for triple in sorted(triples)]
    points = [template['centroids'][i] for i in selected]
    random_order = list(range(1,size+1)); rng.shuffle(random_order)
    return dict(family=name, n=size, seed=seed, clauses=clauses, known_witness=hidden,
                tile_ids=selected, points=points, edges=primal_edges(clauses),
                adjacency_edges=sorted((mapping[i],mapping[j]) for i in selected for j in neighbors[i]
                                       if j in mapping and mapping[i]<mapping[j]),
                orders=dict(x_sweep=sorted(range(1,size+1),key=lambda i:(points[i-1][0],points[i-1][1])),
                            y_sweep=sorted(range(1,size+1),key=lambda i:(points[i-1][1],points[i-1][0])),
                            random=random_order))


def make_dataset():
    dataset = []
    for width in (2,3,4,6,8):
        for height in (4,8,16):
            dataset.append(strip_formula(width,height,SEED+1000*width+height))
    for n in (12,16,20):
        for repeat in range(2):
            dataset.append(random_formula(n,SEED+20000+100*n+repeat))
    clauses = [tuple(-(i+1) if state >> i & 1 else i+1 for i in range(3)) for state in range(8)]
    dataset.append(dict(family='unsat_control',n=3,seed=SEED+30000,clauses=clauses,
                        points=[[0,0],[1,0],[.5,1]],edges=primal_edges(clauses),
                        orders=dict(index=[1,2,3],reverse=[3,2,1],random=[2,1,3])))
    source = HERE.parent/'03_golden_sweep/tiling_templates.json'
    if source.exists():
        templates=json.loads(source.read_text())
        for name in ('hat','pinwheel'):
            for size in (24,48):
                dataset.append(tiling_formula(name,size,SEED+40000+(0 if name=='hat' else 1000)+size,templates[name]))
    for index, row in enumerate(dataset):
        row['id'] = index
    return dataset


def basic_checks():
    checks = []
    fixtures = [(0, [], 1), (0,[[]],0), (2,[],4), (2,[[1,1],[-1]],0),
                (2,[[1,-1],[-1]],2),(3,[[1,2,3]],7)]
    for n,clauses,expected in fixtures:
        result=frontier_count(n,clauses,state_cap=None)
        assert result['count']==expected
        checks.append(dict(n=n,clauses=clauses,count=expected))
    capped=frontier_count(4,[[1,4],[2,4],[3,4]],[1,2,3,4],state_cap=1)
    assert capped['status']=='UNKNOWN' and capped['count'] is None and capped['witness'] is None
    return dict(fixtures=checks,cap_reports_UNKNOWN_without_partial_count=True)


def run_experiment():
    dataset=make_dataset()
    runs=[]; brute_checks=witness_checks=order_count_checks=0
    for item in dataset:
        reference = brute_count(item['n'],item['clauses'])[0] if item['n']<=16 else None
        if reference is not None: brute_checks+=1
        completed=[]
        for name,order in item['orders'].items():
            result=frontier_count(item['n'],item['clauses'],order,state_cap=CAP)
            if result['status']!='UNKNOWN':
                completed.append(result['count'])
                if reference is not None: assert result['count']==reference
            if result['witness'] is not None:
                assert satisfies(item['clauses'],result['witness']);witness_checks+=1
            runs.append(dict(instance=item['id'],family=item['family'],n=item['n'],
                             order_name=name,order=order,**result))
        assert len(set(completed))<=1
        order_count_checks+=max(0,len(completed)-1)
    selected=next(item for item in dataset if item['family']=='strip' and item['width']==4 and item['height']==8)
    example=dict(**selected,runs=[r for r in runs if r['instance']==selected['id']])
    summary={}
    for family in sorted({r['family'] for r in runs}):
        subset=[r for r in runs if r['family']==family]
        summary[family]=dict(runs=len(subset),statuses=dict(Counter(r['status'] for r in subset)),
                             maximum_frontier=max(r['stats']['maximum_frontier'] for r in subset),
                             peak_states=max(r['stats']['peak_states'] for r in subset))
    collision=dict(boundary_variables=['b'],left_A={'0':1,'1':0},left_B={'0':0,'1':1},
                   right={'0':1,'1':0},both_left_total=1,both_left_sorted_histogram=[0,1],
                   gluing_A=1,gluing_B=0,
                   conclusion='Equal totals and unlabelled histograms do not determine a labelled boundary contraction.')
    return dict(protocol=dict(seed=SEED,state_cap=CAP,instances=len(dataset),runs=len(runs),
                    width_scope='Maximum live processed-variable frontier for a fixed linear ordering (vertex-separation/pathwidth style); not induced elimination width/treewidth.',
                    count_scope='Complete exact tables yield exact #SAT. Cap interruptions return UNKNOWN and no count.',
                    integer_cost_scope='Transition/check/addition counters and maximum count bit length are recorded; no elapsed-time or unit-cost arbitrary-precision claim.',
                    visualization_scope='The edges are clause-primal edges; tiling adjacency is separately retained.',
                    general_complexity='At most 2^b labelled frontier keys; exponential dependence on frontier b remains.'),
                dataset=dataset,runs=runs,example=example,summary=summary,
                scalar_collision=collision,
                checks=dict(**basic_checks(),brute_force_formulas=brute_checks,
                            verified_witnesses=witness_checks,completed_order_agreements=order_count_checks),
                interpretation=['Fixed-width strips admit small frontier tables even as their length grows.',
                    'Changing the order can enlarge the frontier and exhaust the table cap.',
                    'The state cap changes completeness, not truth: UNKNOWN is never UNSAT.',
                    'The finite tests establish no polynomial worst-case bound for general 3SAT.'])


if __name__=='__main__':
    started=time.perf_counter()
    result=run_experiment()
    output=HERE/'boundary_results.json'
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(output=str(output),elapsed_seconds=time.perf_counter()-started,
                          summary=result['summary'],checks=result['checks'])))
