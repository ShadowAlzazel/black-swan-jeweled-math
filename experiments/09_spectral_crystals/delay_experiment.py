#!/usr/bin/env python3
"""Delayed feedback and positive clause-memory ablations (Experiment 09).

The dynamical-system example is a toy model, not a physical law for magic.
The SAT ablation always checks the current CNF exactly: only the historical
penalty memory is delayed. These bounded runs return SAT or UNKNOWN only.
"""
from __future__ import annotations

from collections import Counter
import cmath
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import random
import statistics
import sys

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parent
sys.path.insert(0, str(EXPERIMENTS / '05_counting_jewels'))
sys.path.insert(0, str(EXPERIMENTS / '07_fourier_levels'))
from formulas import random_3sat, planted_3xor
from levels import hidden_3sat, Q_GOLDEN
from search import random_start, conditional_expectation_start

_spec = importlib.util.spec_from_file_location('delay_label_dpll', EXPERIMENTS / '06_black_swan_hybrid/run_hybrid.py')
_hybrid = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _hybrid
_spec.loader.exec_module(_hybrid)

SEED = 2026112909
CAP = 128
DECAY = .1
RATE = .5
CONFIGURATIONS = [('unit_weights', None), ('memory_lag_0', 0), ('memory_lag_1', 1),
                  ('memory_lag_4', 4), ('memory_lag_16', 16)]


def simulate_delay(eta: float, lag: int, steps: int = 100):
    """x[t+1]=x[t]-eta*x[t-lag], with x[t]=1 for all t<=0."""
    if eta <= 0 or lag < 0 or not isinstance(lag, int) or steps < 0:
        raise ValueError('positive eta, integer nonnegative lag and steps required')
    values = [1.]
    for t in range(steps):
        previous = 1. if t-lag < 0 else values[t-lag]
        values.append(values[-1]-eta*previous)
    assert all(math.isfinite(x) for x in values)
    if lag == 0:
        roots = [complex(1-eta)]
        stability = 'asymptotically stable' if 0 < eta < 2 else 'not asymptotically stable'
    elif lag == 1:
        root = cmath.sqrt(1-4*eta)
        roots = [(1+root)/2, (1-root)/2]
        stability = 'asymptotically stable' if 0 < eta < 1 else 'not asymptotically stable'
    else:
        roots, stability = [], 'not classified here; only finite-horizon values recorded'
    return dict(eta=eta, lag=lag, steps=steps, values=values,
                last_absolute_value=abs(values[-1]), maximum_absolute_value=max(map(abs, values)),
                analytic_scope='Characteristic roots for lag 0 and 1 only; positive eta assumed.',
                characteristic_root_moduli=[abs(x) for x in roots],
                analytic_stability=stability)


def _direct_satisfies(clauses, assignment):
    return all(any((literal > 0) == assignment[abs(literal)-1]
                   for literal in clause) for clause in clauses)


def guided_search(n: int, clauses, start, *, seed: int, lag: int | None,
                  cap: int = CAP, decay: float = DECAY, rate: float = RATE,
                  escape_probability: float = .2):
    """Uniformly choose a CURRENT violated clause, then score its flip candidates.

    Every candidate is evaluated on the current assignment, even on random-
    escape steps. The ablations share the same evaluation implementation.
    Historical violation vectors only alter r, with w=1+r always positive.
    The counters cover full-clause scans and explicitly named scalar work;
    they are not total Python instructions, bit operations, or elapsed time.
    """
    if n < 0 or len(start) != n or cap < 0:
        raise ValueError('invalid variable count, start or cap')
    if lag is not None and (not isinstance(lag, int) or lag < 0):
        raise ValueError('lag must be a nonnegative integer or None')
    if not (0 < decay <= 1 and rate >= 0 and 0 <= escape_probability <= 1):
        raise ValueError('invalid memory/escape parameters')
    if any(not literal or abs(literal) > n for c in clauses for literal in c):
        raise ValueError('clause literal outside 1..n')
    rng = random.Random(seed)
    assignment = list(map(bool, start))
    m = len(clauses)
    costs = dict(full_clause_examinations=0, assignment_evaluations=0,
                 candidate_evaluations=0, weighted_sum_terms=0,
                 memory_scalar_updates=0, cached_violation_entries_read=0)

    def violations(a):
        costs['assignment_evaluations'] += 1
        costs['full_clause_examinations'] += m
        return [int(not any((lit > 0) == a[abs(lit)-1] for lit in c)) for c in clauses]

    residue = [0.] * m
    history = [violations(assignment)]
    states = [sum(int(bit) << i for i, bit in enumerate(assignment))]
    energies = [sum(history[0])]
    max_weight = 1.
    stop_reason = 'flip cap'
    for used in range(cap+1):
        current = history[-1]
        if not any(current):
            stop_reason = 'verified current zero violations'
            break
        if used == cap:
            break
        if lag is not None:
            stale = history[max(0, used-lag)]
            costs['memory_scalar_updates'] += m
            costs['cached_violation_entries_read'] += m
            residue = [(1-decay)*r + rate*u for r, u in zip(residue, stale)]
        weights = [1+r for r in residue]
        assert all(1 <= w <= 1+rate/decay+1e-10 for w in weights)
        max_weight = max(max_weight, max(weights, default=1.))
        violated_clauses = [i for i, u in enumerate(current) if u]
        clause_index = rng.choice(violated_clauses)
        candidates = sorted({abs(literal)-1 for literal in clauses[clause_index]})
        if not candidates:
            stop_reason = 'empty violated clause; no proposed move'
            break
        scores = []
        for variable in candidates:
            assignment[variable] = not assignment[variable]
            u = violations(assignment)
            assignment[variable] = not assignment[variable]
            costs['candidate_evaluations'] += 1
            costs['weighted_sum_terms'] += m
            scores.append(sum(w*v for w, v in zip(weights, u)))
        if rng.random() < escape_probability:
            variable = rng.choice(candidates)
        else:
            minimum = min(scores)
            variable = rng.choice([v for v, s in zip(candidates, scores) if s == minimum])
        assignment[variable] = not assignment[variable]
        states.append(states[-1] ^ (1 << variable))
        history.append(violations(assignment))
        energies.append(sum(history[-1]))
    solved = not any(history[-1])
    assert len(states) == len(energies)
    assert all((a ^ b).bit_count() == 1 for a, b in zip(states, states[1:]))
    if solved:
        assert _direct_satisfies(clauses, assignment)
    return dict(status='SAT' if solved else 'UNKNOWN', flips=len(states)-1,
                final_assignment=assignment, final_violations=energies[-1],
                max_weight=max_weight, guaranteed_weight_interval=[1., 1+rate/decay],
                stop_reason=stop_reason, costs=costs, states=states,
                violations=energies,
                trajectory_sha256=hashlib.sha256(json.dumps(states, separators=(',', ':')).encode()).hexdigest())


def make_dataset():
    rows = []
    for family_index, family in enumerate(('planted', 'golden_hidden', 'unplanted', 'xor')):
        for n in (12, 18, 24):
            seed = SEED + 10000*family_index + n
            if family == 'xor':
                _, clauses, hidden = planted_3xor(n, n, seed)
            elif family == 'golden_hidden':
                clauses, hidden = hidden_3sat(n, round(4.26*n), seed, 'q', Q_GOLDEN)
            else:
                clauses, hidden = random_3sat(n, round(4.26*n), seed, family == 'planted')
            label = _hybrid.dpll(n, clauses, node_cap=100000)
            assert label['status'] in ('SAT', 'UNSAT')
            if hidden is not None:
                assert _direct_satisfies(clauses, hidden) and label['status'] == 'SAT'
            if label['status'] == 'SAT':
                bits = [bool(label['witness'] >> i & 1) for i in range(n)]
                assert _direct_satisfies(clauses, bits)
            rows.append(dict(id=len(rows), family=family, n=n, seed=seed,
                             clauses=clauses, exact_formula_label=label['status'],
                             starts={'random': random_start(n, seed),
                                     'johnson': conditional_expectation_start(n, clauses, list(range(1, n+1)))}))
    # Prespecified negative control: one clause forbids each of the eight
    # possible assignments on three variables. This is UNSAT by enumeration.
    n = 3
    seed = SEED + 40000 + n
    clauses = [tuple(-(i+1) if state >> i & 1 else i+1 for i in range(n))
               for state in range(1 << n)]
    assert all(not _direct_satisfies(clauses, [bool(state >> i & 1) for i in range(n)])
               for state in range(1 << n))
    assert _hybrid.dpll(n, clauses, node_cap=100000)['status'] == 'UNSAT'
    rows.append(dict(id=len(rows), family='exhaustive_unsat', n=n, seed=seed,
                     clauses=clauses, exact_formula_label='UNSAT',
                     negative_control='All eight assignments are forbidden, one by each clause.',
                     starts={'random': random_start(n, seed),
                             'johnson': conditional_expectation_start(n, clauses, list(range(1, n+1)))}))
    return rows


def run_checks():
    rows = [simulate_delay(eta, lag) for eta in (.4, .8, 1.2, 1.6) for lag in (0, 1, 4, 16)]
    zero = next(r for r in rows if r['eta'] == 1.2 and r['lag'] == 0)
    one = next(r for r in rows if r['eta'] == 1.2 and r['lag'] == 1)
    assert zero['last_absolute_value'] < 1e-50
    assert one['last_absolute_value'] > 100
    assert abs(one['characteristic_root_moduli'][0] - math.sqrt(1.2)) < 1e-14
    for x in rows:
        if x['lag'] == 0:
            assert abs(x['values'][-1]-(1-x['eta'])**100) < 1e-14
    dataset = make_dataset()
    runs, examples = [], []
    witnesses = state_checks = 0
    for item in dataset:
        for start_name, start in item['starts'].items():
            for config, lag in CONFIGURATIONS:
                result = guided_search(item['n'], item['clauses'], start,
                                       seed=item['seed']+987, lag=lag)
                for state, energy in zip(result['states'], result['violations']):
                    values = [bool(state >> j & 1) for j in range(item['n'])]
                    truth = sum(not any((literal > 0) == values[abs(literal)-1]
                                        for literal in clause) for clause in item['clauses'])
                    assert truth == energy
                    state_checks += 1
                if result['status'] == 'SAT':
                    assert _direct_satisfies(item['clauses'], result['final_assignment'])
                    assert item['exact_formula_label'] == 'SAT'
                    witnesses += 1
                if item['family'] == 'golden_hidden' and item['n'] == 24 and start_name == 'random':
                    examples.append(dict(configuration=config, states=result['states'],
                                         violations=result['violations']))
                small = {k: v for k, v in result.items() if k not in ('states', 'violations')}
                runs.append(dict(instance=item['id'], family=item['family'], n=item['n'],
                                 start=start_name, configuration=config, lag=lag,
                                 search_seed=item['seed']+987,
                                 exact_formula_label=item['exact_formula_label'], **small))
    summaries = {}
    for config, lag in CONFIGURATIONS:
        group = [x for x in runs if x['configuration'] == config]
        summaries[config] = dict(runs=len(group), statuses=dict(Counter(r['status'] for r in group)),
                                 total_flips=sum(r['flips'] for r in group),
                                 median_flips=statistics.median(r['flips'] for r in group),
                                 total_full_clause_examinations=sum(r['costs']['full_clause_examinations'] for r in group),
                                 total_memory_scalar_updates=sum(r['costs']['memory_scalar_updates'] for r in group),
                                 maximum_weight=max(r['max_weight'] for r in group))
    # Small generic-CNF and limit fixtures: no search failure becomes UNSAT.
    edge_cases = [(0, [], [], 'SAT'), (0, [[]], [], 'UNKNOWN'),
                  (1, [[1], [-1]], [False], 'UNKNOWN'),
                  (1, [[1, -1]], [False], 'SAT')]
    for n, clauses, start, expected in edge_cases:
        assert guided_search(n, clauses, start, seed=1, lag=1, cap=4)['status'] == expected
    negatives = [r for r in runs if r['family'] == 'exhaustive_unsat']
    assert len(negatives) == 10 and all(r['status'] == 'UNKNOWN' for r in negatives)
    return dict(protocol=dict(seed=SEED, formulas=len(dataset), runs=len(runs),
                    flip_cap=CAP, configurations=dict(CONFIGURATIONS), decay=DECAY,
                    reinforcement=RATE, random_escape_probability=.2,
                    memory_rule='r(t+1)=(1-decay)*r(t)+rate*u(x[max(0,t-lag)]); w=1+r',
                    initial_history='For negative observation times, reuse the initial violation vector.',
                    current_CNF_always_exact=True, xor_fast_path_used=False,
                    cost_scope='Full-clause examinations, candidate evaluations, weighted sum terms and memory scalar updates only. Generator, start construction, exact labeling, independent verification, literal short-circuit counts, arbitrary-precision work and Python overhead are outside these counters.',
                    budget_scope='Equal maximum flips and the same candidate-scoring implementation; actual work varies with run length and memory updates.',
                    median_scope='Median consumed flips across all runs, including capped UNKNOWN runs; not median time to solution.',
                    no_runtime_ranking=True),
                linear_feedback=rows, dataset=dataset, summary=summaries,
                runs=runs, representative_traces=examples,
                checks=dict(SAT_witnesses_checked=witnesses, state_energy_checks=state_checks,
                            exact_dataset_labels=dict(Counter(x['exact_formula_label'] for x in dataset)),
                            negative_control_runs=len(negatives),
                            negative_control_UNKNOWN=sum(r['status'] == 'UNKNOWN' for r in negatives),
                            generic_CNF_fixtures=len(edge_cases), failures=[]),
                interpretation=[
                    'The lag-zero and lag-one stability intervals follow from the characteristic roots; larger-lag data are finite trajectories only.',
                    'Delaying a translation of rigid geometry is different from delaying a feedback score.',
                    'The SAT study is a small paired ablation, not a scaling experiment or a comparison against optimized WalkSAT.',
                    'All 12 generated formulas happened to be SAT under independent DPLL. A separate three-variable all-assignments-forbidden UNSAT control is included; it is not a hard-instance UNSAT benchmark.',
                    'Only bounded positive penalty memory is delayed. Current clause truth and final witness checks remain exact.',
                    'UNKNOWN is failure within this local-search budget, not an UNSAT certificate.',
                    'Observed differences cannot establish that a particular delay or constant improves arbitrary SAT search.',
                    'No P=NP evidence or new complexity guarantee is supplied.'])


def main():
    result = run_checks()
    destination = HERE/'delay_results.json'
    destination.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(output=str(destination), summary=result['summary'], checks=result['checks'])))


if __name__ == '__main__':
    main()
