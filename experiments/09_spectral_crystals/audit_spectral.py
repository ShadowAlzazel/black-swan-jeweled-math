"""Independent finite checks for the spectral crystal and delay experiments.

The audit uses separate polynomial, sphere-fit, graph, and SAT replay routes.
It writes audit_results.json only. Finite tests are not universal certificates.
"""
from __future__ import annotations

import cmath
from collections import Counter
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import random
import statistics
import sys

import numpy as np
from numpy.polynomial import Legendre

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def load_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, HERE / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def json_file(name):
    return json.loads((HERE / name).read_text())


def polynomial_checks(crystal):
    nodes, weights = np.polynomial.legendre.leggauss(32)
    grid = np.linspace(-1, 1, 91)
    rows = []
    for degree in (2, 3, 6, 12, 13, 24):
        polynomial = Legendre.basis(degree)
        discrepancy = float(np.max(np.abs(polynomial(grid) - crystal.legendre(degree, grid))))
        field = math.sqrt(2 * degree + 1) * polynomial(nodes)
        mean = float(weights @ field / 2)
        variance = float(weights @ (field * field) / 2)
        derivative = math.sqrt(2 * degree + 1) * polynomial.deriv()(nodes)
        angular_energy = float(weights @ ((1 - nodes * nodes) * derivative * derivative) / 2)
        assert discrepancy < 1e-12
        assert abs(mean) < 1e-12
        assert abs(variance - 1) < 1e-11
        assert abs(angular_energy - degree * (degree + 1)) < 1e-8
        rows.append(dict(degree=degree, recurrence_maximum_error=discrepancy,
                         quadrature_mean=mean, quadrature_variance=variance,
                         angular_dirichlet_energy=angular_energy,
                         expected_angular_energy=degree * (degree + 1)))
    return dict(method='Independent NumPy Legendre basis and 32-node Gauss-Legendre quadrature',
                scope='The squared fields have degree at most 48 and angular-energy polynomials at most 48; the Gaussian rule is exact in exact arithmetic. Reported values still have floating-point error.',
                cases=rows)


def centered_sphere_fit(points):
    """Separate 3-by-3 centered-covariance derivation of the algebraic fit."""
    points = np.asarray(points)
    centered = points - np.mean(points, axis=0)
    squared = np.sum(points * points, axis=1)
    center = np.linalg.solve(2 * centered.T @ centered,
                             centered.T @ (squared - squared.mean()))
    distances = np.linalg.norm(points - center, axis=1)
    radius = math.sqrt(float(np.mean(distances * distances)))
    return center, radius, distances - radius


def sphere_checks(crystal, saved):
    fits, max_center, max_radius, max_identity = 0, 0., 0., 0.
    for example in saved['sphere_examples']:
        for case in example['cases']:
            points = np.asarray(case['sample_points'])
            center, radius, residuals = centered_sphere_fit(points)
            max_center = max(max_center, float(np.linalg.norm(center - case['fitted_center'])))
            max_radius = max(max_radius, abs(radius - case['fitted_radius']))
            identity = abs(2 * radius * residuals.mean() + np.mean(residuals * residuals))
            max_identity = max(max_identity, float(identity))
            assert abs(float(np.std(residuals, ddof=1)) - case['sample_sd']) < 1e-9
            assert residuals.mean() <= 1e-10
            fits += 1
    assert max_center < 1e-9 and max_radius < 1e-9 and max_identity < 1e-9
    points = np.asarray(saved['sphere_examples'][-1]['cases'][-1]['sample_points'])
    original = crystal.fit_sphere(points)
    rotation, _ = np.linalg.qr(np.random.default_rng(909).normal(size=(3, 3)))
    if np.linalg.det(rotation) < 0:
        rotation[:, 0] *= -1
    shift = np.array([300., -25., 12.])
    transformed = crystal.fit_sphere(points @ rotation.T + shift)
    residual_error = float(np.max(np.abs(original['residuals'] - transformed['residuals'])))
    center_error = float(np.linalg.norm(transformed['center'] - (original['center'] @ rotation.T + shift)))
    assert residual_error < 1e-9 and center_error < 1e-9
    planar = np.array([[1., 0, 0], [0, 1., 0], [-1., 0, 0], [0, -1., 0]])
    assert np.linalg.matrix_rank(np.column_stack((2 * planar, np.ones(4)))) == 3
    assert crystal.fit_sphere(planar)['status'] == 'rank_deficient'
    adaptive_rows = []
    for degree in (2, 13):
        axis = np.array([.3, -.4, math.sqrt(.75)])
        full = None
        for count in (200, 12, 40):
            calls = []
            polynomial = Legendre.basis(degree)
            def observe(direction):
                calls.append(np.array(direction).copy())
                return math.sqrt(2 * degree + 1) * polynomial(float(np.dot(direction, axis)))
            directions, values = crystal.adaptive_directions(count, observe, 123456)
            assert len(calls) == count
            assert np.allclose(np.linalg.norm(directions, axis=1), 1, atol=1e-13)
            assert np.array_equal(directions, np.asarray(calls))
            if count == 200:
                full = directions
            else:
                assert np.array_equal(directions, full[:count])
            adaptive_rows.append(dict(degree=degree, requested=count, callback_calls=len(calls),
                                      causal_prefix_matches=True))
    runs = saved['sphere_runs'] + saved.get('odd_control_runs', [])
    assert all(row['measurement_evaluations'] == row['samples'] for row in runs)
    assert all(math.isfinite(row['heldout_residual_population_sd']) for row in runs)
    return dict(independent_centered_fits=fits, maximum_center_difference=max_center,
                maximum_radius_difference=max_radius, maximum_RMS_identity_error=max_identity,
                rough_cloud_rigid_transform_residual_error=residual_error,
                rough_cloud_rigid_transform_center_error=center_error,
                coplanar_rank_deficiency_checked=True, adaptive_callbacks=adaptive_rows,
                saved_assay_rows_checked=len(runs),
                odd_controls_present=bool(saved.get('odd_control_runs')))


def ring_and_calibration(saved):
    checks = 0
    for collection in (saved['ring']['patterns_64'], saved['ring']['worked_example_12']):
        for pattern in collection.values():
            x = pattern['values']
            n = len(x)
            edge_energy = sum((x[i] - x[(i + 1) % n]) ** 2 for i in range(n))
            coefficients = [sum(value * cmath.exp(-2j * math.pi * k * j / n)
                                for j, value in enumerate(x)) / n for k in range(n)]
            energy = n * sum(4 * math.sin(math.pi * k / n) ** 2 * abs(c) ** 2
                             for k, c in enumerate(coefficients))
            assert abs(edge_energy - pattern['dirichlet_energy']) < 1e-12
            assert abs(edge_energy - energy) < 1e-9
            assert abs(sum(v * v for v in x) / n - sum(abs(c) ** 2 for c in coefficients)) < 1e-12
            checks += 1
    sample = saved['ring']['worked_example_12']
    assert sample['clustered']['dirichlet_energy'] == 8
    assert sample['alternating']['dirichlet_energy'] == 48
    assert sample['clustered']['sample_sd'] == sample['alternating']['sample_sd']
    fixture = saved['calibration']
    values = fixture['calibration_values']
    assert fixture['heldout_test_value'] == 14
    assert 14 not in values and not fixture['heldout_value_included_in_calibration']
    for case, observed in [('original', values), ('one_deep_pit', values + [-20])]:
        ordered = sorted(observed)
        half = len(ordered) // 2
        for method, reduce in [('half_means', statistics.mean), ('median_halves', statistics.median)]:
            q1, q3 = reduce(ordered[:half]), reduce(ordered[-half:])
            lower, upper = q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)
            result = fixture['results'][case][method]
            assert abs(lower - result['lower']) < 1e-12 and abs(upper - result['upper']) < 1e-12
            assert result['heldout_14_flagged'] == (not lower <= 14 <= upper)
    assert saved['aliasing']['samplers']['regular']['largest_sampled_absolute_height'] < 1e-12
    assert abs(3 * math.sin(12 * (math.pi / 24)) - 3) < 1e-15
    return dict(direct_DFT_and_edge_checks=checks, twelve_point_energies=[8, 48],
                frozen_calibration_cases=4, calibration_and_test_disjoint=True,
                exact_aligned_aliasing_example_checked=True)


def tiling_checks():
    saved = json_file('tiling_results.json')
    data_path = ROOT / saved['protocol']['source_path']
    assert hashlib.sha256(data_path.read_bytes()).hexdigest() == saved['protocol']['source_sha256']
    templates = json.loads(data_path.read_text())
    rows = []
    for graph in saved['graphs']:
        adjacency = templates[graph['name']]['neighbors']
        n = len(adjacency)
        assert n == graph['vertices']
        edges = [(i, j) for i, neighbors in enumerate(adjacency) for j in neighbors if i < j]
        for field in graph['fields']:
            x = np.asarray(field['values'])
            operator = np.array([sum(x[i] - x[j] for j in neighbors)
                                 for i, neighbors in enumerate(adjacency)])
            edge = sum((x[i] - x[j]) ** 2 for i, j in edges)
            expected = n * field['eigenvalue']
            assert abs(edge - expected) < 1e-7
            assert np.linalg.norm(operator - field['eigenvalue'] * x) < 1e-8
            assert abs(np.mean(x)) < 1e-10 and abs(np.mean(x * x) - 1) < 1e-12
        rows.append(dict(graph=graph['name'], vertices=n, edges=len(edges), modes_checked=2))
    return dict(graphs=rows, independent_method='Direct neighbor differences and edge sums')


def truth_vector(clauses, assignment):
    return [int(all(bool(assignment[abs(lit) - 1]) != (lit > 0) for lit in clause))
            for clause in clauses]


def independent_search(n, clauses, start, seed, lag, cap, decay, rate, escape):
    """Small separate reference; current assignment truth is recomputed directly."""
    rng = random.Random(seed)
    assignment = list(start)
    history = [truth_vector(clauses, assignment)]
    memory = [0.] * len(clauses)
    states = [sum(int(v) << i for i, v in enumerate(assignment))]
    for time in range(cap):
        violations = history[-1]
        if not any(violations):
            break
        if lag is not None:
            old = history[max(0, time - lag)]
            memory = [(1 - decay) * value + rate * indicator for value, indicator in zip(memory, old)]
        weights = [1 + value for value in memory]
        assert min(weights, default=1) >= 1
        assert max(weights, default=1) <= 1 + rate / decay + 1e-10
        chosen = rng.choice([i for i, v in enumerate(violations) if v])
        candidates = sorted(set(abs(lit) - 1 for lit in clauses[chosen]))
        if not candidates:
            break
        scores = []
        for variable in candidates:
            proposed = assignment.copy()
            proposed[variable] = not proposed[variable]
            candidate_truth = truth_vector(clauses, proposed)
            scores.append(sum(w * value for w, value in zip(weights, candidate_truth)))
        if rng.random() < escape:
            variable = rng.choice(candidates)
        else:
            least = min(scores)
            variable = rng.choice([v for v, score in zip(candidates, scores) if score == least])
        assignment[variable] = not assignment[variable]
        history.append(truth_vector(clauses, assignment))
        states.append(sum(int(v) << i for i, v in enumerate(assignment)))
    return assignment, states, history


def delay_checks(delay, saved):
    protocol = saved['protocol']
    data = {item['id']: item for item in saved['dataset']}
    witnesses = states_checked = 0
    for row in saved['runs']:
        item = data[row['instance']]
        clauses, n = item['clauses'], item['n']
        final, states, history = independent_search(
            n, clauses, item['starts'][row['start']], row['search_seed'], row['lag'],
            protocol['flip_cap'], protocol['decay'], protocol['reinforcement'], protocol['random_escape_probability'])
        digest = hashlib.sha256(json.dumps(states, separators=(',', ':')).encode()).hexdigest()
        assert digest == row['trajectory_sha256']
        assert len(states) - 1 == row['flips']
        assert final == row['final_assignment']
        status = 'UNKNOWN' if any(truth_vector(clauses, final)) else 'SAT'
        assert status == row['status']
        assert all((a ^ b).bit_count() == 1 for a, b in zip(states, states[1:]))
        for state, truth in zip(states, history):
            bits = [bool(state >> i & 1) for i in range(n)]
            assert truth == truth_vector(clauses, bits)
            states_checked += 1
        if status == 'SAT':
            assert not any(truth_vector(clauses, final))
            witnesses += 1
        costs = row['costs']
        m = len(clauses)
        assert costs['assignment_evaluations'] == 1 + row['flips'] + costs['candidate_evaluations']
        assert costs['full_clause_examinations'] == m * costs['assignment_evaluations']
        assert costs['weighted_sum_terms'] == m * costs['candidate_evaluations']
        assert costs['memory_scalar_updates'] == (m * row['flips'] if row['lag'] is not None else 0)
    brute_labels = []
    for item in data.values():
        if item['n'] not in (3, 12):
            continue
        n, clauses = item['n'], item['clauses']
        count = sum(not any(truth_vector(clauses, [bool(state >> i & 1) for i in range(n)]))
                    for state in range(1 << n))
        assert ('SAT' if count else 'UNSAT') == item['exact_formula_label']
        brute_labels.append(dict(instance=item['id'], n=n, solution_count=count))
    negatives = [r for r in saved['runs'] if data[r['instance']]['exact_formula_label'] == 'UNSAT']
    assert len(negatives) == 10 and all(r['status'] == 'UNKNOWN' for r in negatives)
    fixtures = [(0, [], [], 'SAT'), (0, [[]], [], 'UNKNOWN'),
                (1, [[1], [-1]], [False], 'UNKNOWN'),
                (2, [[1, 1], [-1, 2], [-2]], [False, False], 'UNKNOWN'),
                (1, [[1, -1]], [False], 'SAT')]
    for n, clauses, start, expected in fixtures:
        result = delay.guided_search(n, clauses, start, seed=88, lag=4, cap=7)
        assert result['status'] == expected
        assert 1 <= result['max_weight'] <= 6 + 1e-10
    for row in saved['linear_feedback']:
        eta, lag, values = row['eta'], row['lag'], row['values']
        for t in range(len(values) - 1):
            old = values[t - lag] if t >= lag else 1
            assert abs(values[t + 1] - (values[t] - eta * old)) < 1e-10
        if lag == 0:
            assert max(abs(v - (1 - eta) ** t) for t, v in enumerate(values)) < 1e-12
        elif lag == 1:
            roots = np.roots([1., -1., eta])
            expected = sorted(abs(z) for z in roots)
            assert np.allclose(expected, sorted(row['characteristic_root_moduli']), atol=1e-12)
    return dict(independent_trajectory_replays=len(saved['runs']), state_energy_checks=states_checked,
                SAT_witnesses=witnesses, exhaustive_small_labels=brute_labels,
                negative_control_UNKNOWN=len(negatives), generic_CNF_fixtures=len(fixtures),
                linear_feedback_trajectories=len(saved['linear_feedback']),
                weight_bound=[1, 6], current_truth_recomputed=True,
                cost_arithmetic_checked=True)


def main():
    crystal = load_module('audited_crystal_engine', 'crystal_experiment.py')
    delay = load_module('audited_crystal_delay', 'delay_experiment.py')
    saved_crystal = json_file('crystal_results.json')
    saved_delay = json_file('delay_results.json')
    result = dict(interpretation='Independent finite audit; no universal SAT or sampling guarantee follows.',
                  polynomial=polynomial_checks(crystal),
                  sphere=sphere_checks(crystal, saved_crystal),
                  ring_and_calibration=ring_and_calibration(saved_crystal),
                  tiling=tiling_checks(), delay=delay_checks(delay, saved_delay),
                  limitations=[
                      'Floating-point comparisons are numerical cross-checks, not interval certificates.',
                      'Finite held-out surfaces do not certify every unseen surface feature.',
                      'The SAT sample is small and the only UNSAT family is an exhaustive three-variable control.',
                      'Equal flip caps and named work counters are not end-to-end runtime equality.',
                      'No browser rendering is performed by this mathematical audit.'],
                  failures=[])
    output = HERE / 'audit_results.json'
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(dict(output=str(output), sphere=result['sphere']['saved_assay_rows_checked'],
                         SAT_replays=result['delay']['independent_trajectory_replays'], failures=[])))


if __name__ == '__main__':
    main()
