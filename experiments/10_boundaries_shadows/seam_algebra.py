"""Exact algebra of a proposed seam model; no all-level Spectre claim.

The word rule is taken as an explicit finite symbolic model. Its relation to
actual Spectre boundaries is the observed proposal recorded by Fang & Fox.
This program does not assume that rule when solving CNF or realizing shadows.
"""
from __future__ import annotations

import cmath
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
RULES = {'a': 'bcb', 'b': 'abc', 'c': 'bcbabcb', 'd': 'adc'}


def polynomial_product(left, right):
    output = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            output[i + j] += a * b
    return output


def fibonacci(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def lucas(n):
    if n == 0:
        return 2
    return fibonacci(n - 1) + fibonacci(n + 1)


def matvec(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def det3(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def run():
    matrix = [[RULES[name].count(symbol) for symbol in 'abcd'] for name in 'abcd']
    boundary = [row[:3] for row in matrix[:3]]
    trace = sum(boundary[i][i] for i in range(3))
    trace_square = sum(boundary[i][j] * boundary[j][i] for i in range(3) for j in range(3))
    boundary_polynomial = [1, -trace, (trace * trace - trace_square) // 2, -det3(boundary)]
    assert boundary_polynomial == polynomial_product([1, 1], [1, -4, -1])
    bulk = [[7, 1], [6, 1]]
    bulk_polynomial = [1, -(bulk[0][0] + bulk[1][1]), bulk[0][0] * bulk[1][1] - bulk[0][1] * bulk[1][0]]
    assert bulk_polynomial == [1, -8, 1]
    combined = polynomial_product(polynomial_product([1, -1], bulk_polynomial), [1, -4, -1])
    assert combined == [1, -13, 44, -28, -5, 1]
    lengths = [2, 2, 4, 6]
    rows = []
    for k in range(13):
        expected = [fibonacci(3 * k + 3), fibonacci(3 * k + 3), lucas(3 * k + 3), fibonacci(3 * k + 3) + 4]
        assert lengths == expected
        rows.append(dict(level=k, lengths=dict(zip('abcd', lengths))))
        lengths = matvec(matrix, lengths)
    phi = (1 + math.sqrt(5)) / 2
    assert abs(phi**3 - (2 + math.sqrt(5))) < 1e-14
    left_a, left_b, right = [1, 0], [0, 1], [1, 0]

    def power(values):
        return [abs(sum(value * cmath.exp(-2j * math.pi * i * k / len(values))
                        for i, value in enumerate(values)))**2 for k in range(len(values))]

    powers = [power(left_a), power(left_b)]
    assert all(abs(a - b) < 1e-12 for a, b in zip(*powers))
    glued = [sum(a * b for a, b in zip(left, right)) for left in (left_a, left_b)]
    assert glued == [1, 0]
    return dict(
        source=dict(url='https://github.com/ShadowAlzazel/Fang-and-Fox-Lemma-Office/blob/7702293d32f46f7edfe7c1bd4a0141ae105f972a/results/spectre/JOURNEY.md',
                    scope='The proposed word rule is observed at finite geometric levels. Algebra here is exact for this explicit symbolic model; it does not prove the rule for all Spectre supertiles.'),
        symbolic_boundary=dict(rules=RULES, row_count_matrix=matrix,
                               three_arc_characteristic_descending=boundary_polynomial,
                               dominant_eigenvalue=2 + math.sqrt(5), golden_ratio_cubed=phi**3,
                               initial_arc_lengths=[2, 2, 4, 6], checked_levels=rows),
        bulk=dict(matrix=bulk, characteristic_descending=bulk_polynomial,
                  dominant_eigenvalue=4 + math.sqrt(15)),
        conditional_combination=dict(characteristic_descending=combined,
                                     recurrence=[13, -44, 28, 5, -1],
                                     scope='Bulk recurrence driven by the claimed constant/Fibonacci seam forms. The algebraic implication does not establish the geometric premise.'),
        labeled_gluing=dict(left_a=left_a, left_b=left_b, right=right,
                            boundary_labels=[0, 1], left_totals=[sum(left_a), sum(left_b)],
                            sorted_left_histograms=[sorted(left_a), sorted(left_b)],
                            Fourier_power=powers, glued_counts=glued,
                            interpretation='Total count, unlabeled histogram, and Fourier power can agree while gluing to a fixed labeled boundary gives different answers. Full phase/labels distinguish the tables.'),
        interpretation=[
            'The golden ratio is derived from the explicit substitution matrix.',
            'A small state recurrence for special local pattern counts does not bound arbitrary SAT interface states.',
            'Fuglede spectrality is translation-invariant; arbitrary boundary gluing need not be. Do not conflate these properties.',
            'No general SAT complexity improvement or all-level Spectre proof is claimed.'])


if __name__ == '__main__':
    result = run()
    output = HERE / 'seam_results.json'
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'output': str(output), 'boundary_eigenvalue': result['symbolic_boundary']['dominant_eigenvalue'],
                      'gluing_counts': result['labeled_gluing']['glued_counts']}))
