"""Compare equal-RMS low and high Laplacian modes on existing tiling graphs.

Uses the saved Experiment 03 adjacency data without changing or copying it.
The results are numerical decompositions of finite graphs, not SAT bounds.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / '03_golden_sweep/tiling_templates.json'


def graph_laplacian(neighbors):
    n = len(neighbors)
    adjacency = np.zeros((n, n), dtype=float)
    for i, adjacent in enumerate(neighbors):
        for j in adjacent:
            if not isinstance(j, int) or not 0 <= j < n or j == i:
                raise ValueError('invalid neighbor index')
            adjacency[i, j] = 1
    if not np.array_equal(adjacency, adjacency.T):
        raise ValueError('saved adjacency must be symmetric')
    return np.diag(adjacency.sum(axis=1)) - adjacency


def analyze_graph(name, template):
    laplacian = graph_laplacian(template['neighbors'])
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)
    positive = np.flatnonzero(eigenvalues > 1e-9)
    if not len(positive):
        raise ValueError('graph has no positive mode')
    n = len(laplacian)
    edges = [(i, j) for i, row in enumerate(template['neighbors']) for j in row if j > i]
    fields = []
    for label, index in [('low', int(positive[0])), ('high', n - 1)]:
        field = eigenvectors[:, index].copy()
        field -= field.mean()
        field /= np.sqrt(np.mean(field * field))
        pivot = np.flatnonzero(np.abs(field) > 1e-8)[0]
        if field[pivot] < 0:
            field *= -1
        energy = float(sum((field[i] - field[j]) ** 2 for i, j in edges))
        quadratic = float(field @ laplacian @ field)
        expected = float(n * eigenvalues[index])
        error = float(np.linalg.norm(laplacian @ field - eigenvalues[index] * field))
        assert abs(field.mean()) < 1e-10
        assert abs(np.mean(field * field) - 1) < 1e-12
        assert abs(energy - quadratic) < 1e-8
        assert abs(energy - expected) < 1e-7
        assert error < 1e-8
        fields.append(dict(label=label, eigenvalue=float(eigenvalues[index]),
                           mean=float(field.mean()), rms=float(np.sqrt(np.mean(field * field))),
                           sample_sd=float(np.std(field, ddof=1)), dirichlet_energy=energy,
                           expected_n_times_eigenvalue=expected, eigenpair_residual=error,
                           values=field.tolist()))
    return dict(name=name, vertices=n, edges=len(edges),
                connected_components=int(np.count_nonzero(np.abs(eigenvalues) < 1e-9)),
                source_description=template['source'], fields=fields,
                high_to_low_energy_ratio=fields[1]['dirichlet_energy'] / fields[0]['dirichlet_energy'])


def run():
    data = json.loads(SOURCE.read_text())
    return dict(protocol=dict(source_path='experiments/03_golden_sweep/tiling_templates.json',
                              source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
                              laplacian='unnormalized L=D-A; unit edge weights',
                              field_normalization='zero mean, RMS one',
                              numerical_tolerance=1e-7),
                graphs=[analyze_graph(name, data[name]) for name in ('hat', 'pinwheel', 'square')],
                interpretation=[
                    'Equal variance does not imply equal neighbor variation.',
                    'For a normalized eigenmode, Dirichlet energy equals n times its eigenvalue.',
                    'These fields have equal variance but need not have the same value histogram.',
                    'Repeated eigenvalues permit different eigenvector bases; invariant energies remain comparable.',
                    'All graphs are fixed finite patches; no asymptotic or SAT performance conclusion follows.'])


if __name__ == '__main__':
    result = run()
    output = HERE / 'tiling_results.json'
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({g['name']: {'vertices': g['vertices'], 'energy_ratio': g['high_to_low_energy_ratio']}
                      for g in result['graphs']}))
