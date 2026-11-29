"""Export an exact-data mathematical figure; Matplotlib is optional."""
from __future__ import annotations
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parents[1] / 'images/lab09_spectral_crystals.png'


def feedback(eta, lag, steps=60):
    values = [1.0]
    for t in range(steps):
        values.append(values[t] - eta * (1 if t-lag < 0 else values[t-lag]))
    return values


def main():
    results = json.loads((HERE / 'crystal_results.json').read_text())
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'axes.titlesize': 13, 'axes.labelsize': 10,
                         'xtick.labelsize': 9, 'ytick.labelsize': 9})
    figure, axes = plt.subplots(2, 2, figsize=(11.2, 7.7), dpi=140)
    figure.subplots_adjust(top=.84, bottom=.18, left=.085, right=.97, hspace=.63, wspace=.28)
    figure.set_facecolor('white')
    figure.suptitle('Spectral crystal lab', y=.975, fontsize=23, weight='bold', color='#1b293b')
    figure.text(.5, .913, 'The same variance can hide different structure; an honest sample can miss a ripple.',
                ha='center', fontsize=12, color='#52637a')
    blue, pink, gold = '#087ba1', '#bc3d64', '#b17b13'
    for axis in axes.flat:
        axis.grid(color='#e5e9ee', linewidth=.6, zorder=0)
        axis.set_axisbelow(True)
        for spine in axis.spines.values():
            spine.set_color('#c9d1dc')

    axis = axes[0, 0]
    cluster = np.array([1.0]*6 + [-1.0]*6)
    alternate = np.array([1.0, -1.0]*6)
    assert np.std(cluster, ddof=1) == np.std(alternate, ddof=1)
    assert np.sum((cluster-np.roll(cluster, -1))**2) == 8
    assert np.sum((alternate-np.roll(alternate, -1))**2) == 48
    axis.plot(range(12), alternate, '-o', ms=3, lw=1.4, color=pink, label='Alternating · energy 48')
    axis.plot(range(12), cluster, '-o', ms=3, lw=1.8, color=blue, label='Clustered · energy 8')
    axis.set(title='A · Same twelve values, sixfold energy difference', xlabel='Ring index (last joins first)',
             ylabel='Residual', ylim=(-1.5, 1.5), xlim=(-.2, 11.2))
    axis.legend(frameon=False, fontsize=8, loc='upper center', ncol=1)

    axis = axes[0, 1]
    theta = np.linspace(0, 2*np.pi, 1201)
    sample_theta = 2*np.pi*np.arange(12)/12
    axis.plot(theta, 3*np.sin(12*theta), color=blue, lw=1.4)
    axis.scatter(sample_theta, np.zeros(12), s=28, facecolor='white', edgecolor=pink, lw=1.6, zorder=4,
                 label='12 regular samples: all zero')
    axis.set(title='B · A deliberately aligned blind spot', xlabel='Angle theta', ylabel='Height (mm)',
             xlim=(0, 2*np.pi), ylim=(-3.8, 3.8), xticks=[0, np.pi, 2*np.pi], xticklabels=['0', 'π', '2π'])
    axis.legend(frameon=False, fontsize=8, loc='upper center')

    axis = axes[1, 0]
    methods = ['latitude_longitude', 'fibonacci', 'random', 'adaptive_observed']
    rows = [next(x for x in results['sphere_summary']
                 if x['degree'] == 24 and x['samples'] == 12 and x['method'] == method) for method in methods]
    x = np.arange(4)
    axis.bar(x-.17, [r['mean_in_sample_residual_sd'] for r in rows], width=.33, color=blue,
             label='At sampled points', zorder=3)
    axis.bar(x+.17, [r['mean_heldout_residual_sd'] for r in rows], width=.33, color=pink,
             label='On independent holdout', zorder=3)
    axis.axhline(1, color=gold, ls='--', lw=1.1, label='True radial SD (different statistic)')
    axis.set(title='C · Fitted residuals: sample versus holdout', ylabel='Mean residual SD (mm)',
             xticks=x, xticklabels=['Regular', 'Golden', 'Random', 'Adaptive'], ylim=(0, 1.65))
    axis.legend(frameon=False, fontsize=8, loc='upper center')
    axis.text(.5, -.32, 'Degree 24 · 12 measurements · means over eight orientations\nEven-degree example; see the odd-degree control in the report.',
              transform=axis.transAxes, ha='center', fontsize=8, color='#52637a')

    axis = axes[1, 1]
    a, b = feedback(1.2, 0), feedback(1.2, 1)
    axis.plot(a, color=blue, lw=1.8, label='Current value: lag 0')
    axis.plot(b, color=pink, lw=1.4, label='Stale value: lag 1')
    axis.set(title='D · The same feedback rule with delayed input', xlabel='Update step', ylabel='State x', xlim=(0, 60))
    axis.legend(frameon=False, fontsize=8, loc='upper left')
    axis.text(.5, -.32, 'x[t+1] = x[t] − 1.2 x[t−lag] · a quadratic toy, not SAT',
              transform=axis.transAxes, ha='center', fontsize=8, color='#52637a')

    figure.text(.5, .018, 'Mathematical figure from Experiment 09 data and exact toy constructions; this is not a browser screenshot.',
                ha='center', fontsize=8.5, color='#52637a')
    OUTPUT.parent.mkdir(exist_ok=True)
    figure.savefig(OUTPUT, facecolor='white')
    plt.close(figure)
    print(OUTPUT)


if __name__ == '__main__':
    main()
