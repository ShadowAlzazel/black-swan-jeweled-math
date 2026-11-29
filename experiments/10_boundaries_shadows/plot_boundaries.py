"""Plot exact recorded tables and census cases; optional Matplotlib dependency."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from build_lab import visual_payload

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parents[1] / 'images/lab10_boundaries_shadows.png'
BLUE, ROSE, GOLD, PALE, INK = '#087ca6', '#b33d64', '#b78317', '#dce2e9', '#243249'


def main():
    payload = visual_payload()
    example = payload['boundary']
    census = next(c for c in payload['censuses'] if c['N'] == 12)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'axes.titlesize': 13, 'axes.labelsize': 10,
                         'xtick.labelsize': 9, 'ytick.labelsize': 9})
    figure, axes = plt.subplots(2, 2, figsize=(12.2, 8.0), dpi=140)
    figure.subplots_adjust(top=.855, bottom=.13, left=.075, right=.97, hspace=.62, wspace=.3)
    figure.set_facecolor('white')
    figure.suptitle('Boundaries and shadows', y=.98, fontsize=24, weight='bold', color=INK)
    figure.text(.5, .925, 'Exact compression keeps the labels that a later gluing or realization test still needs.',
                ha='center', fontsize=12, color='#52637a')
    for axis in axes.flat:
        for spine in axis.spines.values():
            spine.set_color('#cbd3df')

    axis = axes[0, 0]
    for (name, row), color in zip(example['runs'].items(), (BLUE, ROSE, GOLD)):
        trace = row['trace']
        steps = [t['step'] for t in trace]
        levels = [np.log2(t['states']+1) for t in trace]
        label = {'row_major': 'Row sweep', 'column_major': 'Column sweep', 'random': 'Random'}[name]
        axis.plot(steps, levels, color=color, lw=1.8, label=label)
        if row['cap_step'] is not None:
            axis.scatter(steps[-1], levels[-1], s=45, facecolors='white', edgecolors=color, zorder=4)
            axis.annotate(f"Cap at step {row['cap_step']}", xy=(steps[-1], levels[-1]),
                          xytext=(steps[-1]+3, levels[-1]+.1), fontsize=8, color=color,
                          arrowprops={'arrowstyle': '-', 'color': color, 'lw': .8})
    axis.set(title='A · One formula, different boundary-table sizes',
             xlabel='Processed variables', ylabel='log₂(realized states + 1)', xlim=(0, example['n']), ylim=(0, 13.5))
    axis.grid(color='#e4e9ee', linewidth=.6)
    axis.legend(frameon=False, fontsize=9, loc='upper right')
    count = int(example['runs']['row_major']['count'])
    assert example['runs']['row_major']['count'] == example['runs']['column_major']['count']
    axis.text(.5, -.31, f'Row and column give the same exact count: {count:,}.\nA capped partial table is discarded; only completed prefixes are drawn.',
              transform=axis.transAxes, ha='center', fontsize=8, color='#52637a')

    axis = axes[0, 1]
    grid = np.zeros((census['N'], census['columns']), dtype=int)
    colors = {'filtered': 0, 'unrealizable': 1, 'realized': 2}
    for cell in census['cells']:
        grid[cell['size']-1, cell['shadow_mask']] = colors[cell['status']]
    axis.imshow(grid, origin='lower', aspect='auto', interpolation='nearest',
                cmap=ListedColormap([PALE, GOLD, BLUE]), vmin=0, vmax=2,
                extent=(-.5, census['columns']-.5, .5, census['N']+.5))
    axis.set(title='B · Exact realizability in ℤ₁₂', xlabel='Shadow index over orders 2, 3, 4, 6, 12',
             ylabel='Proposed set size', xticks=[0, 8, 16, 24, 31], yticks=[1, 4, 8, 12])
    counts = {name: sum(c['status'] == name for c in census['cells']) for name in colors}
    axis.legend(handles=[Patch(facecolor=BLUE, label=f"Realized: {counts['realized']}"),
                         Patch(facecolor=PALE, label=f"Filtered out: {counts['filtered']}"),
                         Patch(facecolor=GOLD, label=f"Pass filters, unrealizable: {counts['unrealizable']}")],
                loc='upper center', bbox_to_anchor=(.5, -.24), ncol=1, frameon=False, fontsize=8)

    axis = axes[1, 0]
    axis.axis('off')
    axis.set_title('C · A scalar count loses a boundary condition', pad=15)
    table = axis.table(cellText=[['Patch A', '1', '0', '1', '1'],
                                ['Patch B', '0', '1', '1', '0']],
                       colLabels=['Left table', 'b = 0', 'b = 1', 'Total', 'Glued count'],
                       cellLoc='center', loc='upper center', bbox=[0, .43, 1, .43])
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    for (r, c), cell in table.get_celld().items():
        cell.set_edgecolor('#cbd3df')
        cell.set_text_props(color=INK)
        if r == 0:
            cell.set_facecolor('#edf1f6')
    axis.text(.5, .28, 'The right patch accepts only b = 0.', ha='center', fontsize=11, color=INK)
    axis.text(.5, .12, 'Identical total counts and identical unlabelled histograms;\ndifferent answers after gluing.', ha='center', fontsize=10, color='#52637a')

    axis = axes[1, 1]
    row = example['runs']['row_major']
    prefix = row['trace'][12]
    processed, frontier = set(row['order'][:prefix['step']]), set(prefix['frontier'])
    points = np.asarray(example['points'])
    # Rotate the drawing only, to display the strip across this landscape panel.
    display = np.column_stack((points[:, 1], -points[:, 0]))
    for a, b in example['edges']:
        axis.plot(display[[a-1, b-1], 0], display[[a-1, b-1], 1], color='#ccd5df', lw=.85, zorder=1)
    fills = [ROSE if i+1 in frontier else BLUE if i+1 in processed else PALE for i in range(len(points))]
    axis.scatter(display[:, 0], display[:, 1], c=fills, s=70, edgecolor=INK, linewidth=.4, zorder=3)
    for i, p in enumerate(display):
        axis.text(p[0], p[1]+.16, i+1, ha='center', va='bottom', fontsize=7, color=INK)
    axis.set(title=f'D · At step {prefix["step"]}, {len(frontier)} boundary variables remain',
             xlim=(-.45, 7.45), ylim=(-3.6, .6), aspect='equal')
    axis.set_xticks([]);axis.set_yticks([])
    axis.legend(handles=[Line2D([], [], marker='o', linestyle='none', color=BLUE, label='Processed interior'),
                         Line2D([], [], marker='o', linestyle='none', color=ROSE, label='Live boundary'),
                         Line2D([], [], marker='o', linestyle='none', color=PALE, label='Unprocessed')],
                loc='upper center', bbox_to_anchor=(.5, -.13), ncol=3, fontsize=8, frameon=False)

    figure.text(.5, .035, 'Mathematical figure from Experiment 10 data; finite exact computations, not a browser screenshot or a general SAT speedup.',
                ha='center', fontsize=9, color='#52637a')
    OUTPUT.parent.mkdir(exist_ok=True)
    figure.savefig(OUTPUT, facecolor='white')
    plt.close(figure)
    print(OUTPUT)


if __name__ == '__main__':
    main()
