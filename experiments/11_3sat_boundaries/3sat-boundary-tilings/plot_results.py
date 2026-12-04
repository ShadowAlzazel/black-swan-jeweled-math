"""Draw the exact grid example and theorem curves. Requires Matplotlib."""

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter

from run_experiments import fibonacci

HERE = Path(__file__).resolve().parent
INK, MUTED = "#172d35", "#4a6068"
TEAL, AMBER = "#0a706d", "#9e451d"


def draw():
    evidence = json.loads((HERE / "results.json").read_text())
    figure, (grid, chart) = plt.subplots(1, 2, figsize=(10.4, 4.35),
                                         gridspec_kw={"width_ratios": [0.87, 1.3]})
    figure.subplots_adjust(left=0.055, right=0.965, bottom=0.21, top=0.83, wspace=0.29)
    for ax, title in ((grid, "What one zero forces"), (chart, "What a wider cut costs")):
        ax.set_title(title, color=INK, fontsize=15, loc="left", fontweight="bold", pad=18)
    grid.axvspan(-0.52, 2.5, color="#e3f1ee")
    grid.axvspan(2.5, 5.52, color="#faf1e9")
    for y in range(8):
        grid.plot(range(6), [y] * 6, color="#a4b5b7", lw=0.9, zorder=1)
    for x in range(6):
        grid.plot([x] * 8, range(8), color="#a4b5b7", lw=0.9, zorder=1)
    grid.axvline(2.5, color=INK, ls=(0, (3, 3)), lw=1)
    for x in range(6):
        grid.scatter([x] * 8, range(8), s=12,
                     facecolors="white", edgecolors="#5b7479", lw=0.65, zorder=2)
    for y in (1, 4, 6):
        grid.plot([2, 3], [y, y], color=AMBER, lw=2.5, zorder=3)
        for x, value, color in ((2, "0", TEAL), (3, "1", AMBER)):
            grid.scatter([x], [y], s=134, facecolor=color, edgecolor="white", lw=0.7, zorder=4)
            grid.text(x, y, value, color="white", size=7.5, ha="center", va="center",
                      fontweight="bold", zorder=5)
    for x, label in ((1, "Processed"), (4, "Remaining")):
        grid.text(x, -0.68, label, ha="center", va="center", fontsize=9.7, color=MUTED)
    grid.set(xlim=(-0.52, 5.52), ylim=(7.52, -0.95), aspect="equal")
    grid.axis("off")

    heights = list(range(2, 41))
    chart.plot(heights, [fibonacci(h + 2) for h in heights], color=TEAL, lw=2.8)
    chart.plot(heights, [2 * h * (h - 1) for h in heights], color=AMBER, lw=2.2,
               linestyle="--")
    runs = [r for r in evidence["grid_symbolic_runs"] if r["relation"] == "cover"]
    chart.scatter([r["side"] for r in runs], [r["peak_binary_clauses"] for r in runs],
                  s=30, color=AMBER, edgecolor="white", lw=0.6, zorder=3)
    chart.set(yscale="log", xlim=(2, 41), ylim=(1, 1e9), xlabel="Grid side length")
    chart.yaxis.set_major_locator(FixedLocator([1, 1e2, 1e4, 1e6, 1e8]))
    chart.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$10^{{{round(math.log10(v))}}}$" if v > 1 else "1"))
    chart.set_xticks([2, 8, 20, 30, 40])
    chart.tick_params(axis="both", labelsize=9, colors=MUTED, length=0, pad=5)
    chart.xaxis.label.set_color(MUTED)
    chart.grid(axis="y", color="#d8e0e0", lw=0.7)
    chart.spines[["top", "right", "left"]].set_visible(False)
    chart.spines["bottom"].set_color("#aab9b9")
    legend = [Line2D([0], [0], lw=2.6, color=TEAL, label="Straight-seam continuation types"),
              Line2D([0], [0], lw=2, ls="--", marker="o", ms=4, color=AMBER,
                     label="Peak binary clauses in the symbolic sweep")]
    figure.legend(handles=legend, loc="lower center", ncol=2, frameon=False,
                  fontsize=9.4, labelcolor=INK, bbox_to_anchor=(0.53, 0.015), columnspacing=2)
    figure.savefig(HERE / "boundary_growth.png", dpi=175, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    draw()
