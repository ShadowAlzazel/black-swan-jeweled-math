"""Draw exact transport relations and analytical transfer-matrix eigenvalues."""

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

HERE = Path(__file__).resolve().parent
INK, TEAL, AMBER, VIOLET = "#16313a", "#087e79", "#ad4a26", "#7657a9"
MUTED = "#61757c"


def draw():
    figure = plt.figure(figsize=(11.3, 5.2))
    layout = figure.add_gridspec(2, 2, width_ratios=(1.04, 1), height_ratios=(0.8, 1.2),
                               left=0.045, right=0.96, bottom=0.20, top=0.89,
                               wspace=0.24, hspace=0.22)
    chain = figure.add_subplot(layout[0, 0])
    triangle = figure.add_subplot(layout[1, 0])
    spectrum = figure.add_subplot(layout[:, 1])
    chain.set_title("Local differences and cycle consistency", loc="left",
                    fontsize=14, fontweight="bold", color=INK, pad=18)
    xs = (0, 1, 2)
    chain.plot(xs, [0] * 3, color=TEAL, lw=2.3, zorder=1)
    chain.scatter(xs, [0] * 3, s=240, facecolor="white", edgecolor=TEAL, lw=1.6, zorder=2)
    for i, x in enumerate(xs, 1):
        chain.text(x, 0, f"$x_{i}$", ha="center", va="center", color=INK, fontsize=10)
    for x, label in ((0.5, "$y_1=x_1\\oplus x_2$"), (1.5, "$y_2=x_2\\oplus x_3$")):
        chain.text(x, 0.29, label, ha="center", color=TEAL, fontsize=10)
    chain.text(1, -0.45, "$\\mathrm{NAE}(x_1,x_2,x_3)$  ⇔  $y_1\\vee y_2$",
               color=INK, fontsize=13, ha="center")
    chain.set(xlim=(-0.22, 2.22), ylim=(-0.65, 0.5))
    chain.axis("off")

    vertices = ((0, 0), (-0.82, -1.28), (0.82, -1.28))
    for i, j in ((0, 1), (1, 2), (2, 0)):
        a, b = vertices[i], vertices[j]
        triangle.plot((a[0], b[0]), (a[1], b[1]), color=AMBER, lw=2.3, zorder=1)
        x, y = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
        triangle.text(x, y, "1", ha="center", va="center", color=AMBER, fontsize=11,
                      bbox=dict(boxstyle="circle,pad=0.18", facecolor="white", edgecolor="none"))
    for i, (x, y) in enumerate(vertices, 1):
        triangle.scatter([x], [y], s=260, facecolor="white", edgecolor=AMBER, lw=1.6, zorder=2)
        triangle.text(x, y, f"$x_{i}$", ha="center", va="center", color=INK, fontsize=10)
    triangle.text(0, -1.0, "$1\\oplus1\\oplus1=1$", color=AMBER, ha="center", fontsize=11.5)
    triangle.text(0, -1.67, "Every lifted cycle must have XOR zero", color=MUTED,
                  ha="center", fontsize=10)
    triangle.set(xlim=(-1.25, 1.25), ylim=(-1.85, 0.12), aspect="equal")
    triangle.axis("off")

    spectrum.set_title("Golden growth and complex parity phase", loc="left",
                       fontsize=14, fontweight="bold", color=INK, pad=18)
    spectrum.add_patch(Circle((0, 0), 1, fill=False, linestyle=(0, (3, 3)),
                              edgecolor="#c6d4d6", lw=1))
    spectrum.axhline(0, color="#a7b8bc", lw=0.85)
    spectrum.axvline(0, color="#a7b8bc", lw=0.85)
    phi = (1 + math.sqrt(5)) / 2
    spectrum.scatter((phi, -1 / phi), (0, 0), s=70, color=TEAL, zorder=3)
    spectrum.scatter((-0.5, -0.5), (math.sqrt(3) / 2, -math.sqrt(3) / 2),
                     s=70, color=VIOLET, zorder=3)
    spectrum.annotate("$\\varphi$", (phi, 0), (phi, 0.17), ha="center", color=TEAL, fontsize=13)
    spectrum.annotate("$-\\varphi^{-1}$", (-1 / phi, 0), (-0.8, 0.18),
                      ha="center", color=TEAL, fontsize=12)
    spectrum.annotate("$e^{2\\pi i/3}$", (-0.5, math.sqrt(3) / 2), (-0.5, 1.08),
                      ha="center", color=VIOLET, fontsize=12)
    spectrum.annotate("$e^{-2\\pi i/3}$", (-0.5, -math.sqrt(3) / 2), (-0.5, -1.14),
                      ha="center", color=VIOLET, fontsize=12)
    spectrum.set(xlim=(-1.16, 1.95), ylim=(-1.3, 1.3), aspect="equal",
                 xlabel="Real part", ylabel="Imaginary part")
    spectrum.set_xticks((-1, 0, 1))
    spectrum.set_yticks((-1, 0, 1))
    spectrum.tick_params(length=0, labelsize=9, colors=MUTED)
    spectrum.xaxis.label.set_color(MUTED)
    spectrum.yaxis.label.set_color(MUTED)
    spectrum.spines[:].set_visible(False)
    legend = [Line2D([0], [0], marker="o", ls="", color=TEAL, markersize=6,
                     label="Ordinary counting channel"),
              Line2D([0], [0], marker="o", ls="", color=VIOLET, markersize=6,
                     label="Signed parity channel")]
    figure.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.74, 0.015),
                  frameon=False, fontsize=9, ncol=1, labelcolor=INK)
    figure.savefig(HERE / "transport_and_phase.png", dpi=175, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    draw()
