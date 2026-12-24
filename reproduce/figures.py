"""Redraw the disclosure, layout and optional geometry diagrams using NumPy, SciPy and Matplotlib.

Run python3 figures.py in this folder. No data files or TeX installation needed.
The output width is 160 mm. All plotted values are analytical model predictions.
"""

from math import pi, sqrt
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.special import ellipe

OUT = Path(__file__).resolve().parent.parent / "figures"
OUT.mkdir(exist_ok=True)
WIDTH = 160 / 25.4
W = WIDTH * 72
NAVY, TEAL, RUST, BLUE = "#12334A", "#006D70", "#B74B25", "#53759B"
GRAY, GRID = "#40596A", "#D7E1E6"
DASH, SHORT, ALTERNATE = (0, (5, 2.1)), (0, (1, 1.65)), (0, (6, 1.7, 1.2, 1.7))
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.1,
        "text.color": NAVY,
        "mathtext.fontset": "dejavusans",
        "mathtext.default": "it",
        "axes.labelcolor": NAVY,
        "axes.labelsize": 8.5,
        "axes.edgecolor": GRAY,
        "axes.linewidth": 0.65,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "xtick.labelsize": 7.3,
        "ytick.labelsize": 7.3,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.major.pad": 2.1,
        "ytick.major.pad": 2.1,
        "legend.frameon": False,
        "legend.fontsize": 7.8,
        "pdf.fonttype": 42,
        "pdf.use14corefonts": False,
        "lines.solid_capstyle": "round",
        "lines.dash_capstyle": "round",
    }
)


def save(fig, name):
    fig.savefig(
        OUT / (name + ".pdf"),
        format="pdf",
        facecolor="white",
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


def order():
    height = W / 3.4
    fig = plt.figure(figsize=(WIDTH, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(0, height))
    ax.axis("off")

    def label(x, y, text, color=NAVY, size=8.3, bold=False):
        ax.text(
            x,
            y,
            text,
            ha="center",
            va="center",
            fontsize=size,
            color=color,
            fontweight="bold" if bold else "normal",
        )

    def box(x, y, width, text, edge, fill):
        ax.add_patch(
            FancyBboxPatch(
                (x - width / 2, y - 12),
                width,
                24,
                boxstyle="round,pad=0,rounding_size=3",
                ec=edge,
                fc=fill,
                lw=0.8,
            )
        )
        label(x, y, text, edge, 8.7, True)

    def arrow(x1, x2, y, text="", color=GRAY):
        ax.add_patch(
            FancyArrowPatch(
                (x1, y),
                (x2, y),
                arrowstyle="-|>",
                mutation_scale=6.8,
                lw=0.85,
                color=color,
            )
        )
        if text:
            label((x1 + x2) / 2, y + 8.4, text, color, 7.65)

    for x, desc in [
        (40, r"$t_0$   Report"),
        (151, r"$t_1$   First bit"),
        (322, r"$t_2$   Second bit"),
        (417, r"$P_{\rm det}^{\star}$"),
    ]:
        label(x, 120, desc, NAVY, 8.3, True)
    for y in [108, 59, 10]:
        ax.plot([2, W - 2], [y, y], color=GRID, lw=0.68)
    axis, sign = (r"Axis $J$", TEAL, "#EDF7F5"), (r"Sign $S$", RUST, "#FCF2EB")
    q, v, a, ab = 0.8, 0.90, 0.90, 0.35
    for y, first, last, action, survival in (
        (83.5, axis, sign, "Measure, save result", a),
        (34.5, sign, axis, "Keep qubit", ab),
    ):
        box(40, y, 75, r"Path report $g$", NAVY, "#EFF4F7")
        arrow(79, 122, y, "Qubit")
        box(151, y, 54, *first)
        arrow(179, 293, y, action, first[1])
        box(322, y, 54, *last)
        arrow(350, 379, y)
        score = 0.5 + sqrt(1 - (2 * q - 1) ** 2) * v * sqrt((1 + survival**2) / 2) / 4
        label(417, y, f"{score:.3%}", first[1], 11.5, True)
    save(fig, "order")


def style(ax):
    ax.set_axisbelow(True)
    ax.grid(visible=True, axis="y", color=GRID, linewidth=0.5)


def geometry():
    fig = plt.figure(figsize=(WIDTH, WIDTH / 2.65))
    lam = np.linspace(0.0, 1.0, 1001)
    curves = [
        ("One axis", np.ones_like(lam), BLUE, ALTERNATE),
        ("Two orthogonal axes", np.sqrt((1 + lam**2) / 2), RUST, DASH),
        ("Three equally spaced axes", (1 + np.sqrt(1 + 3 * lam**2)) / 3, TEAL, SHORT),
        ("Uniform circle", (2 / pi) * ellipe(1 - lam**2), NAVY, "-"),
    ]
    for i, pos in enumerate([0.087, 0.582]):
        ax = fig.add_axes([pos, 0.198, 0.399, 0.643])
        style(ax)
        for title, data, col, ls in reversed(curves):
            ax.plot(
                lam,
                data / data[0] if i else data,
                c=col,
                ls=ls,
                label=title,
                lw=1.39 if ls == SHORT else 1.19,
            )
        ax.set_xlim(0, 1)
        ax.set_xticks(np.linspace(0, 1, 6))
        ax.set_xlabel(r"Coherence factor $\lambda$", labelpad=2)
        ax.set_ylim((0.969, 1.616) if i else (0.606, 1.034))
        ax.set_yticks([1, 1.2, 1.4, 1.6] if i else [0.7, 0.8, 0.9, 1])
        ax.set_ylabel(
            r"$K_\lambda/K_0$" if i else r"$K_\lambda/v$", labelpad=4.4, fontsize=9.3
        )
    handles = [
        Line2D([], [], color=c, lw=1.35, ls=ls, label=t) for t, _, c, ls in curves
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=4,
        columnspacing=1.48,
        handletextpad=0.52,
        handlelength=2.7,
        borderaxespad=0.12,
        bbox_to_anchor=(0.508, 1),
    )
    save(fig, "geometry")


def seven():
    fig = plt.figure(figsize=(WIDTH, WIDTH / 2.8))
    ax = fig.add_axes([0.091, 0.196, 0.581, 0.759])
    style(ax)
    curves = [
        ("Full calibration\nQuantum memory", 1, 1, BLUE, ALTERNATE, "o"),
        ("Low order, random layout\nQuantum memory", 0.8, 1, TEAL, DASH, "s"),
        ("Low order, fixed layout\nQuantum memory", 0.75, 1, RUST, SHORT, "^"),
        ("Full calibration\nClassical memory", 1, 1 / sqrt(2), NAVY, "-", "o"),
    ]
    for i, (title, s, k, col, ls, marker) in enumerate(curves):
        # The angular parameter keeps the vertical tangents at the endpoints.
        u = np.linspace(0, pi / 2, 1001)
        q = 50 * (1 + s * np.sin(u))
        p = 50 + 25 * k * s * np.cos(u)
        ax.plot(
            q,
            p,
            color=col,
            lw=1.45 if ls == SHORT else 1.3,
            ls=ls,
            label=title,
            marker=marker,
            markevery=[-1],
            clip_on=False,
            ms=[6.6, 4.3, 5, 2.7][i],
            mfc="white" if i == 0 else col,
            mec=col,
            mew=1,
            zorder=4,
        )
    ax.set_xlim(50, 100)
    ax.set_ylim(49.5, 76)
    ax.set_xticks([50, 60, 70, 80, 90, 100])
    ax.set_yticks([50, 55, 60, 65, 70, 75])
    ax.set_xlabel(r"Required path accuracy $q$ (%)", labelpad=2)
    ax.set_ylabel(r"Detection probability (%)", labelpad=4)
    qstar = 50 * (1 + sqrt(0.28))
    pstar = 50 + 25 * sqrt(0.8**2 - 0.28)
    ax.plot(
        qstar, pstar, "o", markersize=4.4, mec=NAVY, mew=0.95, mfc="white", zorder=5
    )
    ax.annotate(
        r"$q_\ast$ = " + f"{qstar:.2f}%",
        xy=(qstar, pstar),
        xytext=(61, 56.9),
        ha="center",
        va="center",
        color=NAVY,
        fontsize=8.2,
        arrowprops={"arrowstyle": "-|>", "lw": 0.85, "color": NAVY, "shrinkB": 3.4},
    )
    ax.annotate(
        "87.5%",
        xy=(87.5, 50.0),
        xytext=(80, 51.9),
        ha="center",
        va="center",
        color=RUST,
        fontsize=7.25,
        arrowprops={"arrowstyle": "-|>", "lw": 0.75, "color": RUST, "shrinkB": 3.8},
    )
    for i, (title, s, k, color, ls, marker) in enumerate(curves):
        y = 0.827 - 0.193 * i
        heading, sub = title.split("\n")
        fig.add_artist(
            Line2D(
                [0.711, 0.734, 0.757],
                [y] * 3,
                color=color,
                lw=1.4,
                ls=ls,
                marker=marker,
                ms=[5.4, 4.3, 5.0, 3.5][i],
                markevery=[1],
                mfc="white" if i == 0 else color,
                mec=color,
                transform=fig.transFigure,
            )
        )
        fig.text(0.769, y, heading, va="center", fontsize=7.7, color=NAVY)
        fig.text(0.769, y - 0.064, sub, va="center", fontsize=7.4, color=GRAY)
    save(fig, "seven")


if __name__ == "__main__":
    order()
    geometry()
    seven()
