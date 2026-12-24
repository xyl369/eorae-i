"""Draw the two panels of Figure 2 using verified rows of scaling.csv."""

import csv
from decimal import Decimal as D
from decimal import localcontext
from itertools import pairwise
from pathlib import Path

from matplotlib.ticker import FormatStrFormatter, LogLocator, NullFormatter

from figures import GRAY, NAVY, RUST, TEAL, WIDTH, Line2D, plt, save, style

SERIES = (
    (r"$F_{\mathrm{blind}}-F_{\mathrm{stat}}$", 3, RUST, "o", "-"),
    (r"$F_{\mathrm{cue}}-F_{\mathrm{blind}}$", 2, TEAL, "s", (0, (4.2, 1.7))),
    (r"$F_{\mathrm{ann}}-F_{\mathrm{cue}}$", 2, NAVY, "^", (0, (2, 1.4))),
)


def data():
    """Take differences before conversion to plotting precision."""
    with (
        Path(__file__).with_name("scaling.csv").open(newline="", encoding="ascii") as f
    ):
        rows = sorted(
            [
                r
                for r in csv.DictReader(f)
                if r["case"] == "2" and D(r["delta"]) >= D("1e-5")
            ],
            key=lambda r: D(r["delta"]),
        )
    assert len(rows) == 14
    x = [D(row["delta"]) for row in rows]
    names = ["F_stat", "F_blind", "F_cue", "F_ann"]
    with localcontext() as ctx:
        ctx.prec = 80
        gains = [
            [D(r[right]) - D(r[left]) for r in rows] for left, right in pairwise(names)
        ]
        scaled = [
            [1000 * g / delta**power for g, delta in zip(values, x)]
            for values, (_, power, *_) in zip(gains, SERIES)
        ]
    return x, gains, scaled


def draw():
    x, gains, scaled = data()
    fig = plt.figure(figsize=(WIDTH, WIDTH / 2.12))
    left = fig.add_axes([0.117, 0.179, 0.363, 0.601])
    right = fig.add_axes([0.611, 0.179, 0.363, 0.601])
    for ax, title in [
        (left, "(a)   Adjacent gains"),
        (right, "(b)   Gains after rescaling"),
    ]:
        style(ax)
        ax.set_title(
            title, loc="left", fontweight="bold", fontsize=8.4, color=NAVY, pad=7.6
        )
        ax.set_xscale("log")
        ax.set_xlim(6.7e-6, 0.285)
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.xaxis.set_minor_locator(LogLocator(base=10, subs=(2, 5), numticks=20))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(which="minor", length=1.5, width=0.4, color=GRAY)
        ax.set_xlabel(r"Final loss $\delta = 1-b$", labelpad=3.2)
    left.set_yscale("log")
    left.set_ylim(3e-19, 4.5e-4)
    left.set_yticks([10.0**k for k in range(-18, -3, 2)])
    left.set_ylabel(r"Score gain $\Delta F$", labelpad=2.8)
    right.set_ylim(0, 3.04)
    right.set_yticks([0.5 * k for k in range(7)])
    right.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    right.set_ylabel(r"$10^3\,\Delta F/\delta^n$", labelpad=3.6)
    handles = []
    for j, (name, power, col, marker, dashes) in enumerate(SERIES):
        kw = {
            "ls": dashes,
            "c": col,
            "lw": 1.15,
            "marker": marker,
            "ms": 3.8 if j != 2 else 4.3,
            "mfc": "white",
            "mec": col,
            "mew": 0.86,
        }
        for ax, y in [(left, gains[j]), (right, scaled[j])]:
            ax.plot(x, y, **kw)
        handles.append(Line2D([], [], **kw, label=name + rf"  ($n={power}$)"))
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.5, 1.0),
        fontsize=8.4,
        handlelength=2.1,
        handletextpad=0.5,
        columnspacing=1.8,
        borderaxespad=0.18,
    )
    save(fig, "scaling")


if __name__ == "__main__":
    draw()
