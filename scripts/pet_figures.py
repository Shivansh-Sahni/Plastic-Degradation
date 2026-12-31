"""Regenerate four figures using only published-summary and reanalysis tables."""

import argparse
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

INK = "#162F48"
GRAY = "#50677A"
GRID = "#DBE5E9"
PALE = "#EEF5F5"
SEA = "#00756D"
GOLD = "#BC501A"
BLUE = "#3258A4"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": GRID,
        "axes.titlecolor": INK,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.axisbelow": True,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "pet_2026",
    }
)


def read(name):
    return pd.read_csv(SRC / (name + ".csv"))


def finish(fig, name):
    OUT.mkdir(exist_ok=True, parents=True)
    for ext in ("svg", "pdf", "png"):
        meta = {"Creator": "PET material study"}
        if ext == "pdf":
            meta.update(CreationDate=None, ModDate=None)
        if ext == "svg":
            meta.update(Date=None)
        fig.savefig(OUT / (name + "." + ext), dpi=300, metadata=meta, facecolor="white")
    # Normalize line-end spaces in Matplotlib path data for text-based review.
    svg = OUT / (name + ".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    if PREVIEW:
        fig.savefig(PREVIEW / (name + ".png"), dpi=92, facecolor="white")
    plt.close(fig)


def heading(fig, x, y, tag, title):
    fig.text(x, y, tag, color=SEA, size=13, weight="bold")
    fig.text(x + 0.033, y, title, size=13, weight="bold")


def subtitle(fig, x, y, label):
    fig.text(x, y, label, size=10, color=GRAY)


def markers():
    return [
        Line2D([], [], ls="", marker=m, color=c, label=l, ms=8)
        for m, c, l in [("o", GOLD, "Film screen"), ("s", SEA, "Powder screen")]
    ]


def retest():
    q = read("design_conditions")
    fig = plt.figure(figsize=(11.4, 5.65))
    heading(fig, 0.035, 0.923, "A", "Rank agreement with the powder retest")
    subtitle(fig, 0.035, 0.857, "58 designs measured in two rounds at matched pH and temperature")
    ax = fig.add_axes([0.16, 0.215, 0.35, 0.555])
    yy = np.r_[np.arange(4), np.arange(4, 8) + 0.6]
    ax.hlines(yy, q.prior_F_to_C, q.prior_C_to_C, lw=2.4, color="#ACC2CB")
    ax.scatter(q.prior_F_to_C, yy, s=84, color=GOLD, zorder=3, edgecolors="white", lw=0.5)
    ax.scatter(
        q.prior_C_to_C, yy, s=38, color=SEA, marker="s", zorder=4, edgecolors="white", lw=0.5
    )
    ax.set(
        ylim=(8.2, -0.7),
        xlim=(0.09, 0.71),
        xticks=np.arange(0.1, 0.71, 0.1),
        yticks=yy,
        yticklabels=[f"pH {x:.1f}" for x in q.ph],
        xlabel="Kendall τ-b",
    )
    ax.grid(axis="x", color=GRID)
    for y, t in [(1.5, 50), (6.1, 70)]:
        ax.text(-0.32, y, f"{t} °C", transform=ax.get_yaxis_transform(), weight="bold", va="center")
    ax.axhline(3.8, color=GRID)
    ax.legend(
        handles=markers(),
        loc="upper center",
        bbox_to_anchor=(0.46, 1.16),
        ncol=2,
        frameon=False,
        handletextpad=0.2,
    )
    heading(fig, 0.569, 0.923, "B", "Performance after selection")
    subtitle(fig, 0.569, 0.857, "Mean share of the best powder result in each group")
    ax = fig.add_axes([0.63, 0.215, 0.316, 0.555])
    d = read("retest_summary").query("scope=='all' and target=='C'")
    for col, c, m in [("matched", SEA, "s"), ("switched", GOLD, "o"), ("random", GRAY, "^")]:
        vals = d[col].values * 100
        ax.plot(
            d.k,
            vals,
            color=c,
            marker=m,
            lw=2.3,
            ls="--" if col == "random" else "-",
            ms=8,
            mec="white",
            mew=0.6,
        )
        for x, y in zip(d.k, vals, strict=True):
            ax.text(
                x,
                y + (2.6 if col != "random" else -3.2),
                f"{y:.1f}%",
                color=c,
                ha="center",
                va="center",
                weight="bold",
                size=9.8,
            )
    ax.set(
        ylim=(55, 102),
        xlim=(0.75, 3.25),
        yticks=np.arange(60, 101, 10),
        yticklabels=[f"{v}%" for v in range(60, 101, 10)],
        xticks=[1, 2, 3],
        xlabel="Designs advanced to retest",
    )
    ax.grid(axis="y", color=GRID)
    ax.legend(
        handles=[Line2D([], [], ls="--", marker="^", color=GRAY, label="Random selection")],
        loc="upper center",
        bbox_to_anchor=(0.5, 1.16),
        frameon=False,
    )
    subtitle(
        fig,
        0.035,
        0.044,
        "Each point in B averages 24 comparisons across three earlier rounds and eight settings. The target was crystalline PET powder in round 5.",
    )
    finish(fig, "01-retest")


def designs():
    w = read("paired_effects")
    order = sorted(w.child.unique())
    names = ["10_13", "12_1", "11_45", "14_88", "1026", "1153", "1159", "1219", "166"]
    # Use an exact lookup. Sorting alone can put uppercase and lowercase identifiers in different orders.
    lookup = {k: next(n for n in names if k.endswith(n + "_ICCG")) for k in order}
    order = sorted(
        order, key=lambda k: (-w.loc[(w.child == k) & (w.temp == 50), "opposite"].sum(), k)
    )
    fig = plt.figure(figsize=(11.4, 6.1))
    fig.text(
        0.036,
        0.922,
        "Effect of the four ICCG substitutions on each parent design",
        size=13,
        weight="bold",
    )
    subtitle(
        fig,
        0.036,
        0.857,
        "Arrows show the direction of change in mean activity. The left arrow represents film and the right arrow represents powder.",
    )
    colors = [SEA, "#E7A145", "#99547F"]
    for u, t in enumerate([50, 70]):
        ax = fig.add_axes([0.151 + 0.401 * u, 0.205, 0.377, 0.524])
        d = w[w.temp == t].copy()
        d["code"] = np.select(
            [
                (d.delta_F > 0) & (d.delta_C > 0),
                (d.delta_F > 0) & (d.delta_C < 0),
                (d.delta_F < 0) & (d.delta_C > 0),
            ],
            [0, 1, 2],
            default=-1,
        )
        z = d.pivot(index="child", columns="ph", values="code").loc[order]
        assert z.min().min() >= 0
        ax.imshow(z, aspect="auto", cmap=ListedColormap(colors), vmin=0, vmax=2)
        ax.set_xticks(range(4), [f"pH {h:.1f}" for h in z.columns])
        ax.set_yticks(range(9), [lookup[k] for k in order] if u == 0 else [""] * 9)
        ax.tick_params(axis="y", pad=8)
        ax.xaxis.tick_top()
        ax.set_xticks(np.arange(-0.5, 4, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, 9, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=1.8)
        ax.tick_params(which="minor", bottom=False, left=False, top=False)
        ax.text(0.5, 1.16, f"{t} °C", transform=ax.transAxes, ha="center", weight="bold", size=12)
        for a, key in enumerate(z.index):
            for b, h in enumerate(z.columns):
                code = z.iloc[a, b]
                flag = d[(d.child == key) & (d.ph == h)].opposite_separated.item()
                ax.text(
                    b,
                    a,
                    ("↑  ↑", "↑  ↓", "↓  ↑")[code] + ("  •" if flag else ""),
                    color=INK if code == 1 else "white",
                    va="center",
                    ha="center",
                    size=13,
                    weight="bold",
                )
    fig.legend(
        handles=[
            Patch(fc=col, label=label)
            for col, label in zip(
                colors,
                ["Both higher", "Film higher, powder lower", "Film lower, powder higher"],
                strict=True,
            )
        ],
        frameon=False,
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.526, 0.10),
    )
    subtitle(
        fig,
        0.036,
        0.052,
        "•   Reversal with nonoverlapping parent and child wells on both materials. Row labels abbreviate the published design IDs.",
    )
    finish(fig, "02-design-pairs")


def forms():
    q = read("conditions")
    fig = plt.figure(figsize=(11.4, 5.45))
    heading(fig, 0.034, 0.919, "A", "Gain in rank agreement")
    subtitle(fig, 0.034, 0.851, "Crystalline powder target, 18 enzymes per setting")
    ax = fig.add_axes([0.11, 0.25, 0.368, 0.51])
    cmap = LinearSegmentedColormap.from_list(
        "contrast", ["#E8F3F0", "#97D1C5", "#258C84", "#004F52"]
    )
    x = q.delta.to_numpy().reshape(5, 6)
    ax.imshow(x, cmap=cmap, aspect="auto", vmin=0, vmax=0.58)
    ax.set_xticks(range(6), ["C6", "NP7", "NP7.5", "H7.5", "B8", "G9"], fontsize=9.6)
    ax.set_yticks(range(5), [f"{t} °C" for t in sorted(set(q.temp))])
    ax.tick_params(pad=7)
    for (a, b), v in np.ndenumerate(x):
        ax.text(
            b,
            a,
            f"{v:.2f}",
            ha="center",
            va="center",
            color="white" if v > 0.33 else INK,
            weight="bold",
        )
    ax.set_xlabel("Buffer condition", labelpad=8)
    heading(fig, 0.542, 0.919, "B", "The powder leader depends on buffer")
    subtitle(fig, 0.542, 0.851, "At 30 °C, two enzymes cover all six observed maxima")
    ax = fig.add_axes([0.633, 0.25, 0.324, 0.51])
    d = read("panel").query("temp==30 and material=='C'")
    buffers = q.buffer.unique()
    for k, c, m in [("611", SEA, "s"), ("LCC ICCG", BLUE, "o"), ("503", GOLD, "^")]:
        v = d[d.enzyme == k].set_index("buffer").loc[buffers]
        ax.errorbar(
            np.arange(6),
            v.mg_L,
            yerr=v.sd,
            fmt=m,
            color=c,
            ms=8,
            capsize=3,
            lw=1.5,
            mec="white",
            mew=0.7,
            label=k,
        )
    ax.set(ylim=(0, 500), ylabel="Aromatic products (mg/L)", xticks=np.arange(6), xlim=(-0.4, 5.4))
    ax.set_xticklabels(buffers, fontsize=9.5)
    ax.tick_params(pad=6)
    ax.grid(axis="y", color=GRID)
    ax.legend(
        frameon=False,
        loc="upper center",
        ncol=3,
        handletextpad=0.05,
        columnspacing=0.65,
        bbox_to_anchor=(0.49, -0.12),
        fontsize=10,
    )
    subtitle(
        fig,
        0.034,
        0.045,
        "A subtracts film τ-b from amorphous powder τ-b. B shows measured means ± reported SD at 96 h. NP7.5 and H7.5 share a nominal pH.",
    )
    finish(fig, "03-forms")


def time_series():
    d = read("time_course")
    fig = plt.figure(figsize=(11.4, 5.25))
    for i, (key, buf) in enumerate([("503", "glycine, pH 9"), ("711", "phosphate, pH 7")]):
        heading(fig, 0.038 + i * 0.49, 0.92, "AB"[i], f"Enzyme {key} in {buf}")
        ax = fig.add_axes([0.096 + i * 0.49, 0.277, 0.36, 0.55])
        for mat, name, col, m in zip(
            "CAF",
            ["Crystalline powder", "Amorphous powder", "Amorphous film"],
            [SEA, BLUE, GOLD],
            ["s", "^", "o"],
            strict=True,
        ):
            v = d[(d.enzyme == key) & (d.material == mat)]
            ax.errorbar(
                v.hour,
                v.mg_L,
                yerr=v.sd,
                color=col,
                marker=m,
                lw=1.75,
                ms=5,
                mec="white",
                mew=0.6,
                label=name,
                capsize=2,
            )
        ax.set(xlabel="Elapsed time (h)", xticks=[0, 24, 48, 72, 96, 120, 144, 168], xlim=(-4, 173))
        ax.set_ylabel("Aromatic products (mg/L)")
        ax.grid(axis="y", color=GRID)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles, labels, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 0.062), frameon=False
    )
    subtitle(
        fig,
        0.038,
        0.035,
        "The two 30 °C time courses use different buffers and vertical scales. Points are triplicate means ± reported SD. Lines connect observations.",
    )
    finish(fig, "04-time-courses")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=Path("results/pet"))
    ap.add_argument("--out", type=Path, default=Path("runs/figures"))
    ap.add_argument("--preview", type=Path)
    args = ap.parse_args()
    SRC, OUT, PREVIEW = args.results, args.out, args.preview
    if PREVIEW:
        PREVIEW.mkdir(exist_ok=True, parents=True)
    retest()
    designs()
    forms()
    time_series()
