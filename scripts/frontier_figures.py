"""Paper graphics for the ranking bound, missing PET intermediates and validation checks."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pet_figures as style
from discovery_figures import axis, title
from pet_figures import BLUE, GOLD, GRAY, GRID, INK, PALE, SEA, finish, heading, plt, subtitle


def data(name):
    return pd.read_csv(Path("results/frontier") / (name + ".csv"))


def ceilings():
    fig = plt.figure(figsize=(12, 7.6))
    title(
        fig,
        "How many comparisons can one ranking explain?",
        "Each comparison asks which of two measured proteins had higher activity at one setting. All settings receive one vote per untied pair.",
    )
    d = data("rank_ceiling")
    factors = data("context_factors")
    visible = [
        "none",
        "medium",
        "material",
        "temperature",
        "temperature+material",
        "temperature+medium+material",
    ]
    for left, (panel, header, description, medium) in zip(
        [0.038, 0.531],
        [
            ("TfCut2", "A", "81 TfCut2 designs  /  16 settings", "pH"),
            ("Erickson", "B", "18 reference enzymes  /  90 settings", "Buffer"),
        ],
        strict=True,
    ):
        heading(fig, left, 0.819, header, description)
        z = d[(d.panel == panel) & (d.view == "mean")].set_index("context")
        n = z.loc["none", "votes"]
        failures = z.loc["none", "unavoidable"]
        subtitle(fig, left, 0.778, f"One order misses at least {failures:,} of {n:,} comparisons.")
        a = axis(fig, [left + 0.119, 0.466, 0.306, 0.272])
        for i, (k, label) in enumerate(
            zip(
                visible,
                ["One order", medium, "PET form", "Temperature", "Temp. + form", "All three"],
                strict=True,
            )
        ):
            v = 100 * z.loc[k, "agreement"]
            c = INK if i == 0 else GRAY if i == 5 else SEA
            a.barh(i, v - 70, left=70, height=0.55, color=PALE if i != 0 else GRID)
            a.plot([70, v], [i, i], c=c, lw=2)
            a.scatter(v, i, s=51, color=c, zorder=4, edgecolor="white", linewidth=0.7)
            a.text(
                -0.044,
                i,
                label,
                ha="right",
                va="center",
                transform=a.get_yaxis_transform(),
                fontsize=10,
            )
            a.text(v + 1.1, i, f"{v:.1f}", va="center", color=c, fontsize=10.5, weight="bold")
        a.set(
            xlim=(70, 106),
            xticks=[70, 80, 90, 100],
            ylim=(5.6, -0.65),
            yticks=[],
            xlabel="Maximum agreement (%)",
        )
    heading(fig, 0.038, 0.322, "C", "Share of conflicts resolved by each factor")
    subtitle(fig, 0.038, 0.281, "Average over all six orders of revealing the factors.")
    for j, (c, lbl) in enumerate(
        [(SEA, "Temperature"), (BLUE, "PET form"), (GOLD, "pH or buffer")]
    ):
        fig.text(0.038 + 0.15 * j, 0.232, lbl, color=c, fontsize=10, weight="bold")
    a = fig.add_axes([0.137, 0.081, 0.314, 0.117])
    for y, p in enumerate(["TfCut2", "Erickson"]):
        left = 0
        for key, c in zip(["temperature", "material", "medium"], [SEA, BLUE, GOLD], strict=True):
            val = (
                100
                * factors.query('panel==@p and view=="mean" and factor==@key')
                .iloc[0]
                .share_of_recoverable
            )
            a.barh(y, val, left=left, height=0.66, color=c, edgecolor="white")
            a.text(
                left + val / 2,
                y,
                f"{val:.0f}%",
                ha="center",
                va="center",
                color="white",
                weight="bold",
            )
            left += val
        a.text(-3, y, "Designs" if y == 0 else "Reference", ha="right", va="center", fontsize=10)
    a.set(xlim=(0, 100), ylim=(1.5, -0.5), xticks=[], yticks=[])
    heading(fig, 0.531, 0.322, "D", "Transfer to the other replicate")
    subtitle(fig, 0.531, 0.281, "Rank averages on one well predict the other, both ways.")
    z = data("replicate_transfer").query('panel=="TfCut2"').groupby("context").agreement.mean()
    b = axis(fig, [0.65, 0.105, 0.31, 0.144])
    for i, (k, lbl) in enumerate(
        zip(
            ["none", "material", "temperature", visible[-1]],
            ["One order", "PET form", "Temperature", "All three"],
            strict=True,
        )
    ):
        v = z[k] * 100
        b.text(
            -0.04, i, lbl, ha="right", va="center", transform=b.get_yaxis_transform(), fontsize=10
        )
        b.plot([70, v], [i, i], color=BLUE, lw=2)
        b.scatter(v, i, c=BLUE, s=37, zorder=4)
        b.text(v + 0.55, i, f"{v:.1f}", va="center", color=BLUE, fontsize=10, weight="bold")
    b.set(
        xlim=(70, 85),
        xticks=[70, 75, 80, 85],
        ylim=(3.5, -0.5),
        yticks=[],
        xlabel="Agreement on held-out wells (%)",
    )
    finish(fig, "07-rank-ceilings")


def missing():
    fig = plt.figure(figsize=(12, 7.8))
    title(
        fig,
        "Two unmeasured intermediates can tell different stories",
        "PF02 at 50 °C and pH 5.5. P and J are measured. The two intermediate placements below are algebraic examples with zero interaction.",
    )
    d = (
        data("endpoint_gaps")
        .query('background=="PF02" and temp==50 and ph==5.5 and view=="mean"')
        .iloc[0]
    )
    p = np.array([d.F_low, d.C_high])
    j = np.array([d.F_high, d.C_low])
    for i, (label, note, arms) in enumerate(
        [
            (
                "Both paths reverse on both steps",
                "The intermediates coincide at the midpoint.",
                [(p + j) / 2],
            ),
            (
                "Neither path has a reversing step",
                "Each step changes only one material.",
                [np.minimum(p, j), np.maximum(p, j)],
            ),
        ]
    ):
        x = 0.038 + i * 0.496
        heading(fig, x, 0.822, "AB"[i], label)
        subtitle(fig, x, 0.781, note)
        a = fig.add_axes([x + 0.07, 0.489, 0.365, 0.245])
        a.grid(color=GRID)
        for m in arms:
            points = np.vstack([p, m, j])
            a.plot(points[:, 0], points[:, 1], lw=2.2, ls="--", color=GOLD)
            a.scatter(*m, s=86, marker="D", edgecolor=GOLD, facecolor="white", lw=2, zorder=3)
            name = "Both unknowns" if i == 0 else ("CC" if m[0] == p[0] else "IG")
            a.annotate(
                name,
                m,
                xytext=(10, 10 if not i else 9),
                textcoords="offset points",
                color=GOLD,
                weight="bold",
                va="center",
            )
        for name, pt in [("P", p), ("J", j)]:
            a.scatter(*pt, s=94, color=SEA, edgecolor="white", zorder=4)
            a.annotate(
                name,
                pt,
                xytext=(-12, 9),
                va="center",
                ha="center",
                textcoords="offset points",
                color=SEA,
                weight="bold",
            )
        a.set(
            xlim=(20, 124),
            ylim=(68, 84),
            xlabel="Film (mM product per mg enzyme)",
            ylabel="Powder (mM per mg)",
            xticks=[30, 50, 70, 90, 110],
            yticks=[70, 75, 80],
        )
    heading(fig, 0.038, 0.346, "C", "Can one intermediate reading suffice?")
    subtitle(fig, 0.038, 0.306, "A separate test uses fully measured background changes.")
    x = data("read_cost").query('source=="designed_50" and view=="mean"').iloc[0]
    a = axis(fig, [0.167, 0.099, 0.297, 0.174])
    for i, (k, tag, c) in enumerate(
        [
            ("powder", "Powder first", BLUE),
            ("film", "Film first", BLUE),
            ("relative_gap", "Wider gap first", SEA),
            ("full", "Both materials", INK),
        ]
    ):
        y = int(x[k])
        a.barh(i, y, height=0.57, color=c)
        a.text(-4, i, tag, va="center", ha="right", fontsize=10)
        a.text(y + 3, i, str(y), color=c, va="center", weight="bold")
    a.set(
        xlim=(0, 160),
        ylim=(3.5, -0.5),
        xticks=[0, 40, 80, 120, 160],
        yticks=[],
        xlabel="Reversals certified among 160 eligible paths",
    )
    heading(fig, 0.534, 0.346, "D", "Counting shared measurements")
    subtitle(fig, 0.534, 0.306, "An endpoint on one path can be a middle on another.")
    q = data("common_gaps").query('source=="designed_50" and view=="mean"').iloc[0]
    for i, (n, tag) in enumerate(
        [
            (q.distinct_middles, "distinct intermediate settings"),
            (q.in_endpoints, "already known from eligible endpoints"),
            (q.unseen, "still need at least one reading"),
            (q.both_reads - q.policy_reads, "reading saved after accounting for reuse"),
        ]
    ):
        y = 0.251 - i * 0.051
        fig.text(
            0.591,
            y,
            str(int(n)),
            color=SEA if i == 3 else INK,
            size=15,
            weight="bold",
            ha="right",
            va="center",
        )
        fig.text(0.61, y, tag, fontsize=10.5, va="center")
    subtitle(fig, 0.534, 0.037, "Counts are hypothetical readouts, with no time or cost data.")
    finish(fig, "08-missing-intermediates")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/figures"))
    parser.add_argument("--preview", type=Path)
    args = parser.parse_args()
    style.OUT, style.PREVIEW = args.out, args.preview
    if args.preview:
        args.preview.mkdir(exist_ok=True, parents=True)
    ceilings()
    missing()
