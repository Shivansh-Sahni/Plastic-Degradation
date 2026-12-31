"""Paper figures for screening, simulation, and biochemical validation."""

import argparse
from pathlib import Path

import pandas as pd
import pet_figures as style
from pet_figures import BLUE, GOLD, GRAY, GRID, INK, SEA, finish, heading, plt, subtitle


def data(name):
    return pd.read_csv(SRC / (name + ".csv"))


def axis(fig, rect):
    ax = fig.add_axes(rect)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.spines["left"].set_visible(False)
    return ax


def title(fig, headline, note):
    fig.text(0.038, 0.938, headline, fontsize=19, weight="bold")
    subtitle(fig, 0.04, 0.896, note)


def search():
    fig = plt.figure(figsize=(11.8, 7.5))
    title(
        fig,
        "Can three measurements preserve a powder ranking?",
        "Panels were selected on 191 early designs. The later test compares 58 other designs within their original rounds.",
    )
    heading(fig, 0.04, 0.82, "A", "Earlier screen vs. later powder rank")
    subtitle(fig, 0.04, 0.78, "Circles show each round. Diamonds show their equal-weight mean.")
    a = axis(fig, [0.167, 0.48, 0.315, 0.25])
    d = data("screen_retest").query("advance == 1")
    for i, (scope, k, name) in enumerate(
        [
            ("all", 1, "1 selected"),
            ("all", 2, "2 selected"),
            ("all", 3, "3 selected"),
            ("full_powder", 8, "8 powder"),
            ("full_film", 8, "8 film"),
        ]
    ):
        x = d[(d.fit == scope) & (d.budget == k)].rank_composite_r.to_numpy()
        c = SEA if i < 3 else (BLUE if i == 3 else GOLD)
        a.plot([min(x), max(x)], [i] * 2, lw=1.6, c=c, alpha=0.56)
        a.scatter(x, [i] * 3, s=43, edgecolor=c, facecolor="white", linewidth=1.5)
        a.scatter(x.mean(), i, c=c, s=70, marker="D", edgecolor="white", linewidth=0.7, zorder=4)
        a.text(1.015, i, f"{x.mean():.3f}", va="center", fontsize=10, weight="bold", color=c)
        a.text(-0.04, i, name, transform=a.get_yaxis_transform(), ha="right", va="center")
    a.set(
        xlim=(0.15, 1.01),
        ylim=(4.5, -0.5),
        yticks=[],
        xticks=[0.2, 0.4, 0.6, 0.8, 1.0],
        xlabel="Correlation of rank averages",
    )
    heading(fig, 0.562, 0.82, "B", "Difference from full screens")
    subtitle(fig, 0.562, 0.78, "Parent weights vary together across the three rounds.")
    b = axis(fig, [0.68, 0.48, 0.279, 0.25])
    u = data("screen_uncertainty")
    b.axvline(0, color=INK, lw=1)
    for i, r in u.iterrows():
        c = BLUE if r.comparator == "full_powder" else GOLD
        b.plot([r.weight_q025, r.weight_q975], [i, i], c=c, lw=2.6, solid_capstyle="round")
        b.scatter(r.difference, i, s=76, c=c, edgecolors="white", zorder=3)
        b.text(
            -0.04,
            i,
            ("8 powder" if i % 2 == 0 else "8 film"),
            ha="right",
            va="center",
            transform=b.get_yaxis_transform(),
        )
        b.text(r.difference, i - 0.24, f"{r.difference:+.3f}", ha="center", color=c, size=9.5)
    b.set(
        xlim=(-0.12, 0.74),
        ylim=(3.55, -0.63),
        xticks=[0, 0.2, 0.4, 0.6],
        yticks=[],
        xlabel="Three selected minus comparator",
    )
    for j, x in [(0, "All"), (2, "R3–4")]:
        b.text(
            -0.43,
            j + 0.5,
            x,
            ha="left",
            va="center",
            rotation=90,
            weight="bold",
            transform=b.get_yaxis_transform(),
            color=GRAY,
            size=9,
        )
    heading(fig, 0.04, 0.334, "C", "Prediction error on five other powder settings")
    subtitle(
        fig,
        0.04,
        0.298,
        "Each simulation predicts a later profile from earlier readings. Smaller mean absolute errors indicate closer agreement.",
    )
    c = axis(fig, [0.20, 0.105, 0.744, 0.16])
    sim = data("simulation_evaluation").query("scope=='five_other'").groupby("model").mae.mean()
    views = [
        ("selected", "3 selected", SEA),
        ("matched_film", "3 matched film", GOLD),
        ("full_powder", "8 powder", BLUE),
        ("full_film", "8 film", GOLD),
        ("unconditional", "No screen", GRAY),
    ]
    for i, (m, name, color) in enumerate(views):
        c.barh(i, sim[m], height=0.56, color=color)
        c.text(sim[m] + 0.004, i, f"{sim[m]:.3f}", color=color, va="center", weight="bold", size=10)
    c.set(
        xlim=(0, 0.28),
        ylim=(4.6, -0.6),
        yticks=range(5),
        yticklabels=[v[1] for v in views],
        xlabel="Mean absolute error in fractional rank",
    )
    finish(fig, "05-screen-search")


def chemical():
    fig = plt.figure(figsize=(11.8, 6.2))
    title(
        fig,
        "How much does similarity matter?",
        "Each prediction uses a held-out protein. Scores below zero indicate more squared error than the observed-set mean.",
    )
    heading(fig, 0.04, 0.80, "A", "Powder signal in 81 designs")
    subtitle(fig, 0.04, 0.75, "Mean R² across eight conditions, on a log(1 + activity) scale")
    d = data("design_summary").set_index(["split", "model"])
    a = axis(fig, [0.212, 0.26, 0.311, 0.422])
    methods = [
        ("film_sequence", "Film + sequence"),
        ("sequence_all", "Sequence panel"),
        ("chemistry", "Composition + pI¹"),
        ("film", "Film only"),
        ("language_score", "ESM score"),
        ("mutation_count", "Change count"),
        ("mean", "Training mean"),
    ]
    a.axvline(0, color=INK, lw=1)
    for i, (m, _) in enumerate(methods):
        x = [d.loc[s, m].r2 for s in ("parent", "parent_plus_identity")]
        a.plot(x, [i, i], c=GRID, lw=2.7)
        a.scatter(x[0], i, s=80, marker="o", c=SEA, zorder=3)
        a.scatter(x[1], i, s=62, marker="s", c=GOLD, zorder=3)
    a.set(
        xlim=(-0.65, 0.67),
        ylim=(6.6, -0.6),
        yticks=range(7),
        yticklabels=[m[1] for m in methods],
        xticks=[-0.6, -0.3, 0, 0.3, 0.6],
        xlabel="Mean held-out R²",
    )
    heading(fig, 0.569, 0.80, "B", "Film breadth in 50 enzymes")
    subtitle(fig, 0.569, 0.75, "One of seven published groups withheld per fold")
    b = axis(fig, [0.708, 0.26, 0.23, 0.422])
    g = data("film_breadth").query("test_group=='all'").set_index("model")
    m2 = [
        ("surface", "Surface"),
        ("combined", "Combined"),
        ("local", "Local geometry"),
        ("mean", "Training mean"),
        ("length", "Length"),
        ("chemistry", "Chemistry"),
    ]
    b.axvline(0, color=INK, lw=1)
    for i, (m, _) in enumerate(m2):
        x = g.loc[m].r2
        b.plot([0, x], [i, i], lw=2.8, c=GRID)
        b.scatter(x, i, s=68, c=BLUE, zorder=3)
        b.text(x + 0.02, i, f"{x:.3f}", color=BLUE, va="center", size=9.5)
    b.set(
        xlim=(-0.4, 0.17),
        ylim=(5.55, -0.55),
        yticks=range(6),
        yticklabels=[m[1] for m in m2],
        xticks=[-0.4, -0.3, -0.2, -0.1, 0, 0.1],
        xlabel="Pooled held-out R²",
    )
    for x, m, c, text in [
        (0.06, "o", SEA, "Hold out parent"),
        (0.286, "s", GOLD, "Also exclude ≥90% identity"),
        (0.67, "o", BLUE, "Hold out published group"),
    ]:
        a.scatter(x, 0.119, transform=fig.transFigure, s=60, marker=m, c=c, clip_on=False)
        fig.text(x + 0.014, 0.111, text, color=c, size=10, weight="bold")
    subtitle(
        fig,
        0.042,
        0.04,
        "¹ Chemical features include composition, isoelectric point, hydropathy, length, and a motif count. Identity filtering also reduces training size.",
    )
    finish(fig, "06-relatedness")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/figures"))
    parser.add_argument("--preview", type=Path)
    args = parser.parse_args()
    SRC = Path("results/discovery")
    style.OUT, style.PREVIEW = args.out, args.preview
    if args.preview:
        args.preview.mkdir(exist_ok=True, parents=True)
    search()
    chemical()
