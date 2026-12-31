"""Within-background effects in already measured, generated PET hydrolases."""

import numpy as np
import pandas as pd

from .designs import SETTINGS
from .inputs import require, save
from .ranking import SEED


def pair_table(src, meta, a):
    d = pd.read_excel(src / "norton_baker.xlsx", "designs")
    d = d[d.rnd.eq("RND5")].set_index("sample_id")
    w = (
        a[a.rnd.eq("RND5")]
        .pivot(
            index="sample_id", columns=["temp", "ph", "material", "replicate"], values="activity"
        )
        .sort_index(axis=1)
    )
    rows = []
    for v in meta[meta.initial_iccg_addition.eq(1)].itertuples():
        parent = d.loc[v.sample_id, "parent_sample_id"]
        diff = [
            i
            for i, (x, y) in enumerate(
                zip(d.loc[parent, "aa"], d.loc[v.sample_id, "aa"], strict=True), 1
            )
            if x != y
        ]
        require(diff == [92, 204, 209, 253], "Check four-site comparison")
        for t, h in SETTINGS:
            for mat in "FC":
                p = w.loc[parent, (t, h, mat)].to_numpy(dtype=float)
                c = w.loc[v.sample_id, (t, h, mat)].to_numpy(dtype=float)
                if not np.isfinite(np.r_[p, c]).all():
                    continue
                direction = 1 if c.min() > p.max() else -1 if p.min() > c.max() else 0
                rows.append(
                    [
                        parent,
                        v.sample_id,
                        t,
                        h,
                        mat,
                        *p,
                        *c,
                        p.mean(),
                        c.mean(),
                        c.mean() - p.mean(),
                        direction,
                    ]
                )
    results = pd.DataFrame(
        rows,
        columns=[
            "parent",
            "child",
            "temp",
            "ph",
            "material",
            "p1",
            "p2",
            "c1",
            "c2",
            "parent_mean",
            "child_mean",
            "delta",
            "separated",
        ],
    )
    require(len(results) == 144 and results.child.nunique() == 9, "Unexpected matching")
    return results


def run(src, out, meta, a):
    rows = pair_table(src, meta, a)
    w = rows.pivot(
        index=["parent", "child", "temp", "ph"], columns="material", values=["delta", "separated"]
    )
    w.columns = ["_".join(k) for k in w.columns]
    w = w.reset_index()
    w["opposite"] = w.delta_C * w.delta_F < 0
    w["opposite_separated"] = w.separated_C * w.separated_F < 0
    w["film_up_powder_down"] = (w.delta_C < 0) & (w.delta_F > 0)
    summary = []
    rng = np.random.default_rng(SEED + 9)
    draws = rng.integers(0, 9, size=(20000, 9))
    for t, g in w.groupby("temp"):
        b = g.groupby("child").opposite.mean().to_numpy()
        frac = b[draws].mean(axis=1)
        summary.append(
            [
                t,
                len(b),
                len(g),
                (g.delta_F > 0).sum(),
                (g.delta_C > 0).sum(),
                g.opposite.sum(),
                g.film_up_powder_down.sum(),
                g.opposite_separated.sum(),
                (b > 0).sum(),
                g.opposite.mean(),
                *np.quantile(frac, [0.025, 0.975]),
            ]
        )
    save(rows, out, "matched_design_pairs")
    save(w, out, "paired_effects")
    save(
        pd.DataFrame(
            summary,
            columns=[
                "temp",
                "pairs",
                "comparisons",
                "film_up",
                "powder_up",
                "opposite",
                "film_up_powder_down",
                "opposite_separated",
                "any_opposite_pairs",
                "opposite_rate",
                "p025",
                "p975",
            ],
        ),
        out,
        "paired_summary",
    )
    # Reproducible contrasts for future testing, not inferred winners.
    cases = (
        w.groupby(["parent", "child", "temp"])
        .agg(
            film_wins=("delta_F", lambda x: (x > 0).sum()),
            powder_wins=("delta_C", lambda x: (x > 0).sum()),
            opposite=("opposite", "sum"),
            separated_reversals=("opposite_separated", "sum"),
            min_film_delta=("delta_F", "min"),
            min_powder_delta=("delta_C", "min"),
        )
        .reset_index()
    )
    save(cases, out, "design_cases")
