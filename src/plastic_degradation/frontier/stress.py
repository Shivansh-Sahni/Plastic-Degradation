"""Sensitivity to read reuse, nonzero margins, missing wells and other scaffolds."""

import numpy as np
import pandas as pd

from ..discovery import screens
from ..pet.designs import SETTINGS
from ..pet.inputs import digest, require, save
from .cohort import PAIRS, differences
from .paths import MATS, certificate, choose, gap, intervals, opposed

MARGINS = (0.0, 0.01, 0.05, 0.10, 0.20)


def tolerance(a, b, frac):
    """Sensitivity parameter, not an empirical estimate of measurement error."""
    g = gap(a, b)
    delta = frac * g.mean(axis=1)
    return delta if ((g[:, 1] - g[:, 0] - 2 * delta).round(12) > 0).all() else None


def material_reads(routes, grids):
    """Account for shared cells across all eligible simultaneous path questions."""
    pooled = []
    sensitivity = []
    for (scope, view, t), frame in routes.groupby(["scope", "view", "temp"]):
        r = frame[frame.opposed_endpoints]
        endpoints = set()
        requested = set()
        paid = set()
        scores = {v: [] for v in MARGINS}
        for u in r.itertuples():
            h = u.ph
            left = (u.start, "P", t, h)
            right = (u.finish, "J", t, h)
            middle = (u.start, "J", t, h) if u.first == "joint" else (u.finish, "P", t, h)
            endpoints.update((key, k) for key in (left, right) for k in MATS)
            requested.update((middle, k) for k in MATS)
            paid.add((middle, u.first_material))
            if not u.relative_gap:
                paid.update((middle, k) for k in MATS)
            a, b, m = (intervals(grids[z[0]][z[1:]], view) for z in (left, right, middle))
            k = choose(a, b)
            for frac in MARGINS:
                margin = tolerance(a, b, frac)
                if margin is not None:
                    f, c, full = certificate(a, b, m, margin)
                    scores[frac].append((f, c, (f, c)[k], full))
        require(paid <= requested, "Read accounting error")
        pooled.append(
            {
                "scope": scope,
                "temp": t,
                "view": view,
                "routes": len(r),
                "standalone_full": 2 * len(r),
                "standalone_policy": 2 * len(r) - r.relative_gap.sum(),
                "distinct_endpoint_cells": len(endpoints),
                "distinct_middle_cells": len(requested),
                "shared_with_endpoints": len(requested & endpoints),
                "pooled_extra_full": len(requested - endpoints),
                "pooled_extra_policy": len(paid - endpoints),
            }
        )
        for frac, rows in scores.items():
            f, c, p, both = np.array(rows, dtype=int).reshape(-1, 4).sum(axis=0)
            if frac == 0:
                require(
                    p == r.relative_gap.sum() and both == r.both_materials.sum(),
                    "Zero-margin mismatch",
                )
            sensitivity.append(
                {
                    "scope": scope,
                    "temp": t,
                    "view": view,
                    "margin_fraction": frac,
                    "opposed": len(r),
                    "eligible": len(rows),
                    "film": f,
                    "powder": c,
                    "relative_gap": p,
                    "full": both,
                }
            )
    return pd.DataFrame(pooled), pd.DataFrame(sensitivity)


def source_pairs(d, assay):
    """All R5 initial additions. Use the precise named comparator retested in R5."""
    rows = []
    w = assay.pivot(
        index="sample_id",
        columns=["temperature", "ph", "substrate", "replicate"],
        values="activity",
    )
    named = {pair: f"PF{k:02d}" for k, pair in enumerate(PAIRS, 1)}
    d = d.set_index("sample_id")
    for child, row in d[d.initial_iccg_addition.eq(1)].sort_index().iterrows():
        parent = row.parent_sample_id
        p = d.at[parent, "aa"]
        j = d.at[child, "aa"]
        diff = differences(p, j)
        require(
            len(diff) in (2, 4) and row.original_scaffold == d.at[parent, "original_scaffold"],
            "Pair mismatch",
        )
        for t, h in SETTINGS:
            points = np.array(
                [
                    [[w.at[id, (t, h, m, r)] for r in [1, 2]] for m in ["aFilm", "cryPow"]]
                    for id in (parent, child)
                ]
            )
            n = np.isfinite(points).sum()
            label = named.get((parent, child), "additional")
            record = {
                "scaffold": str(row.original_scaffold),
                "background": label,
                "parent": parent,
                "joint": child,
                "changed_sites": len(diff),
                "temp": t,
                "ph": h,
                "wells": n,
                "complete": n == 8,
            }
            if n == 8:
                a, b = [intervals(x, "mean") for x in points]
                x, y = [intervals(v, "envelope") for v in points]
                record.update(
                    film_change=b[0, 0] - a[0, 0],
                    powder_change=b[1, 0] - a[1, 0],
                    opposite=opposed(a, b),
                    separated=opposed(x, y),
                )
                for frac in MARGINS:
                    record[f"mean_gap_over_{round(frac * 100)}pct_each_side"] = (
                        opposed(a, b) and tolerance(a, b, frac) is not None
                    )
            rows.append(record)
    require(len(rows) == 128, "R5 additions changed")
    return pd.DataFrame(rows)


def cross_screen(d, assay):
    """Locked prior three-cell screen, same-round reciprocal replicate split."""
    labels = d[["original_scaffold", "sample_id", "aa"]].copy()
    labels["seq_hash"] = labels.aa.map(digest)
    labels["scaffold"] = labels.original_scaffold.astype(str)
    eligible = assay.groupby("sample_id").size()
    z = assay[assay.sample_id.isin(eligible[eligible.eq(32)].index)].merge(
        labels, on="sample_id", validate="m:1"
    )
    z = z.rename(columns={"temperature": "temp", "substrate": "material"})
    z.material = z.material.map({"aFilm": "F", "cryPow": "C"})
    rows = []
    for name, n in [("611", 13), ("IsPETase", 7)]:
        frame = z[z.scaffold.eq(name)]
        require(frame.seq_hash.nunique() == n, "Unexpected number of complete distinct assays")
        # Average the duplicate 611 reference records within replicate, then rank.
        ranks = [screens.ranks(frame, i)[1] for i in (1, 2)]
        require(all(m.shape == (n, 16) for m in ranks), "Unexpected profile")
        fixed = [screens.CELLS.index(("C", t, h)) for t, h in [(50, 5.5), (70, 4.5), (70, 7.5)]]
        panels = {
            "prior_powder_3": fixed,
            "matched_film_3": [i + 8 for i in fixed],
            "all_powder": list(range(8)),
            "all_film": list(range(8, 16)),
        }
        for k, idx in panels.items():
            values = [
                screens.correlation(
                    ranks[i][:, idx].mean(axis=1, keepdims=True), ranks[1 - i][:, :8].mean(axis=1)
                )[0]
                for i in range(2)
            ]
            rows.append(
                {
                    "scaffold": name,
                    "distinct": n,
                    "sample_ids": frame.sample_id.nunique(),
                    "panel": k,
                    "first_to_second": values[0],
                    "second_to_first": values[1],
                    "mean": np.mean(values),
                }
            )
    return pd.DataFrame(rows)


def run(src, out, routes, grids):
    file = src / "norton_baker.xlsx"
    d = pd.read_excel(file, "designs").query('rnd=="RND5"')
    a = pd.read_excel(file, "activity").query('rnd=="RND5"')
    a = a[a.sample_id.isin(d.sample_id)]
    pooled, margin = material_reads(routes, grids)
    save(pooled, out, "shared_reads")
    save(margin, out, "margin_sensitivity")
    save(source_pairs(d, a), out, "additional_pairs")
    save(cross_screen(d, a), out, "other_screens")
