"""Within-study sensitivity checks for buffer identity and design selection."""

from itertools import combinations

import pandas as pd

from .inputs import save
from .ranking import cube, tau


def discovery_frames(a, meta):
    d = a[a.rnd.ne("RND5")].copy()
    d["complete"] = d.groupby(["rnd", "sample_id"]).seq_hash.transform("size").eq(32)
    d["later"] = d.seq_hash.isin(meta[meta.complete].seq_hash)
    rows = []
    for rnd, g in d.groupby("rnd"):
        cases = {
            "all complete": g[g.complete],
            "absent from complete R5": g[g.complete & ~g.later],
            "retested in complete R5": g[g.complete & g.later],
        }
        for label, sel in cases.items():
            for (temp, ph), v in sel.groupby(["temp", "ph"]):
                by = v.pivot_table(index="seq_hash", columns="material", values="activity")
                rows.append(
                    [
                        rnd,
                        label,
                        temp,
                        ph,
                        g.sample_id.nunique(),
                        v.sample_id.nunique(),
                        len(by),
                        tau(by.F, by.C),
                    ]
                )
    return pd.DataFrame(
        rows,
        columns=[
            "rnd",
            "subset",
            "temp",
            "ph",
            "assayed_designs",
            "included_designs",
            "sequences",
            "tau_FC",
        ],
    )


def buffers(panel):
    p = panel[panel.enzyme != "204"]
    ids, blocks = cube(p)
    rows = []
    for mat, values in blocks.items():
        for idx, t in enumerate([30, 40, 50, 60, 70]):
            x, y = values[6 * idx + 2 : 6 * idx + 4]
            rows.append(
                [
                    mat,
                    t,
                    tau(x, y),
                    int((x > y).sum()),
                    int((x == y).sum()),
                    int((x < y).sum()),
                    "|".join(ids[x == x.max()]),
                    "|".join(ids[y == y.max()]),
                ]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "material",
            "temp",
            "tau_b",
            "NP_higher",
            "equal",
            "HEPES_higher",
            "NP_leaders",
            "HEPES_leaders",
        ],
    )


def robust_panel(panel):
    """All candidate sets of size ≤3 at 30 °C. Include every tied optimum."""
    x = panel[(panel.temp == 30) & (panel.enzyme != "204") & (panel.material == "C")].pivot(
        index="buffer", columns="enzyme", values="mg_L"
    )
    rows = []
    rel = x.values / x.max(axis=1).values[:, None]
    for k in (1, 2, 3):
        for h in combinations(range(len(x.columns)), k):
            v = rel[:, h].max(axis=1)
            rows.append([k, "|".join(x.columns[list(h)]), v.mean(), v.min(), int((v == 1).sum())])
    return pd.DataFrame(
        rows, columns=["k", "enzymes", "mean_capture", "worst_capture", "cells_at_max"]
    ).sort_values(
        ["k", "worst_capture", "mean_capture", "enzymes"], ascending=[True, False, False, True]
    )


def run(out, panel, a, meta):
    save(discovery_frames(a, meta), out, "discovery_frames")
    save(buffers(panel), out, "buffers")
    save(robust_panel(panel), out, "buffer_coverage")
