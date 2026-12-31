"""How much repeated-batch performance does advancing k proteins retain?"""

import numpy as np
import pandas as pd

from .inputs import require, save
from .ranking import choice, tau


def screen_utility(prior, final):
    """Pool no activity units across assays or batches."""
    results = []
    for batch, g in prior.groupby("rnd"):
        for (temp, ph), cells in g.groupby(["temp", "ph"]):
            x = cells.pivot_table(index="seq_hash", columns="material", values="activity")
            y = (
                final[(final.temp == temp) & (final.ph == ph)]
                .pivot_table(index="seq_hash", columns="material", values="activity")
                .loc[x.index]
            )
            for k in [1, 2, 3]:
                for target in ["F", "C"]:
                    z = y[target].values
                    require(z.max() > 0 and len(x) >= k, "No choice available")
                    results.append(
                        {
                            "rnd": batch,
                            "temp": temp,
                            "ph": ph,
                            "n": len(z),
                            "target": target,
                            "k": k,
                            "matched": choice(x[target].values, z, k) / z.max(),
                            "switched": choice(x["F" if target == "C" else "C"].values, z, k)
                            / z.max(),
                            "random": choice(np.zeros(len(z)), z, k) / z.max(),
                        }
                    )
    return pd.DataFrame(results)


def utility_summary(data):
    rows = []
    for label, df in [("all", data), ("large round", data[data.n >= 20])]:
        for (target, k), g in df.groupby(["target", "k"]):
            diff = g.matched - g.switched
            rows.append(
                [
                    label,
                    target,
                    k,
                    len(g),
                    g.matched.mean(),
                    g.switched.mean(),
                    g.random.mean(),
                    diff.mean(),
                    int((diff > 1e-9).sum()),
                    int((abs(diff) <= 1e-9).sum()),
                    int((diff < -1e-9).sum()),
                ]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "scope",
            "target",
            "k",
            "cells",
            "matched",
            "switched",
            "random",
            "delta",
            "wins",
            "ties",
            "losses",
        ],
    )


def paired_rank_shift(prior, final):
    """Material-dependent rank shift for each design, measured twice with different preparations."""
    out = []
    for scope, sub in [("all", prior), *list(prior.groupby("rnd"))]:
        for (t, h), g in sub.groupby(["temp", "ph"]):
            q = g.pivot_table(index="seq_hash", columns="material", values="activity")
            r = (
                final[(final.temp == t) & (final.ph == h)]
                .pivot_table(index="seq_hash", columns="material", values="activity")
                .loc[q.index]
            )
            delta1 = (q.C.rank() - q.F.rank()).values
            delta2 = (r.C.rank() - r.F.rank()).values
            stable = delta1 * delta2 > 0
            resolved = (delta1 != 0) & (delta2 != 0)
            out.append(
                [scope, t, h, len(q), tau(delta1, delta2), int(stable.sum()), int(resolved.sum())]
            )
    return pd.DataFrame(
        out, columns=["scope", "temp", "ph", "n", "shift_tau", "same_direction", "nonzero_both"]
    )


def run(prior, final, out):
    utility = screen_utility(prior, final)
    save(influence(prior, final), out, "retest_influence")
    save(utility, out, "retest_choices")
    summaries = [utility_summary(utility)]
    # Recompute after choosing a single earlier and later well in every possible combination.
    # Keep the original 58-design cohort fixed.
    for i in (1, 2):
        for j in (1, 2):
            rows = screen_utility(prior[prior.replicate == i], final[final.replicate == j])
            summary = utility_summary(rows)
            summary["scope"] = summary.scope + f" early {i} late {j}"
            summaries.append(summary)
    save(pd.concat(summaries, ignore_index=True), out, "retest_summary")
    save(paired_rank_shift(prior, final), out, "retest_shift")


def influence(prior, final):
    """Re-run the within-round top choice, omitting a sequence or discovery batch."""
    rows = []
    for batch, g in prior.groupby("rnd"):
        for (temp, ph), cells in g.groupby(["temp", "ph"]):
            x = cells.pivot_table(index="seq_hash", columns="material", values="activity")
            target = (
                final[(final.temp == temp) & (final.ph == ph) & (final.material == "C")]
                .groupby("seq_hash")
                .activity.mean()
                .loc[x.index]
            )
            for omit in ["none", *x.index]:
                sel = x.index != omit
                z = target[sel].values
                rows.append(
                    [
                        batch,
                        temp,
                        ph,
                        omit,
                        (choice(x.C[sel].values, z, 1) - choice(x.F[sel].values, z, 1)) / z.max(),
                    ]
                )
    frame = pd.DataFrame(rows, columns=["rnd", "temp", "ph", "omit", "gap"])
    base = frame[frame.omit == "none"]
    out = []
    for rnd in sorted(base.rnd.unique()):
        out.append(["omit batch", rnd, base.loc[base.rnd != rnd, "gap"].mean()])
    for key, g in frame[frame.omit != "none"].groupby("omit"):
        rest = base[base.rnd != g.rnd.iloc[0]]
        out.append(["omit sequence", key, (g.gap.sum() + rest.gap.sum()) / len(base)])
    return pd.DataFrame(out, columns=["type", "omitted", "delta"])
