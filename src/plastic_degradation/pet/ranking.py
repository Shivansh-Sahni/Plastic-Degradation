"""Tie-aware comparisons. Each enzyme is one block across every condition."""

from math import comb

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, rankdata

from .inputs import BUFFERS, TEMPS, require, save

SEED = 20261230
PAIRS = ("FC", "AC", "FA")
GRID = pd.MultiIndex.from_product([TEMPS, BUFFERS], names=["temp", "buffer"])


def tau(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if min(np.unique(x[ok]).size, np.unique(y[ok]).size) < 2:
        return np.nan
    return float(kendalltau(x[ok], y[ok]).statistic)


def cube(df, value="mg_L"):
    w = df.pivot(index="enzyme", columns=["material", "temp", "buffer"], values=value)
    blocks = {k: w[k].reindex(columns=GRID).values.T for k in ("F", "A", "C")}
    require(all(np.isfinite(x).all() for x in blocks.values()), "Incomplete triad")
    return w.index.to_numpy(), blocks


def choice(proxy, target, k):
    """Expected best target value if the top k are advanced. Break boundary ties uniformly."""
    cutoff = np.sort(proxy)[-k]
    must = target[proxy > cutoff]
    tied = np.sort(target[proxy == cutoff])
    n = k - len(must)
    best = must.max(initial=0.0)
    return sum(max(v, best) * comb(i, n - 1) for i, v in enumerate(tied) if i >= n - 1) / comb(
        len(tied), n
    )


def condition_table(ids, x):
    rows = []
    for j, (temp, b) in enumerate(GRID):
        v = {k: m[j] for k, m in x.items()}
        top = v["C"].max()
        row = {"temp": temp, "buffer": b, "n": len(ids)}
        for a, d in PAIRS:
            row["tau_" + a + d] = tau(v[a], v[d])
        row["delta"] = row["tau_AC"] - row["tau_FC"]
        for k, y in v.items():
            row[k + "_leaders"] = "|".join(ids[y == y.max()])
            row[k + "_max"] = y.max()
            row[k + "_zeros"] = int((y == 0).sum())
        for k in (1, 2, 3, 5):
            for a, y in {"F": v["F"], "A": v["A"], "random": np.zeros(len(ids))}.items():
                row[f"{a}_capture{k}"] = choice(y, v["C"], k) / top if top > 0 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def paired_bootstrap(x, reps=20000):
    """Weighted pair counts give exactly tau-b on bootstrap samples with repeated IDs."""
    n = x["C"].shape[1]
    i, j = np.triu_indices(n, 1)
    signs = {k: np.sign(v[:, i] - v[:, j]).T for k, v in x.items()}
    rng = np.random.default_rng(SEED)
    weights = rng.multinomial(n, np.full(n, 1 / n), size=reps)
    pair = (weights[:, i] * weights[:, j]).astype(float)
    den = {k: pair @ abs(s) for k, s in signs.items()}
    with np.errstate(divide="ignore", invalid="ignore"):
        return {a + b: (pair @ (signs[a] * signs[b])) / np.sqrt(den[a] * den[b]) for a, b in PAIRS}


def stability(x, base):
    boot = paired_bootstrap(x)
    boot["delta"] = boot["AC"] - boot["FC"]
    out = []
    for t in ["all", *TEMPS]:
        keep = (base.temp == t).to_numpy() if t != "all" else np.ones(len(base), bool)
        for name, v in boot.items():
            est = base.loc[keep, "tau_" + name if name != "delta" else "delta"].mean()
            # Constant re-samples have undefined tau. Retain only complete blocks.
            vals = v[:, keep].mean(axis=1)
            vals = vals[np.isfinite(vals)]
            lo, hi = np.quantile(vals, [0.025, 0.975])
            out.append((t, name, est, lo, hi, len(vals), len(v)))
    return pd.DataFrame(
        out, columns=["temperature", "metric", "mean", "p025", "p975", "valid", "draws"]
    )


def summary(label, tab):
    d = tab.dropna(subset=["delta"])
    return {
        "scenario": label,
        "cells": len(d),
        "n_min": d.n.min(),
        "n_max": d.n.max(),
        "mean_FC": d.tau_FC.mean(),
        "mean_AC": d.tau_AC.mean(),
        "delta": d.delta.mean(),
        "min_delta": d.delta.min(),
        "AC_ahead": (d.delta > 0).sum(),
        "capture_F": d.F_capture1.mean(),
        "capture_A": d.A_capture1.mean(),
        "random_one": d.random_capture1.mean(),
        "capture_F3": d.F_capture3.mean(),
        "capture_A3": d.A_capture3.mean(),
        "random_three": d.random_capture3.mean(),
    }


def robustness(panel, ids, x, base):
    rows = [summary("primary", base)]
    for temp in TEMPS:
        rows.append(summary(f"{temp}C", base[base.temp == temp]))
    for b in BUFFERS:
        rows.append(summary("without " + b, base[base.buffer != b]))
    for label, p in [
        ("all 19", panel),
        ("candidates only", panel[~panel.enzyme.isin(["204", "LCC ICCG"])]),
    ]:
        rows.append(summary(label, condition_table(*cube(p))))
    rows.append(summary("30C candidates only", condition_table(*cube(p)).query("temp==30")))
    for i in ids:
        rows.append(
            summary(
                "omit " + i,
                condition_table(ids[ids != i], {k: v[:, ids != i] for k, v in x.items()}),
            )
        )
    for i in ("2", "3", "4", "5", "6", "7"):
        remove = np.array([k.startswith(i) for k in ids])
        if remove.any():
            rows.append(
                summary(
                    "omit group " + i,
                    condition_table(ids[~remove], {k: v[:, ~remove] for k, v in x.items()}),
                )
            )
    rows.append(
        summary(
            "all capped at 500",
            condition_table(ids, {k: np.minimum(v, 500.0) for k, v in x.items()}),
        )
    )
    for floor in (1, 5, 10, 20):
        rows.append(
            summary(
                f"values below {floor} as zero",
                condition_table(ids, {k: np.where(v < floor, 0.0, v) for k, v in x.items()}),
            )
        )
    rows.append(summary("cells without censored F", base[np.max(x["F"], axis=1) < 500]))
    flags = {
        "remove capped per cell": x["F"] < 500,
        "all three positive": np.minimum.reduce(list(x.values())) > 0,
    }
    for label, good in flags.items():
        # Use the same set of enzymes for all three pairings within a given cell.
        tables = []
        for i, mask in enumerate(good):
            if mask.sum() < 3:
                continue
            data = {k: np.repeat(v[i : i + 1, mask], len(GRID), axis=0) for k, v in x.items()}
            tables.append(condition_table(ids[mask], data).iloc[[i]])
        rows.append(summary(label, pd.concat(tables)))
    return pd.DataFrame(rows)


def error_stress(x, sd, draws=3000):
    """Simulate summary-mean perturbations conditional on quoted SDs, never new replicates."""
    rng = np.random.default_rng(SEED + 1)
    i, j = np.triu_indices(x["F"].shape[1], 1)
    results = []
    for scale in [1 / np.sqrt(3), 1]:
        delta = []
        for idx in range(len(GRID)):
            signs = {}
            for k, y in x.items():
                a = rng.normal(y[idx], scale * sd[k][idx], (draws, y.shape[1])).clip(min=0)
                if k == "F":
                    a = np.minimum(a, 500)
                    a[:, y[idx] == 500] = 500
                signs[k] = np.sign(a[:, i] - a[:, j])

            def coeff(k, signs=signs):
                u, v = signs[k], signs["C"]
                return (u * v).sum(axis=1) / np.sqrt((u * u).sum(axis=1) * (v * v).sum(axis=1))

            delta.append(coeff("A") - coeff("F"))
        for end in (6, 30):
            values = np.mean(delta[:end], axis=0)
            results.append([scale, draws, end, *np.quantile(values, [0.025, 0.5, 0.975])])
    return pd.DataFrame(results, columns=["sd_scale", "draws", "cells", "p025", "median", "p975"])


def profile(ids, x):
    ranks = {k: rankdata(-v, axis=1) for k, v in x.items()}
    rows = []
    for i, key in enumerate(ids):
        for label, sel in [("all", slice(None)), ("30C", slice(0, 6))]:
            f, a, c = [ranks[k][sel, i] for k in "FAC"]
            rows.append(
                [
                    key,
                    label,
                    f.mean(),
                    a.mean(),
                    c.mean(),
                    (f - c).mean(),
                    (f - a).mean(),
                    int(((x["F"][sel, i] == 0) & (x["C"][sel, i] > 0)).sum()),
                    int((c <= 3).sum()),
                ]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "enzyme",
            "scope",
            "mean_F_rank",
            "mean_A_rank",
            "mean_C_rank",
            "F_minus_C",
            "F_minus_A",
            "F_zero_C_positive",
            "C_top3",
        ],
    )


def time_check(panel, times):
    keys = ["enzyme", "temp", "buffer", "material"]
    merged = panel.merge(times[times.hour == 96], on=keys, suffixes=("_D6", "_D7"), validate="1:m")
    merged = merged.merge(
        times[times.hour == 168][keys + ["mg_L", "sd", "cell"]].rename(
            columns={"mg_L": "mg_L_168", "sd": "sd_168", "cell": "cell_168"}
        ),
        on=keys,
        validate="1:1",
    )
    require(len(merged) == 60, "Incomplete time-course linkage")
    return merged.drop(columns="hour")


def run(panel, times, out):
    p = panel[panel.enzyme != "204"]
    ids, x = cube(p)
    base = condition_table(ids, x)
    for name, data in [
        ("conditions", base),
        ("bootstrap", stability(x, base)),
        ("sensitivity", robustness(panel, ids, x, base)),
        ("rank_profiles", profile(ids, x)),
        ("perturbation", error_stress(x, cube(p, "sd")[1])),
        ("time_check", time_check(panel, times)),
    ]:
        save(data, out, name)
