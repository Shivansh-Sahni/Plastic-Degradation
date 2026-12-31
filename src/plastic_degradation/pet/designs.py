"""Retrospective screen selection and repeated measurements of published TfCut2 designs."""

from itertools import combinations

import numpy as np
import pandas as pd

from . import selection
from .inputs import require, save
from .ranking import SEED, choice, tau

SETTINGS = [(t, h) for t in [50, 70] for h in (4.5, 5.5, 6.5, 7.5)]


def early_panel(a, cohort):
    # Require full duplicated 4.5-7.5 screens on both materials before and after remeasurement.
    early = a[(a.rnd.isin(["RND2", "RND3", "RND4"])) & a.seq_hash.isin(cohort.seq_hash)].copy()
    keys = ["rnd", "sample_id"]
    full = early[early.groupby(keys).seq_hash.transform("size").eq(32)]
    ids = (
        full[["seq_hash", *keys]]
        .drop_duplicates()
        .sort_values(keys)
        .drop_duplicates("seq_hash", keep="last")
    )
    return full.merge(ids, on=["seq_hash", *keys], validate="m:1")


def parent_assay(src):
    a = pd.read_excel(src / "norton_baker.xlsx", "activity")
    a = a[(a.rnd == "RND5") & a.sample_id.isin(["TfCut2_WT", "TfCut2_WT_ICCG"])]
    require(len(a) == 64, "Incomplete parent")
    return a.groupby(["temperature", "ph", "substrate", "sample_id"]).activity.mean().unstack()


def rank_agreement(final, prior, meta, parent):
    rows = []
    for temp, ph in SETTINGS:
        cur = final[(final.temp == temp) & (final.ph == ph)].pivot(
            index="seq_hash", columns=["material", "replicate"], values="activity"
        )
        f = cur.F.mean(axis=1)
        c = cur.C.mean(axis=1)
        row = {
            "temp": temp,
            "ph": ph,
            "n": len(cur),
            "tau_FC": tau(f, c),
            "tau_F_reps": tau(cur.F[1], cur.F[2]),
            "tau_C_reps": tau(cur.C[1], cur.C[2]),
            "C_max": c.max(),
            "C_zero": (c == 0).sum(),
            "F_capture1": choice(f.values, c.values, 1) / c.max(),
            "F_capture3": choice(f.values, c.values, 3) / c.max(),
        }
        wt = parent.loc[temp, ph, "cryPow"]
        for k in wt.index:
            row[k] = wt[k]
            row["above_" + k] = (c > wt[k]).sum()
        m = meta.set_index("seq_hash").loc[cur.index]
        for k in ["esm_sum", "esm_per_substitution", "substitutions", "contains_iccg"]:
            row["tau_" + k + "_C"] = tau(m[k], c)
        for label, sel in [
            ("with_ICCG", m.contains_iccg == 1),
            ("without_ICCG", m.contains_iccg == 0),
            ("no_initial_addition", m.initial_iccg_addition == 0),
        ]:
            row["n_" + label] = sel.sum()
            row["tau_FC_" + label] = tau(f[sel], c[sel])
        earlier = prior[(prior.temp == temp) & (prior.ph == ph)].pivot_table(
            index="seq_hash", columns="material", values="activity"
        )
        y = c.loc[earlier.index]
        row.update(
            paired=len(y),
            prior_F_to_C=tau(earlier.F, y),
            prior_C_to_C=tau(earlier.C, y),
            prior_F_to_F=tau(earlier.F, f.loc[y.index]),
            prior_C_to_F=tau(earlier.C, f.loc[y.index]),
        )
        for label, ids in [
            ("ICCG", m[m.contains_iccg == 1].index),
            ("round34", prior[prior.rnd.isin(["RND3", "RND4"])].seq_hash.unique()),
        ]:
            keep = earlier.index.intersection(ids)
            row["paired_n_" + label] = len(keep)
            row["prior_F_to_C_" + label] = tau(earlier.loc[keep, "F"], y.loc[keep])
            row["prior_C_to_C_" + label] = tau(earlier.loc[keep, "C"], y.loc[keep])
        row["paired_delta"] = row["prior_C_to_C"] - row["prior_F_to_C"]
        rows.append(row)
    return pd.DataFrame(rows)


def repeat_sensitivity(prior, final):
    """Pair comparisons only within discovery round to limit batch confounding."""
    rows = []
    for rnd, g in prior.groupby("rnd"):
        for temp, ph in SETTINGS:
            x = g[(g.temp == temp) & (g.ph == ph)].pivot_table(
                index="seq_hash", columns="material", values="activity"
            )
            target = (
                final[(final.temp == temp) & (final.ph == ph) & (final.material == "C")]
                .groupby("seq_hash")
                .activity.mean()
            )
            y = target.loc[x.index]
            rows.append([rnd, temp, ph, len(y), tau(x.F, y), tau(x.C, y)])
    df = pd.DataFrame(rows, columns=["discovery", "temp", "ph", "n", "F_to_C", "C_to_C"])
    df["delta"] = df.C_to_C - df.F_to_C
    return df


def resample(prior, final, meta, draws=5000):
    """Resample source-design profiles or shared immediate-parent blocks, not individual wells."""
    rows = []
    for block in ["seq_hash", "parent"]:
        order = sorted(prior.seq_hash.unique())
        units = meta.set_index("seq_hash", drop=False).loc[order, block]
        codes, groups = pd.factorize(units, sort=True)
        n = len(groups)
        rng = np.random.default_rng(SEED + 7)
        mat = rng.multinomial(n, np.full(n, 1 / n), size=draws)[:, codes]
        i, j = np.triu_indices(len(order), 1)
        weight = (mat[:, i] * mat[:, j]).astype(float)

        def matrix(d, k, order=order, i=i, j=j):
            x = (
                d[d.material == k]
                .pivot_table(index="seq_hash", columns=["temp", "ph"], values="activity")
                .loc[order, SETTINGS]
                .values
            )
            require(np.isfinite(x).all(), "Incomplete repeat measurements")
            return np.sign(x[i] - x[j])

        y = matrix(final, "C")

        def corr(x, weight=weight, y=y):
            den = np.sqrt((weight @ abs(x)) * (weight @ abs(y)))
            return (weight @ (x * y)) / den

        delta = corr(matrix(prior, "C")) - corr(matrix(prior, "F"))
        for label, subset in [("all", slice(None)), ("50", slice(0, 4)), ("70", slice(4, 8))]:
            vals = delta[:, subset].mean(axis=1)
            rows.append([block, n, label, draws, *np.quantile(vals, [0.025, 0.5, 0.975])])
    return pd.DataFrame(
        rows, columns=["block", "n_blocks", "temp", "draws", "p025", "median", "p975"]
    )


def panels(prior, final, meta):
    """Choose assays solely on rounds 2–4. The selected rules are then evaluated once on round 5."""
    discovery = prior.pivot_table(
        index=["rnd", "seq_hash"], columns=["material", "temp", "ph"], values="activity"
    )
    # Compute ranks inside discovery batch, including its eight crystalline powder targets.
    batches = discovery.groupby(level=0)
    q = (batches.rank() - 0.5).div(batches.transform("size"), axis=0).droplevel(0)
    require(
        q.index.is_unique and q.shape[1] == 16 and not q.isna().any().any(), "Prior data incomplete"
    )
    target = q.C.mean(axis=1).round(12)
    scores = meta.set_index("seq_hash").loc[q.index]
    cols = list(q.columns)
    vectors = {}
    search = []
    # Small fixed budget. No response from RND5 in selection or in ties.
    for pool in ("F", "C", "both"):
        ix = [j for j, (material, _, _) in enumerate(cols) if pool == "both" or material == pool]
        for k in [1, 2, 3]:
            best = -np.inf
            for subset in combinations(ix, k):
                value = q.iloc[:, list(subset)].mean(axis=1).round(12)
                fit = tau(value, target)
                labels = " | ".join(f"{cols[j][0]} {cols[j][1]} {cols[j][2]}" for j in subset)
                search.append([pool, k, labels, fit])
                if fit > best:
                    best = fit
                    vectors[pool + str(k)] = (labels, best, value)
    for a in "FC":
        v = q[a].mean(axis=1).round(12)
        vectors[a + "8"] = ("all " + a, tau(v, target), v)
    for key in ["esm_sum", "esm_per_substitution", "substitutions"]:
        v = scores[key] if key != "substitutions" else -scores[key]
        vectors[key] = (key, tau(v, target), v)
    # Evaluation always uses the same paired cohort, including when the proxy is a model.
    y = (
        final[final.material == "C"]
        .pivot_table(index="seq_hash", columns=["temp", "ph"], values="activity")
        .loc[q.index]
    )
    avg = ((y.rank() - 0.5) / len(y)).mean(axis=1).round(12)
    results = []
    for name, (labels, fit, v) in vectors.items():
        top = scores.loc[v == v.max(), "sample_id"]
        results.append(
            [
                name,
                len(y),
                labels,
                fit,
                tau(v, avg),
                choice(v.values, avg.values, 1),
                choice(v.values, avg.values, 3),
                avg.max(),
                "|".join(top),
            ]
        )
    detail = scores[["sample_id", "parent"]].copy()
    detail["discovery_round"] = discovery.index.get_level_values(0)
    detail["prior_film"] = q.F.mean(axis=1)
    detail["prior_powder"] = target
    detail["repeat_powder"] = avg
    for name, (_, _, v) in vectors.items():
        detail[name] = v
    return (
        pd.DataFrame(
            results,
            columns=[
                "strategy",
                "n",
                "source_cells",
                "early_tau",
                "repeat_tau",
                "selected_mean_percentile",
                "best_of_three_mean_percentile",
                "oracle_mean_percentile",
                "leaders",
            ],
        ),
        pd.DataFrame(search, columns=["pool", "k", "source_cells", "early_tau"]),
        detail.reset_index(),
    )


def run(src, out, meta, a):
    final = a[(a.rnd == "RND5") & a.seq_hash.isin(meta.loc[meta.complete, "seq_hash"])]
    require(len(final) == 81 * 32 and a.abs_mean_difference.max() < 1e-8, "Replicate mismatch")
    meta = meta.merge(
        pd.read_csv(src / "features/design_scores.csv"), on="sample_id", how="left", validate="1:1"
    )
    m = meta[meta.complete]
    require(m.esm_sum.notna().all(), "Missing frozen scores")
    prior = early_panel(a, m)
    selection.run(prior, final, out)
    cond = rank_agreement(final, prior, m, parent_assay(src))
    choices, grid, detail = panels(prior, final, m)
    meta["early_complete"] = meta.seq_hash.isin(prior.seq_hash)
    matched = pd.concat([prior, final]).sort_values(
        ["seq_hash", "rnd", "temp", "ph", "material", "replicate"]
    )
    matched = matched[
        [
            "rnd",
            "sample_id",
            "seq_hash",
            "temp",
            "ph",
            "material",
            "replicate",
            "activity",
            "mean_activity",
            "source_row",
        ]
    ]
    for name, data in [
        ("design_cohort", meta),
        ("design_observations", matched),
        ("design_conditions", cond),
        ("design_within_round", repeat_sensitivity(prior, final)),
        ("design_bootstrap", resample(prior, final, m)),
        ("screen_choices", choices),
        ("screen_search", grid),
        ("screen_scores", detail),
    ]:
        save(data, out, name)
