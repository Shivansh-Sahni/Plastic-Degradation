"""Compare available measured-protein proxies with withheld assay data."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from ..pet.inputs import digest, require, save
from .orders import contexts, design_wells, observations


def counts(score, votes, subset=None):
    """Correct votes plus half credit when the predictor ties."""
    if subset is not None:
        votes = votes[subset, :][:, subset]
        score = score[subset]
    diff = score[:, None] - score[None, :]
    hits = votes[diff > 0].sum()
    tied = votes[diff == 0].sum()
    n = int(votes.sum())
    require(n > 0, "No comparisons available")
    return {"votes": n, "hits": hits, "tied": tied, "agreement": (hits + 0.5 * tied) / n}


def replicate_ranks(meta, activity):
    """One well ranks complete profiles. All judgments use the opposite well."""
    return pd.concat(
        [one_split(name, raw, grid) for name, _, grid, raw in design_wells(meta, activity)],
        ignore_index=True,
    )


def one_split(name, raw, grid):
    records = []
    for test in [0, 1]:
        training = rankdata(raw[:, :, 1 - test], axis=0)
        y = raw[:, :, test]
        wins = (y[:, None, :] > y[None, :, :]).astype(int)
        for axes, partition in contexts(grid):
            n = hits = ties = skipped = 0
            for idx in partition.values():
                score = training[:, idx].sum(axis=1)
                votes = wins[:, :, idx].sum(axis=2)
                if not votes.any():
                    skipped += 1
                    continue
                r = counts(score, votes)
                n += r["votes"]
                hits += r["hits"]
                ties += r["tied"]
            records.append(
                {
                    "no_vote_groups": skipped,
                    "panel": name,
                    "held_out": test + 1,
                    "context": axes,
                    "votes": n,
                    "hits": hits,
                    "tied": ties,
                    "agreement": (hits + 0.5 * ties) / n,
                }
            )
    return pd.DataFrame(records)


def frozen(features, combined):
    support = {digest(s) for s in combined.values()}
    proxies = {}
    for model in ["8M", "35M"]:
        z = pd.read_csv(features / ("pll_" + model + ".csv")).set_index("sequence_sha256")
        require(
            len(z) == 99
            and z.index.is_unique
            and set(z.index) == support
            and z.length.eq(261).all(),
            "Frozen panel mismatch",
        )
        require(
            (z[["mean_log_p", "four_site_mean", "other_site_mean"]] < 0).all().all(),
            "Invalid log probability",
        )
        require(
            np.allclose(
                261 * z.mean_log_p,
                4 * z.four_site_mean + 257 * z.other_site_mean,
                atol=0.00003,
                rtol=0,
            ),
            "Mean decomposition",
        )
        for col in ["mean_log_p", "four_site_mean", "other_site_mean"]:
            proxies[model + "_" + col] = z[col]
    return pd.DataFrame(proxies)


def measured(features, combined, meta, activity, panel):
    z = frozen(features, combined)
    m = meta[meta.complete].set_index("seq_hash").sort_index()
    blocks = m.contains_iccg.to_numpy(dtype=int)
    only = z.loc[m.index].copy()
    require(only.shape == (81, 6) and set(blocks) == {0, 1}, "Comparison cohort")
    only["contains_iccg"] = blocks
    only["negative_change_count"] = -m.mutation_count_to_scaffold
    require(only.notna().all().all(), "Undefined proxy")
    rows = []
    for name, view, ids, grid, lo, hi in observations(meta, activity, panel):
        if name != "TfCut2":
            continue
        require(ids == list(m.index), "Measured inputs not aligned")
        wins = (lo[:, None, :] > hi[None, :, :]).astype(int)
        for factor, split in contexts(grid):
            if factor not in ["none", "material", "temperature"]:
                continue
            for key, idx in split.items():
                v = wins[:, :, idx].sum(axis=2)
                for block, mask in [
                    ("all", np.ones(len(ids), bool)),
                    ("with", blocks == 1),
                    ("without", blocks == 0),
                ]:
                    for label in only:
                        r = counts(only[label].to_numpy(), v, mask)
                        rows.append(
                            dict(
                                view=view,
                                group=block,
                                items=mask.sum(),
                                axis=factor,
                                cell=key,
                                proxy=label,
                                **r,
                            )
                        )
    return z, pd.DataFrame(rows)


def agreement(z, cards):
    rows = []
    for label, hashes in [
        ("measured", sorted(set(z.index) - set(cards.query('arm in ["CC","IG"]').sequence_sha256))),
        ("unmeasured", sorted(cards.query('arm in ["CC","IG"]').sequence_sha256)),
    ]:
        for col in ["mean_log_p", "four_site_mean", "other_site_mean"]:
            x = z.loc[hashes, "8M_" + col]
            y = z.loc[hashes, "35M_" + col]
            rows.append(
                {
                    "subset": label,
                    "items": len(x),
                    "quantity": col,
                    "between_size_spearman": spearmanr(x, y).statistic,
                }
            )
    return pd.DataFrame(rows)


def pairs(features, cards):
    q = cards[cards.evidence.eq("unmeasured_proposal")]
    n = pd.read_csv(features / "neighbors.csv")
    require(
        not n.duplicated(["id", "collection"]).any()
        and len(n) == 126
        and n.collection.nunique() == 7,
        "Unexpected reference set",
    )
    joined = n.merge(
        q[["id", "sequence_sha256"]],
        on=["id", "sequence_sha256"],
        validate="many_to_one",
        how="left",
        indicator=True,
    )
    require(
        joined._merge.eq("both").all() and n.exact.eq(0).all() and n.embedded.eq(0).all(),
        "Check novelty exclusions",
    )
    require(
        n[n.collection.eq("Norton_Baker")].minimum_edit_distance.eq(2).all(),
        "Unexpected nearest source",
    )
    return (
        n.groupby("collection")
        .agg(
            records=("records", "first"),
            distinct=("distinct", "first"),
            queries=("id", "size"),
            exact=("exact", "sum"),
            containing=("embedded", "sum"),
            least_edits=("minimum_edit_distance", "min"),
            greatest_nearest_edits=("minimum_edit_distance", "max"),
        )
        .reset_index()
    )


def run(src, out, meta, activity, panel, cards, combined):
    z, scores = measured(src, combined, meta, activity, panel)
    save(scores, out, "proxy_agreement")
    save(agreement(z, cards), out, "model_concordance")
    save(pairs(src, cards), out, "reference_matches")
    save(replicate_ranks(meta, activity), out, "replicate_transfer")
