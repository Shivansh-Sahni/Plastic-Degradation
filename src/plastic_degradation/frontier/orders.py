"""Exact descriptive ceilings on a shared ranking of measured PET hydrolysis.

The optimization is a weighted linear ordering problem. Verification uses integer
arithmetic on a permutation and weighted triangle inequalities, without a solver.
"""

import json
from itertools import combinations, permutations, product

import numpy as np
import pandas as pd

from ..discovery.screens import split
from ..pet.inputs import digest, require, save

AXES = ("temperature", "medium", "material")


def design_wells(meta, activity):
    prior = split(meta, activity)[0]
    final = activity[
        activity.rnd.eq("RND5") & activity.seq_hash.isin(meta.loc[meta.complete, "seq_hash"])
    ]
    for name, n, d in [
        ("TfCut2", 81, final),
        *[
            (rnd, count, prior[prior.rnd.eq(rnd)])
            for rnd, count in [("RND2", 28), ("RND3", 74), ("RND4", 89)]
        ],
    ]:
        w = (
            d.pivot(
                index="seq_hash", columns=["temp", "ph", "material", "replicate"], values="activity"
            )
            .sort_index()
            .sort_index(axis=1)
        )
        require(w.shape == (n, 32) and w.notna().all().all(), "Incomplete comparison panel")
        cent = w.to_numpy() * 100
        require(np.allclose(cent, np.rint(cent), atol=1e-9, rtol=0), "Expected hundredths")
        raw = np.rint(cent).astype(int).reshape(n, 16, 2)
        grid = [tuple(r[:3]) for r in w.columns[::2]]
        yield name, list(w.index), grid, raw


def observations(meta, activity, panel):
    for name, ids, grid, raw in design_wells(meta, activity):
        yield name, "mean", ids, grid, raw.sum(2), raw.sum(2)
        yield name, "envelope", ids, grid, raw.min(2), raw.max(2)
    z = (
        panel[panel.enzyme.ne("204")]
        .set_index(["enzyme", "temp", "buffer", "material"])
        .sort_index()
    )
    ids = sorted(z.index.unique("enzyme"))
    grid = sorted({tuple(r[1:]) for r in z.index})
    require(
        len(ids) == 18
        and len(grid) == 90
        and len(z) == 1620
        and z.index.is_unique
        and z[["mg_L", "sd", "capped"]].notna().all().all(),
        "Incomplete condition panel",
    )
    a, s, cap = (z[k].to_numpy().reshape(18, 90) for k in ("mg_L", "sd", "capped"))
    yield "Erickson", "mean", ids, grid, a, np.where(cap, np.inf, a)
    yield (
        "Erickson",
        "sd_stress",
        ids,
        grid,
        np.where(cap, a, np.maximum(0, a - s)),
        np.where(cap, np.inf, a + s),
    )


def contexts(grid):
    for n in range(4):
        for indices in combinations(range(3), n):
            label = "+".join(AXES[i] for i in indices) or "none"
            values = {}
            for k, row in enumerate(grid):
                key = "|".join(str(row[i]) for i in indices) or "all"
                values.setdefault(key, []).append(k)
            yield label, values


def tasks(meta, activity, panel):
    for name, view, ids, grid, lo, hi in observations(meta, activity, panel):
        wins = (lo[:, None, :] > hi[None, :, :]).astype(int)
        for axes, partition in contexts(grid):
            for cell, columns in partition.items():
                v = wins[:, :, columns].sum(axis=2)
                key = f"{name}/{view}/{axes}/{cell}"
                yield key, ids, v


def fingerprint(ids, v):
    return digest(json.dumps([ids, v.tolist()], separators=(",", ":")))


def verify_order(v, order, triangles, scale):
    """An exact lower bound from a strict order and upper bound from triangle prices."""
    n = len(v)
    require(
        v.shape == (n, n)
        and np.all(v >= 0)
        and not v.diagonal().any()
        and np.issubdtype(v.dtype, np.integer),
        "Bad votes",
    )
    require(
        all(type(i) is int for i in order) and sorted(order) == list(range(n)),
        "Invalid permutation",
    )
    require(type(scale) is int and 1 <= scale <= 10**7, "Invalid scale")
    # x_ij = 1 if i precedes j for i < j. Objective = constant + sum(w_ij x_ij).
    score = sum(int(v[a, b]) for a, b in combinations(order, 2))
    w = {(i, j): int(v[i, j] - v[j, i]) * scale for i, j in combinations(range(n), 2)}
    upper = int(np.tril(v, -1).sum()) * scale
    for i, j, k, u in triangles:
        require(
            all(type(r) is int for r in (i, j, k, u)) and 0 <= i < j < k < n, "Invalid triangle"
        )
        # Every total order has 0 <= x_ij + x_jk - x_ik <= 1.
        upper += max(0, u)
        w[i, j] -= u
        w[j, k] -= u
        w[i, k] += u
    upper += sum(max(0, c) for c in w.values())
    require(upper // scale == score, "Optimality not established")
    return score


def verified(meta, activity, panel, file):
    certificates = json.loads(file.read_bytes())
    rows = []
    for key, ids, v in tasks(meta, activity, panel):
        record = certificates.pop(key)
        require(record["digest"] == fingerprint(ids, v), "Vote identity mismatch")
        score = verify_order(v, record["order"], record["triangles"], record["scale"])
        name, view, axes, cell = key.split("/")
        pair = int(np.triu(np.maximum(v, v.T), 1).sum())
        rows.append(
            {
                "panel": name,
                "view": view,
                "context": axes,
                "cell": cell,
                "items": len(v),
                "votes": int(v.sum()),
                "pairwise_upper": pair,
                "achievable": score,
                "unavoidable": int(v.sum()) - score,
                "cycle_cost": pair - score,
                "triangles": len(record["triangles"]),
            }
        )
    require(not certificates and len(rows) == 696, "Certificate inventory changed")
    return pd.DataFrame(rows)


def attribution(detail):
    keys = ["panel", "view", "context"]
    metrics = ["votes", "pairwise_upper", "achievable", "unavoidable", "cycle_cost"]
    summary = detail.groupby(keys)[metrics].sum().reset_index()
    summary["agreement"] = summary.achievable / summary.votes
    rows = []
    for (name, view), g in summary.groupby(["panel", "view"]):
        gain = {
            frozenset(k.split("+") if k != "none" else []): int(y)
            for k, y in zip(g.context, g.achievable, strict=True)
        }
        n = int(g.votes.iloc[0])
        base = gain[frozenset()]
        require(g.votes.eq(n).all() and gain[frozenset(AXES)] == n, "Vote count mismatch")
        contributions = {k: [] for k in AXES}
        for perm in permutations(AXES):
            seen = frozenset()
            for a in perm:
                contributions[a].append(gain[seen | {a}] - gain[seen])
                seen = seen | {a}
        require(sum(map(sum, contributions.values())) == 6 * (n - base), "Incomplete decomposition")
        for a, values in contributions.items():
            require(min(values) >= 0, "Conditioning cannot lower the in-sample maximum")
            rows.append(
                {
                    "panel": name,
                    "view": view,
                    "factor": a,
                    "unavoidable": n - base,
                    "alone": gain[frozenset([a])] - base,
                    "added_last": n - gain[frozenset(AXES) - {a}],
                    "mean_recovered": np.mean(values),
                    "share_of_recoverable": np.mean(values) / (n - base),
                }
            )
    return summary, pd.DataFrame(rows)


def challenge(meta, activity, panel, summary, draws=4096):
    """Label shuffles at the setting level. Use a generous pairwise bound for each shuffle."""
    rows = []
    for name, view, ids, grid, lo, hi in observations(meta, activity, panel):
        left, right = np.triu_indices(len(ids), 1)
        # Ignore ties and overlapping intervals exactly as in the rank certificates.
        signed = (lo[left] > hi[right]).astype(np.int16) - (lo[right] > hi[left]).astype(np.int16)
        ref = summary[summary.panel.eq(name) & summary.view.eq(view)].set_index("context")
        n = ref.loc["none", "votes"]
        for a, axis in enumerate(AXES):
            labels = sorted({r[a] for r in grid})
            groups = sorted({r[:a] + r[a + 1 :] for r in grid})
            layout = np.array([[grid.index(g[:a] + (x,) + g[a:]) for x in labels] for g in groups])
            rng = np.random.default_rng(323)
            if len(labels) == 2 and len(groups) == 8:
                # All labelings up to a simultaneous swap.
                permutations_used = [
                    np.stack([np.arange(2) ^ x for x in (0, *bits)])
                    for bits in product([0, 1], repeat=7)
                ]
                null = "all"
            else:
                perm = np.tile(np.arange(len(labels)), (draws, len(groups), 1))
                permutations_used = rng.permuted(perm, axis=2)
                null = "sample"
            idx = np.take_along_axis(layout[None, :, :], np.asarray(permutations_used), axis=2)
            # For each label and every item pair, allow the better order even when cyclic.
            upper = np.zeros(len(idx), dtype=int)
            for start in range(0, len(idx), 64):
                batch = idx[start : start + 64]
                counts = signed[:, batch].sum(axis=2, dtype=np.int16)
                upper[start : start + len(batch)] = (n + np.abs(counts).sum(axis=(0, 2))) // 2
            target = ref.loc[axis, "achievable"]
            rows.append(
                {
                    "panel": name,
                    "view": view,
                    "factor": axis,
                    "method": null,
                    "partitions": len(idx),
                    "true_exact": target,
                    "true_pairwise": ref.loc[axis, "pairwise_upper"],
                    "votes": n,
                    "median_shuffled_upper": np.median(upper),
                    "max_shuffled_upper": upper.max(),
                    "shuffled_upper_at_least_true": int((upper >= target).sum()),
                }
            )
    return pd.DataFrame(rows)


def run(src, out, meta, activity, panel):
    details = verified(meta, activity, panel, src / "order_proofs.json")
    summary, factors = attribution(details)
    save(details, out, "rank_cells")
    save(summary, out, "rank_ceiling")
    save(factors, out, "context_factors")
    save(challenge(meta, activity, panel, summary), out, "shuffled_context")
