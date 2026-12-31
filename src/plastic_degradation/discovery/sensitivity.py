"""Fixed-panel stress tests for two distinct sources of uncertainty."""

import numpy as np
import pandas as pd

from ..pet.inputs import require, save
from ..pet.ranking import SEED
from .screens import ranks


def batch_ridge(x, y, train, test):
    """Vectorized per-draw train-only scaling and closed-form ridge prediction."""
    a = x[train]
    b = y[train]
    avg = a.mean(axis=1, keepdims=True)
    sd = a.std(axis=1, keepdims=True)
    sd = np.where(sd < 1e-12, 1.0, sd)
    a = (a - avg) / sd
    pivot = b.mean(axis=1, keepdims=True)
    at = a.transpose(0, 2, 1)
    coef = np.linalg.solve(at @ a + 10.0 * np.eye(x.shape[1]), at @ (b - pivot)[:, :, None])
    return np.maximum(0, (((x[test] - avg) / sd) @ coef)[:, :, 0] + pivot)


def size_control(ordinary, purged, wide, features, settings, out, draws=100):
    """Thin the parent-only training sets to match the relatedness exclusion, by fold."""
    rng = np.random.default_rng(SEED + 125)
    thin = []
    for (available, test), (smaller, other) in zip(ordinary, purged, strict=True):
        require(
            np.array_equal(test, other) and set(smaller) <= set(available), "Folds do not match"
        )
        thin.append(
            (
                np.stack(
                    [rng.choice(available, len(smaller), replace=False) for _ in range(draws)]
                ),
                test,
            )
        )
    results = []
    for t, h in settings:
        y = wide[("C", t, h)].to_numpy()
        film = wide[[("F", t, h)]].to_numpy()
        for name, x in [("film", film), ("film_sequence", np.c_[film, features])]:
            p = np.full((draws, len(y)), np.nan)
            for train, test in thin:
                p[:, test] = batch_ridge(x, y, train, test)
            require(np.isfinite(p).all(), "Missing thinned predictions")
            mae = np.abs(p - y).mean(axis=1)
            r2 = 1 - ((p - y) ** 2).sum(axis=1) / np.sum((y - y.mean()) ** 2)
            results.extend(
                [i + 1, t, h, name, m, r] for i, (m, r) in enumerate(zip(mae, r2, strict=True))
            )
    d = pd.DataFrame(results, columns=["draw", "temp", "ph", "model", "mae", "r2"])
    save(
        d.groupby(["draw", "model"], as_index=False)[["mae", "r2"]].mean(),
        out,
        "design_size_control",
    )


def weighted_correlations(x, y, w):
    w = w / w.sum(axis=1, keepdims=True)
    xa = x[None, :, :] - (w @ x)[:, None, :]
    ya = y[None, :] - (w @ y)[:, None]
    numerator = ((w * ya)[:, :, None] * xa).sum(axis=1)
    den = np.sqrt((w[:, :, None] * xa**2).sum(axis=1) * (w * ya**2).sum(axis=1)[:, None])
    require(np.all(den > 0), "No discriminating scores in block test")
    return numerator / den


def parent_weights(frozen, selected, final, out, draws=2000):
    """Reweight whole shared immediate-parent clusters with ranks fixed in each round."""
    rng = np.random.default_rng(SEED + 414)
    info = (
        final[final.seq_hash.isin(selected.seq_hash)]
        .drop_duplicates("seq_hash")
        .set_index("seq_hash")
    )
    codes, keys = pd.factorize(info.parent, sort=True)
    info["code"] = codes
    weights = np.vstack([np.ones(len(keys)), rng.exponential(size=(draws, len(keys)))])
    profiles = []
    for _, g in selected.groupby("rnd"):
        earlier, x = ranks(g)
        later, y = ranks(final[final.seq_hash.isin(earlier.index)])
        require(earlier.index.equals(later.index), "Matched profiles differ")
        w = weights[:, info.loc[later.index, "code"].to_numpy()]
        proxies = np.column_stack(
            [x[:, frozen["all"][3]].mean(1), x[:, :8].mean(1), x[:, 8:].mean(1)]
        )
        profiles.append(weighted_correlations(proxies, y[:, :8].mean(1), w))
    rows = []
    for scope, blocks in [("all", profiles), ("rounds_3_4", profiles[1:])]:
        a = np.mean(blocks, axis=0)
        for j, key in [(1, "full_powder"), (2, "full_film")]:
            delta = a[:, 0] - a[:, j]
            rows.append(
                [
                    scope,
                    key,
                    len(keys),
                    draws,
                    a[0, 0],
                    a[0, j],
                    delta[0],
                    *np.quantile(delta[1:], [0.025, 0.975]),
                ]
            )
    save(
        pd.DataFrame(
            rows,
            columns=[
                "scope",
                "comparator",
                "total_parent_blocks",
                "draws",
                "selected_r",
                "comparator_r",
                "difference",
                "weight_q025",
                "weight_q975",
            ],
        ),
        out,
        "screen_uncertainty",
    )
