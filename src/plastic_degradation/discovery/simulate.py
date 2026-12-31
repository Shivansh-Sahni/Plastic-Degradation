"""Generate conditional distributions of published assay ranks and check their calibration."""

import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri

from ..pet.inputs import require, save
from ..pet.ranking import SEED
from .screens import label, ranks

SHRINKAGE = (0.02, 0.10, 0.25, 0.50, 0.75, 1.0)
DRAWS = 512


def observations(g, rep=None):
    frame, r = ranks(g, rep)
    return frame.index, ndtri((r - 0.5) / len(frame))


def covariance(training):
    """Equal round weights and reciprocal, whole-well pairs."""
    blocks = []
    for _, g in training.groupby("rnd"):
        ia, a = observations(g, 1)
        ib, b = observations(g, 2)
        require(ia.equals(ib), "Unpaired well IDs")
        z = np.vstack([np.c_[a, b[:, :8]], np.c_[b, a[:, :8]]])
        blocks.append(np.cov(z, rowvar=False, ddof=0))
    return np.mean(blocks, axis=0)


def conditional(cov, panel, lam):
    """Zero-centered latent ranks with regularization toward independent unit normals."""
    require(0 < lam <= 1 and cov.shape == (24, 24), "Bad shrinkage or covariance")
    require(len(set(panel)) == len(panel) and all(0 <= i < 16 for i in panel), "Invalid screen")
    shrunk = cov * (1 - lam) + lam * np.eye(24)
    coef = np.linalg.solve(shrunk[np.ix_(panel, panel)], shrunk[list(panel), 16:])
    residual = shrunk[16:, 16:] - shrunk[16:, list(panel)] @ coef
    return coef, np.linalg.cholesky(residual)


def sample(model, x, noise):
    coef, chol = model
    return ndtr((x @ coef)[:, None, :] + noise @ chol.T)


def energy(y, draws):
    """Independent half-sample pairs estimate the expected distance between simulated profiles."""
    lhs, rhs = np.split(draws, 2, axis=1)
    accuracy = np.linalg.norm(draws - y[:, None, :], axis=2).mean(axis=1)
    spread = np.linalg.norm(lhs - rhs, axis=2).mean(axis=1)
    return accuracy - 0.5 * spread


def screens(panel):
    require(all(i < 8 for i in panel), "Film comparison expects three powder settings")
    return {
        "selected": panel,
        "matched_film": tuple(i + 8 for i in panel),
        "full_powder": tuple(range(8)),
        "full_film": tuple(range(8, 16)),
    }


def tune(training, plans):
    """Select the regularizer using held-out early rounds only, reselecting the panel per fold."""
    rng = np.random.default_rng(SEED + 582)
    traces = []
    for rnd, g in training.groupby("rnd"):
        cov = covariance(training[training.rnd != rnd])
        a = observations(g, 1)[1]
        b = observations(g, 2)[1]
        x = np.vstack([a, b])
        y = ndtr(np.vstack([b[:, :8], a[:, :8]]))
        noise = rng.standard_normal((len(x), DRAWS, 8))
        for method, p in screens(plans[rnd][3]).items():
            for lam in SHRINKAGE:
                sim = sample(conditional(cov, p, lam), x[:, p], noise)
                traces.append([rnd, method, label(p), lam, energy(y, sim).mean()])
    table = pd.DataFrame(traces, columns=["held_round", "model", "panel", "shrinkage", "energy"])
    avg = table.groupby(["model", "shrinkage"]).energy.mean().unstack()
    best = avg.idxmin(axis=1).to_dict()
    table["chosen"] = table.shrinkage.eq(table.model.map(best))
    return best, table


def evaluate(training, plans, selected, final, out):
    best, trace = tune(training, plans)
    cov = covariance(training)
    p = plans["all"][3]
    extra = [j for j in range(8) if j not in p]
    methods = screens(p)
    models = {k: conditional(cov, cells, best[k]) for k, cells in methods.items()}
    rng = np.random.default_rng(SEED + 712)
    summaries = []
    profiles = []
    for rnd, g in selected.groupby("rnd"):
        ids, x = observations(g)
        other, latent = observations(final[final.seq_hash.isin(ids)])
        require(ids.equals(other), "Round-5 measurements not aligned")
        y = ndtr(latent[:, :8])
        noise = rng.standard_normal((len(x), DRAWS, 8))
        for method in [*methods, "unconditional"]:
            if method == "unconditional":
                sim = ndtr(noise)
            else:
                sim = sample(models[method], x[:, methods[method]], noise)
            central = sim.mean(axis=1)
            low, high = np.quantile(sim, [0.05, 0.95], axis=1)
            covered = (low <= y) & (y <= high)
            for scope, cols in [("all_eight", list(range(8))), ("five_other", extra)]:
                e = energy(y[:, cols], sim[:, :, cols]).mean()
                summaries.append(
                    [
                        rnd,
                        len(ids),
                        method,
                        best.get(method),
                        scope,
                        e,
                        np.abs(y[:, cols] - central[:, cols]).mean(),
                        covered[:, cols].mean(),
                        (high[:, cols] - low[:, cols]).mean(),
                    ]
                )
            if method == "selected":
                for i, key in enumerate(ids):
                    for j in range(8):
                        profiles.append(
                            [
                                rnd,
                                key,
                                label((j,)),
                                j in p,
                                low[i, j],
                                central[i, j],
                                high[i, j],
                                y[i, j],
                            ]
                        )
    save(trace, out, "simulation_tuning")
    save(
        pd.DataFrame(
            summaries,
            columns=[
                "round",
                "n",
                "model",
                "shrinkage",
                "scope",
                "energy",
                "mae",
                "coverage_90",
                "width_90",
            ],
        ),
        out,
        "simulation_evaluation",
    )
    save(
        pd.DataFrame(
            profiles,
            columns=[
                "round",
                "seq_hash",
                "target",
                "in_early_screen",
                "q05",
                "simulated_mean",
                "q95",
                "observed_midrank",
            ],
        ),
        out,
        "simulation_profiles",
    )
