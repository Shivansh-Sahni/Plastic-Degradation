"""Generate, refine and challenge small panels of already measured assay settings."""

from collections import Counter
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from ..pet.designs import SETTINGS, early_panel
from ..pet.inputs import require, save
from ..pet.ranking import SEED, choice

CELLS = [(m, t, h) for m in ("C", "F") for t, h in SETTINGS]
PANELS = [p for k in range(1, 4) for p in combinations(range(16), k)]
INDEX = {p: i for i, p in enumerate(PANELS)}
MASK = np.array([[int(i in p) for p in PANELS] for i in range(16)])
SIZES = MASK.sum(axis=0)
BUDGETS = (1, 2, 3)


def label(panel):
    return "|".join(f"{m}{t}_{h:.1f}" for m, t, h in (CELLS[i] for i in panel))


def split(meta, assays):
    prior = assays.loc[assays.rnd.isin(["RND2", "RND3", "RND4"])]
    full = prior.loc[prior.groupby(["rnd", "sample_id"]).seq_hash.transform("size").eq(32)]
    training = full.loc[~full.seq_hash.isin(meta.seq_hash)].copy()
    selected = early_panel(assays, meta[meta.complete])
    require(
        training.seq_hash.nunique() * 32 == len(training) == 191 * 32,
        "Duplicate or missing discovery measurement",
    )
    require(
        selected.seq_hash.nunique() == 58 and not set(training.seq_hash) & set(meta.seq_hash),
        "Discovery and reassay must be sequence disjoint",
    )
    return training, selected


def ranks(g, rep=None):
    d = g if rep is None else g[g.replicate == rep]
    w = d.pivot_table(index="seq_hash", columns=["material", "temp", "ph"], values="activity")
    w = w.reindex(columns=pd.MultiIndex.from_tuples(CELLS)).sort_index()
    require(w.notna().all().all(), "Partial profile")
    return w, rankdata(w.to_numpy(), axis=0)


def correlation(x, y, weights=None):
    """Pearson correlation per column. Constant screens have no discriminating power."""
    if weights is None:
        weights = np.ones(len(y))
    w = weights / weights.sum()
    xc = x - w @ x
    yc = y - w @ y
    den = np.sqrt((w @ np.square(xc)) * (w @ np.square(yc)))
    return np.divide((w * yc) @ xc, den, out=np.zeros(x.shape[1]), where=den > 1e-12)


def paired_ranks(group):
    a, b = [ranks(group, i)[1] for i in (1, 2)]
    return [(a @ MASK, b[:, :8].mean(1)), (b @ MASK, a[:, :8].mean(1))]


def score(pairs, weights=None):
    return np.mean([correlation(x, y, weights) for x, y in pairs], axis=0)


def refine(values):
    """Forward expansion with recursive exchanges. Certify each budget by enumeration."""
    require(np.shape(values) == (len(PANELS),) and np.isfinite(values).all(), "Bad scores")
    history = []

    def metric(p):
        return round(float(values[INDEX[p]]), 12)

    def best(pool):
        return min(pool, key=lambda x: (-metric(x), x))

    def exchange(panel):
        pool = [
            tuple(sorted((*set(panel).difference([old]), new)))
            for old in panel
            for new in range(16)
            if new not in panel
        ]
        winner = best(pool)
        if metric(winner) <= metric(panel):
            history.append((len(panel), "stable", panel, metric(panel), len(pool)))
            return panel
        history.append((len(panel), "exchange", winner, metric(winner), len(pool)))
        return exchange(winner)

    winners = {}
    current = ()
    for k in BUDGETS:
        pool = [tuple(sorted((*current, i))) for i in range(16) if i not in current]
        current = best(pool)
        history.append((k, "expand", current, metric(current), len(pool)))
        local = exchange(current)
        all_k = [p for p in PANELS if len(p) == k]
        current = best(all_k)
        history.append(
            (
                k,
                "certificate" if metric(local) == metric(current) else "repair",
                current,
                metric(current),
                len(all_k),
            )
        )
        winners[k] = current
    return winners, history


def stress(profiles, draws=500):
    """Simulate alternative weights on intact training profiles, keeping observed ranks fixed."""
    rng = np.random.default_rng(SEED + 217)
    rows = []
    for _ in range(draws):
        vals = np.min(
            [score(pairs, rng.exponential(size=len(pairs[0][1]))) for pairs in profiles.values()],
            axis=0,
        )
        rows.append(vals)
    simulated = np.array(rows)
    counts = Counter()
    for k in BUDGETS:
        ids = np.flatnonzero(SIZES == k)
        counts.update(ids[np.argmax(np.round(simulated[:, ids], 12), axis=1)].tolist())
    return pd.DataFrame(
        {
            "panel": [label(p) for p in PANELS],
            "budget": SIZES,
            "simulated_wins": [counts[i] for i in range(len(PANELS))],
            "draws": draws,
            "q05": np.quantile(simulated, 0.05, axis=0),
            "median": np.median(simulated, axis=0),
            "q95": np.quantile(simulated, 0.95, axis=0),
        }
    )


def train(training, excluded_parents):
    """The selection interface accepts no later activity table."""
    profiles = {r: paired_ranks(g) for r, g in training.groupby("rnd")}
    all_rounds = {r: score(block) for r, block in profiles.items()}
    purged = training.loc[~training.parent.isin(excluded_parents)]
    require(
        purged.seq_hash.nunique() == 53 and purged.rnd.nunique() == 2, "Parent exclusion changed"
    )
    alternative = {r: score(paired_ranks(g)) for r, g in purged.groupby("rnd")}
    histories = []
    fits = []
    frozen = {}
    for mode in ["all", "purged", *all_rounds]:
        source = alternative if mode == "purged" else all_rounds
        obj = np.min([v for r, v in source.items() if r != mode], axis=0)
        chosen, history = refine(obj)
        for i, (k, step, p, v, n) in enumerate(history):
            histories.append([mode, i + 1, k, step, label(p), v, n])
        for k, p in chosen.items():
            v = all_rounds.get(mode, None)
            fits.append(
                [
                    mode,
                    k,
                    label(p),
                    obj[INDEX[p]],
                    v[INDEX[p]] if v is not None else None,
                    np.median(v[SIZES == k]) if v is not None else None,
                ]
            )
        frozen[mode] = chosen
    traces = pd.DataFrame(
        histories,
        columns=["fit", "iteration", "budget", "operation", "panel", "worst_round_r", "neighbors"],
    )
    cv = pd.DataFrame(
        fits,
        columns=[
            "fit",
            "budget",
            "panel",
            "worst_round_r",
            "held_out_r",
            "held_out_median_same_budget",
        ],
    )
    candidates = stress(profiles)
    for r, v in all_rounds.items():
        candidates[r] = v
    candidates["worst_round_r"] = np.min(list(all_rounds.values()), axis=0)
    return frozen, traces, cv, candidates


def evaluate(frozen, selected, final):
    rows = []
    choices = []
    all_refs = []
    for rnd, g in selected.groupby("rnd"):
        earlier, x = ranks(g)
        later, y = ranks(final[final.seq_hash.isin(earlier.index)])
        require(earlier.index.equals(later.index), "Misaligned reassay")
        target = (y[:, :8].mean(1) - 1) / (len(y) - 1)
        labels = g.drop_duplicates("seq_hash").set_index("seq_hash").loc[earlier.index].sample_id
        # All unselected panels supply a reference distribution, never a new winner.
        summed = x @ MASK
        ref = correlation(summed, target)
        all_refs.append(ref)
        views = [
            (m, k, p)
            for m, panels in frozen.items()
            if m in ("all", "purged")
            for k, p in panels.items()
        ]
        views.extend([("full_powder", 8, tuple(range(8))), ("full_film", 8, tuple(range(8, 16)))])
        for mode, k, p in views:
            proxy = x[:, p].sum(axis=1)
            r = correlation(proxy[:, None], target)[0]
            cut = proxy == proxy.max()
            for advance in (1, 3):
                best = choice(proxy, target, advance)
                chance = choice(np.zeros(len(y)), target, advance)
                rows.append(
                    [
                        rnd,
                        len(y),
                        mode,
                        k,
                        label(p),
                        advance,
                        r,
                        np.median(ref[SIZES == k]) if k <= 3 else None,
                        best,
                        chance,
                        target.max(),
                        int(cut.sum()),
                    ]
                )
            for i in np.flatnonzero(cut):
                choices.append([rnd, mode, k, label(p), labels.iloc[i], target[i], int(cut.sum())])
    results = pd.DataFrame(
        rows,
        columns=[
            "round",
            "n",
            "fit",
            "budget",
            "panel",
            "advance",
            "rank_composite_r",
            "median_panel_r",
            "expected_best_percentile",
            "random_best_percentile",
            "best_available_percentile",
            "tied_leaders",
        ],
    )
    audit = pd.DataFrame(
        choices,
        columns=[
            "round",
            "fit",
            "budget",
            "panel",
            "earlier_id",
            "later_powder_percentile",
            "tied_leaders",
        ],
    )
    reference = np.mean(all_refs, axis=0)
    summary = []
    for (m, k), g in results[results.advance.eq(1)].groupby(["fit", "budget"]):
        v = reference[SIZES == k]
        avg = g.rank_composite_r.mean()
        summary.append(
            [
                m,
                k,
                g.panel.iloc[0],
                avg,
                np.median(v) if len(v) else None,
                (v > avg + 1e-10).sum() if len(v) else None,
                len(v),
                g.expected_best_percentile.mean(),
                g.random_best_percentile.mean(),
            ]
        )
    return (
        results,
        audit,
        pd.DataFrame(
            summary,
            columns=[
                "fit",
                "budget",
                "panel",
                "mean_r",
                "median_panel_mean_r",
                "panels_higher",
                "possible_panels",
                "mean_selected_percentile",
                "mean_random_percentile",
            ],
        ),
    )


def run(meta, assays, out):
    training, selected = split(meta, assays)
    frozen, traces, cv, candidates = train(training, set(meta.parent))
    final = assays[assays.rnd.eq("RND5")]
    detail, audit, overview = evaluate(frozen, selected, final)
    from . import simulate
    from .sensitivity import parent_weights

    simulate.evaluate(training, frozen, selected, final, out)

    parent_weights(frozen, selected, final, out)
    challenges(frozen, selected, final, meta, out)
    for name, table in [
        ("trace", traces),
        ("validation", cv),
        ("space", candidates),
        ("retest", detail),
        ("leaders", audit),
        ("summary", overview),
    ]:
        save(table, out, "screen_" + name)


def challenges(frozen, selected, final, meta, out):
    """Remove exactly matched target settings, then check other final profiles across wells."""
    p = frozen["all"][3]
    rest = [i for i in range(8) if i not in p]
    rows = []
    for rnd, g in selected.groupby("rnd"):
        a, x = ranks(g)
        b, y = ranks(final[final.seq_hash.isin(a.index)])
        require(a.index.equals(b.index), "Unmatched target")
        rows.append(
            [
                rnd,
                len(a),
                "later_remaining_settings",
                len(rest),
                correlation(x[:, p].sum(1, keepdims=True), y[:, rest].mean(1))[0],
            ]
        )
    ids = set(meta[meta.complete].seq_hash) - set(selected.seq_hash)
    alt = final[final.seq_hash.isin(ids)]
    require(len(ids) == 23, "Unexpected additional profiles")
    for rep in (1, 2):
        a, x = ranks(alt, rep)
        b, y = ranks(alt, 3 - rep)
        require(a.index.equals(b.index), "Unmatched well")
        for indices in (range(8), rest):
            rows.append(
                [
                    "RND5",
                    len(a),
                    f"well_{rep}_to_{3 - rep}",
                    len(indices),
                    correlation(x[:, p].sum(1, keepdims=True), y[:, indices].mean(1))[0],
                ]
            )
    save(
        pd.DataFrame(rows, columns=["round", "n", "test", "target_settings", "r"]),
        out,
        "screen_challenges",
    )
