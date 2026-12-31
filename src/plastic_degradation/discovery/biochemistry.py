"""Measure transferable chemical patterns in the two published PET panels."""

import re

import numpy as np
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.stats import rankdata
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from ..pet.designs import SETTINGS
from ..pet.inputs import digest, require, save
from ..pet.ranking import SEED, tau

SURFACE = ["sasa_A2", "aromatic_share", "charged_share", "apolar_share"]
LOCAL = ["near_His_A", "ser_OG_sasa_A2", "local_n", "local_aromatic_A2"]


def describe(seq):
    require(bool(re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", seq)), "Noncanonical residue")
    model = ProteinAnalysis(seq)
    fractions = {
        k: sum(seq.count(a) for a in chars) / len(seq)
        for k, chars in [
            ("aromatic", "FWY"),
            ("basic", "KR"),
            ("acidic", "DE"),
            ("polar", "STNQ"),
            ("proline", "P"),
            ("glycine", "G"),
            ("cysteine", "C"),
        ]
    }
    return dict(
        length=len(seq),
        **fractions,
        pI=model.isoelectric_point(),
        mean_hydropathy=model.gravy(),
        motif_count=len(re.findall("(?=G.S.G)", seq)),
    )


def blocked_patterns(features, y, groups, draws=1999):
    """Within-group centered ranks. Reuse permutations across all features."""
    # Complete cases across the entire family ensure each shuffle has one common sample.
    keep = features.notna().all(axis=1).to_numpy()
    x = features.to_numpy()[keep]
    y = y[keep]
    groups = groups[keep]
    idx = [np.flatnonzero(groups == k) for k in sorted(set(groups))]

    def centered(z):
        z = rankdata(z, axis=0)
        for ii in idx:
            z[ii] -= z[ii].mean(axis=0)
        return z / np.maximum(np.linalg.norm(z, axis=0), 1e-12)

    x = centered(x)
    y = centered(y)
    observed = y @ x
    rng = np.random.default_rng(SEED + 422)
    null = np.tile(y, (draws, 1))
    for ii in idx:
        null[:, ii] = rng.permuted(null[:, ii], axis=1)
    vals = np.abs(null @ x)
    threshold = np.abs(observed) - 1e-12
    return pd.DataFrame(
        {
            "feature": features.columns,
            "n": len(x),
            "groups": len(idx),
            "rank_residual_r": observed,
            "permutations": draws,
            "raw_p": (1 + (vals >= threshold).sum(axis=0)) / (1 + draws),
            "family_p": (1 + (vals.max(axis=1)[:, None] >= threshold).sum(axis=0)) / (1 + draws),
        }
    )


def predict(features, y, splits, cap=None):
    pred = np.full(len(y), np.nan)
    for train, test in splits:
        require(len(train) > 1 and not np.intersect1d(train, test).size, "Invalid split")
        if features is None:
            pred[test] = y[train].mean()
        else:
            x = np.asarray(features, float)
            model = make_pipeline(
                SimpleImputer(strategy="median", add_indicator=True),
                StandardScaler(),
                Ridge(alpha=10.0, solver="cholesky"),
            )
            pred[test] = model.fit(x[train], y[train]).predict(x[test])
    require(np.isfinite(pred).all(), "Missing out-of-fold score")
    return np.clip(pred, 0, cap)


def film_breadth(src, seq, film, out):
    f = film[film.enzyme.str.fullmatch(r"\d{3}")]
    s = pd.read_csv(src / "features/structure_features.csv", dtype={"enzyme": str})
    s = s[s.model.eq(0) & s.substring_offset.ge(0) & s.enzyme.isin(f.enzyme)].set_index("enzyme")
    require(
        len(s) == 50 and all(seq[k].endswith("LEHHHHHH") for k in s.index),
        "Model/construct mapping changed",
    )
    chem = pd.DataFrame.from_dict({k: describe(seq[k][:-8]) for k in s.index}, orient="index")
    features = chem.join(s[SURFACE + LOCAL])
    features.index.name = "enzyme"
    y = f.mg_L.gt(0).groupby(f.enzyme).sum().loc[s.index].to_numpy(float)
    groups = s.index.str[0].to_numpy()
    splits = list(LeaveOneGroupOut().split(chem, groups=groups))
    patterns = blocked_patterns(features, y, groups)
    save(patterns, out, "film_patterns")
    pred = features.copy()
    pred["group"] = groups
    pred["positive_cells"] = y
    scores = []
    for name, x in [
        ("mean", None),
        ("length", chem[["length"]]),
        ("chemistry", chem),
        ("surface", s[SURFACE]),
        ("local", s[LOCAL]),
        ("combined", features),
    ]:
        p = predict(x, y, splits, 30)
        pred["pred_" + name] = p
        for group, ii in [("all", np.arange(len(y))), *[(groups[t[0]], t) for _, t in splits]]:
            scores.append(
                [
                    name,
                    group,
                    len(ii),
                    mean_absolute_error(y[ii], p[ii]),
                    tau(y[ii], p[ii]),
                    r2_score(y[ii], p[ii]) if np.ptp(y[ii]) else None,
                ]
            )
    save(pred.reset_index(), out, "film_features")
    save(
        pd.DataFrame(scores, columns=["model", "test_group", "n", "mae", "tau", "r2"]),
        out,
        "film_breadth",
    )
    xray = pd.read_csv(src / "features/xray_check.csv", dtype={"enzyme": str}).set_index("enzyme")
    aligned = s.loc[xray.index]
    rows = []
    for col in SURFACE + LOCAL + ["common_" + k for k in SURFACE]:
        if col.startswith("common_"):
            a, b = xray["model_" + col], xray["crystal_" + col]
        else:
            a, b = aligned[col], xray[col]
        rows.append([col, len(a), abs(a - b).median(), abs(a - b).max(), tau(a, b)])
    save(
        pd.DataFrame(
            rows,
            columns=[
                "descriptor",
                "n",
                "median_abs_difference",
                "max_abs_difference",
                "tau_model_crystal",
            ],
        ),
        out,
        "structure_agreement",
    )


def family_splits(ids, groups, protein, purge):
    # All members share one scaffold and length. Direct mismatches give an aligned distance.
    aa = np.array([list(s) for s in protein])
    d = np.mean(aa[:, None, :] != aa[None, :, :], axis=2)
    splits = []
    rows = []
    for train, test in LeaveOneGroupOut().split(aa, groups=groups):
        if purge:
            train = train[d[np.ix_(train, test)].min(1) > 0.10]
        require(len(train) > 0 and not set(groups[train]) & set(groups[test]), "Parent overlap")
        near = d[np.ix_(test, train)].min(1)
        require(near.min() > 0 and (not purge or near.min() > 0.10), "Close relative not excluded")
        splits.append((train, test))
        rows.extend([ids[t], groups[t], len(train), 1 - m] for t, m in zip(test, near, strict=True))
    return splits, rows


def designs(src, meta, assays, out):
    meta = meta[meta.complete].set_index("sample_id").sort_index()
    d = pd.read_excel(src / "norton_baker.xlsx", "designs")
    protein = d.loc[d.rnd.eq("RND5")].set_index("sample_id").loc[meta.index].aa
    require(
        protein.str.len().eq(261).all() and protein.map(digest).equals(meta.seq_hash),
        "Final construct mismatch",
    )
    esm = pd.read_csv(src / "features/design_scores.csv").set_index("sample_id").loc[meta.index]
    chem = pd.DataFrame([describe(v) for v in protein], index=meta.index)
    z = chem.join(esm).join(meta[["contains_iccg"]])
    save(z.reset_index(), out, "design_features")
    v = assays[assays.rnd.eq("RND5") & assays.sample_id.isin(meta.index)]
    wide = v.pivot_table(index="sample_id", columns=["material", "temp", "ph"], values="activity")
    wide = np.log1p(wide.loc[meta.index])
    rows = []
    details = []
    fold_rows = []
    splits_by_purge = {}
    for purge in (False, True):
        splits, audit = family_splits(meta.index, meta.parent.to_numpy(), protein, purge)
        split = "parent_plus_identity" if purge else "parent"
        splits_by_purge[purge] = splits
        fold_rows.extend([[split, *r] for r in audit])
        for t, h in SETTINGS:
            y = wide[("C", t, h)].to_numpy()
            film = wide[[("F", t, h)]].to_numpy()
            features = [
                ("mean", None),
                ("mutation_count", esm[["substitutions"]]),
                ("language_score", esm[["esm_per_substitution"]]),
                ("chemistry", chem),
                ("sequence_all", z),
                ("film", film),
                ("film_sequence", np.c_[film, z]),
            ]
            for name, x in features:
                p = predict(x, y, splits)
                mae = mean_absolute_error(y, p)
                rows.append([split, t, h, name, len(y), mae, r2_score(y, p), tau(y, p)])
                details.extend(
                    [split, t, h, name, k, a, b] for k, a, b in zip(meta.index, y, p, strict=True)
                )
    from .sensitivity import size_control

    size_control(splits_by_purge[False], splits_by_purge[True], wide, z, SETTINGS, out)
    per = pd.DataFrame(rows, columns=["split", "temp", "ph", "model", "n", "mae", "r2", "tau"])
    save(per, out, "design_conditions")
    save(
        per.groupby(["split", "model"], as_index=False)[["mae", "r2", "tau"]].mean(),
        out,
        "design_summary",
    )
    save(
        pd.DataFrame(
            details,
            columns=["split", "temp", "ph", "model", "sample_id", "log1p_powder", "prediction"],
        ),
        out,
        "design_predictions",
    )
    save(
        pd.DataFrame(
            fold_rows, columns=["split", "sample_id", "parent", "train_n", "closest_identity"]
        ),
        out,
        "design_folds",
    )
