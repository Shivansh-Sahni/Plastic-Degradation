"""Secondary analyses. Distinguish source-label discrimination from assay prediction."""

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, r2_score, roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .inputs import require, save
from .ranking import cube, profile, tau


def film_models(src, film, seq, out):
    # Number of conditions with reported nonzero product, independent of other enzyme scores.
    cand = film[film.enzyme.str.fullmatch(r"\d{3}")].copy()
    counts = cand.groupby("enzyme").mg_L.agg(lambda y: (y > 0).sum()).rename("positive_cells")
    n30 = (
        cand[cand.temp == 30]
        .groupby("enzyme")
        .mg_L.agg(lambda y: (y > 0).sum())
        .rename("positive_30C")
    )
    ids = counts.index
    source = (
        pd.read_csv(src / "features/source_scores.csv", dtype={"enzyme": str})
        .set_index("enzyme")
        .loc[ids]
    )
    emb = (
        pd.read_csv(src / "features/film_embeddings.csv", dtype={"enzyme": str})
        .set_index("enzyme")
        .loc[ids]
    )
    excluded = pd.read_csv(src / "features/withheld.csv")
    require(
        len(emb) == 51 and emb.shape[1] == 320 and len(excluded) == 68, "Feature panel mismatch"
    )
    require(not excluded.sequence_sha256.duplicated().any(), "Duplicate withheld sequence")
    outdata = source.join(counts).join(n30)
    groups = ids.str[0].to_numpy()
    outdata["group"] = groups
    outdata["length"] = [len(seq[i]) for i in ids]
    aa = np.array([[seq[i].count(a) / len(seq[i]) for a in "ACDEFGHIKLMNPQRSTVWY"] for i in ids])
    scores = []
    for endpoint in ["positive_cells", "positive_30C"]:
        y = outdata[endpoint].values.astype(float)
        result = {"historical_source_score": outdata.source_score.values}
        splits = list(LeaveOneGroupOut().split(aa, y, groups))
        for name, x in [
            ("training_mean", None),
            ("length", outdata[["length"]].values),
            ("composition", aa),
            ("ESM2_8M", emb.values),
        ]:
            p = np.full(len(y), np.nan)
            for train, test in splits:
                if x is None:
                    p[test] = y[train].mean()
                else:
                    model = make_pipeline(StandardScaler(), Ridge(alpha=10.0))
                    pred = model.fit(x[train], y[train]).predict(x[test])
                    p[test] = np.clip(pred, 0, 30 if endpoint == "positive_cells" else 6)
            require(np.isfinite(p).all(), "Missing held-out prediction")
            outdata[endpoint + "_" + name] = p
            result[name] = p
        for method, v in result.items():
            trained = method != "historical_source_score"
            scores.append(
                [
                    endpoint,
                    method,
                    len(y),
                    int((y > 0).sum()),
                    tau(v, y),
                    roc_auc_score(y > 0, v),
                    mean_absolute_error(y, v) if trained else None,
                    r2_score(y, v) if trained else None,
                ]
            )
    save(outdata.reset_index(), out, "film_predictions")
    save(
        pd.DataFrame(
            scores,
            columns=["endpoint", "method", "n", "nonzero", "tau_b", "nonzero_auc", "mae", "r2"],
        ),
        out,
        "film_models",
    )


def structures(src, panel, out):
    feat = pd.read_csv(src / "features/structure_features.csv", dtype={"enzyme": str})
    require(len(feat) == 146 and len(feat[feat.model == 0]) == 74, "Unexpected structure panel")
    ids, x = cube(panel[panel.enzyme.ne("204")])
    ranks = profile(ids, x)
    # Exclude unmatched full-length model 717 and control without an AF structure.
    models = feat[feat.enzyme.isin(ids) & feat.substring_offset.ge(0)]
    require(models.enzyme.nunique() == 16 and len(models) == 80, "Structural sample changed")
    fields = [
        "n",
        "sasa_A2",
        "aromatic_share",
        "charged_share",
        "apolar_share",
        "ser_OG_sasa_A2",
        "local_aromatic_A2",
    ]
    outdata = (
        models.groupby("enzyme")[fields]
        .mean()
        .join(ranks[ranks.scope == "all"].set_index("enzyme"))
    )
    save(outdata.reset_index(), out, "structural_panel")
    rows = []
    for scope in ["all", "30C"]:
        target = ranks[ranks.scope == scope].set_index("enzyme").F_minus_C
        for col in fields:
            frame = outdata[[col]].join(target).dropna()

            def corr(w, col=col):
                return spearmanr(w[col], w.F_minus_C).statistic

            vals = [corr(frame.drop(i)) for i in frame.index]
            by_model = [
                corr(g.set_index("enzyme")[[col]].join(target).dropna())
                for _, g in models.groupby("model")
            ]
            rows.append(
                [
                    scope,
                    col,
                    len(frame),
                    corr(frame),
                    min(vals),
                    max(vals),
                    min(by_model),
                    max(by_model),
                ]
            )
    save(
        pd.DataFrame(
            rows,
            columns=[
                "scope",
                "feature",
                "n",
                "rho",
                "omit_one_min",
                "omit_one_max",
                "model_min",
                "model_max",
            ],
        ),
        out,
        "structure_associations",
    )


def run(src, out, seq, film, panel):
    film_models(src, film, seq, out)
    structures(src, panel, out)
