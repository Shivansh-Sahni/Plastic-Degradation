"""Evaluate feature sets across historical holdouts and grouped folds."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.stats import ks_2samp
from sklearn.compose import ColumnTransformer
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit, StratifiedGroupKFold, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from .dataset import load_training

TAXONOMY = ["Phylum", "Class", "Order", "Family"]
FEATURES = ["Sequence", "Sequence Length", *TAXONOMY]


def _bootstrap_ci(y: np.ndarray, p: np.ndarray, metric, seed: int = 42) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(250):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2:
            continue
        values.append(metric(y[idx], p[idx]))
    return tuple(np.quantile(values, [0.025, 0.975]))


def _metrics(y: np.ndarray, pred: np.ndarray, prob: np.ndarray) -> dict[str, float | int]:
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    auc_lo, auc_hi = _bootstrap_ci(y, prob, roc_auc_score)
    f1_lo, f1_hi = _bootstrap_ci(y, pred, f1_score)
    return {
        "n_test": len(y),
        "positive_prevalence": y.mean(),
        "accuracy": accuracy_score(y, pred),
        "balanced_accuracy": balanced_accuracy_score(y, pred),
        "precision": precision_score(y, pred, zero_division=0),
        "recall_sensitivity": recall_score(y, pred, zero_division=0),
        "specificity": tn / (tn + fp) if tn + fp else np.nan,
        "f1": f1_score(y, pred, zero_division=0),
        "mcc": matthews_corrcoef(y, pred),
        "auroc": roc_auc_score(y, prob),
        "auroc_ci_low": auc_lo,
        "auroc_ci_high": auc_hi,
        "auprc": average_precision_score(y, prob),
        "brier": brier_score_loss(y, prob),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
        "f1_ci_low": f1_lo,
        "f1_ci_high": f1_hi,
    }


def _splits(df: pd.DataFrame):
    idx = np.arange(len(df))
    train, test = train_test_split(idx, test_size=0.2, random_state=42, stratify=df["Degradation"])
    yield "stratified_random", train, test
    for name, groups in [
        ("exact_sequence_grouped", df["Sequence"]),
        ("organism_grouped", df["Organism"].fillna("<missing>")),
        ("taxonomic_family_grouped", df["Family"].fillna("<missing>")),
    ]:
        splitter = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=42)
        train, test = next(splitter.split(idx, df["Degradation"], groups))
        yield name, train, test


def _pipeline(feature_set: str) -> tuple[Pipeline, list[str]]:
    sequence = TfidfVectorizer(
        analyzer="char",
        ngram_range=(2, 4),
        min_df=2,
        max_features=60_000,
        sublinear_tf=True,
        dtype=np.float32,
    )
    taxonomy = Pipeline(
        [
            ("impute", SimpleImputer(strategy="constant", fill_value="<missing>")),
            ("encode", OneHotEncoder(handle_unknown="ignore", dtype=np.float32)),
        ]
    )
    length = Pipeline(
        [
            ("impute", SimpleImputer(strategy="median")),
            ("scale", StandardScaler()),
        ]
    )
    if feature_set == "length_only":
        preprocessor, columns = (
            ColumnTransformer([("length", length, ["Sequence Length"])]),
            ["Sequence Length"],
        )
    elif feature_set == "taxonomy_length":
        preprocessor, columns = (
            ColumnTransformer(
                [("taxonomy", taxonomy, TAXONOMY), ("length", length, ["Sequence Length"])]
            ),
            [*TAXONOMY, "Sequence Length"],
        )
    elif feature_set == "sequence":
        preprocessor, columns = (
            ColumnTransformer([("sequence", sequence, "Sequence")]),
            ["Sequence"],
        )
    else:
        preprocessor, columns = (
            ColumnTransformer(
                [
                    ("sequence", sequence, "Sequence"),
                    ("taxonomy", taxonomy, TAXONOMY),
                    ("length", length, ["Sequence Length"]),
                ]
            ),
            FEATURES,
        )
    model = LogisticRegression(max_iter=400, solver="liblinear", random_state=42)
    return Pipeline([("features", preprocessor), ("model", model)]), columns


def evaluate_models(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for split_name, train, test in _splits(df):
        for feature_set in ["length_only", "taxonomy_length", "sequence", "combined"]:
            pipeline, columns = _pipeline(feature_set)
            pipeline.fit(df.iloc[train][columns], df.iloc[train]["Degradation"])
            prob = pipeline.predict_proba(df.iloc[test][columns])[:, 1]
            pred = (prob >= 0.5).astype(int)
            row = {
                "split": split_name,
                "model": "logistic_regression",
                "features": feature_set,
                "n_train": len(train),
            }
            row.update(_metrics(df.iloc[test]["Degradation"].to_numpy(), pred, prob))
            rows.append(row)
    train, test = train_test_split(
        np.arange(len(df)), test_size=0.2, random_state=42, stratify=df["Degradation"]
    )
    pipeline, columns = _pipeline("combined")
    shuffled = df.iloc[train]["Degradation"].sample(frac=1, random_state=42).to_numpy()
    pipeline.fit(df.iloc[train][columns], shuffled)
    probability = pipeline.predict_proba(df.iloc[test][columns])[:, 1]
    prediction = (probability >= 0.5).astype(int)
    row = {
        "split": "permuted_label_sanity_check",
        "model": "logistic_regression",
        "features": "combined",
        "n_train": len(train),
    }
    row.update(_metrics(df.iloc[test]["Degradation"].to_numpy(), prediction, probability))
    rows.append(row)
    return pd.DataFrame(rows)


def dataset_summary(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    rows = []
    for label, part in df.groupby("Degradation"):
        lengths = part["Sequence Length"]
        rows.append(
            {
                "label": int(label),
                "rows": len(part),
                "unique_sequences": part["Sequence"].nunique(),
                "length_mean": lengths.mean(),
                "length_sd": lengths.std(),
                "length_median": lengths.median(),
                "length_q1": lengths.quantile(0.25),
                "length_q3": lengths.quantile(0.75),
                "plastic_present": part["Plastic"].notna().sum(),
                "missing_any_taxonomy": part[TAXONOMY].isna().any(axis=1).sum(),
            }
        )
    groups = df.groupby("Sequence")["Degradation"].agg(["size", "nunique"])
    rows.append(
        {
            "label": "all",
            "rows": len(df),
            "unique_sequences": df["Sequence"].nunique(),
            "length_mean": df["Sequence Length"].mean(),
            "length_sd": df["Sequence Length"].std(),
            "length_median": df["Sequence Length"].median(),
            "length_q1": df["Sequence Length"].quantile(0.25),
            "length_q3": df["Sequence Length"].quantile(0.75),
            "plastic_present": df["Plastic"].notna().sum(),
            "missing_any_taxonomy": df[TAXONOMY].isna().any(axis=1).sum(),
            "duplicate_sequence_groups": int((groups["size"] > 1).sum()),
            "conflicting_label_groups": int((groups["nunique"] > 1).sum()),
        }
    )
    tax_rows = []
    for column in TAXONOMY:
        for value, count in df[column].fillna("<missing>").value_counts().head(15).items():
            tax_rows.append({"rank": column, "taxon": value, "count": count})
    plastics = (
        df.loc[df["Plastic"].notna(), "Plastic"]
        .str.split()
        .explode()
        .value_counts()
        .rename_axis("plastic")
        .reset_index(name="records")
    )
    return pd.DataFrame(rows), pd.DataFrame(tax_rows), plastics


def grouped_cv(data: pd.DataFrame) -> pd.DataFrame:
    rows = []
    groupings = {
        "exact_sequence": data["Sequence"],
        "taxonomic_family": data["Family"].fillna("<missing>"),
    }
    for group_name, groups in groupings.items():
        cv = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=42)
        for feature_set in ["taxonomy_length", "sequence", "combined"]:
            for fold, (train, test) in enumerate(cv.split(data, data.Degradation, groups), start=1):
                model, columns = _pipeline(feature_set)
                model.fit(data.iloc[train][columns], data.iloc[train].Degradation)
                probability = model.predict_proba(data.iloc[test][columns])[:, 1]
                prediction = (probability >= 0.5).astype(int)
                truth = data.iloc[test].Degradation.to_numpy()
                rows.append(
                    {
                        "grouping": group_name,
                        "features": feature_set,
                        "fold": fold,
                        "n_train": len(train),
                        "n_test": len(test),
                        "test_positive_prevalence": truth.mean(),
                        "balanced_accuracy": balanced_accuracy_score(truth, prediction),
                        "f1": f1_score(truth, prediction),
                        "mcc": matthews_corrcoef(truth, prediction),
                        "auroc": roc_auc_score(truth, probability),
                    }
                )
    return pd.DataFrame(rows)


def run(data_path: Path, out: Path) -> None:
    df = load_training(data_path)
    out.mkdir(parents=True, exist_ok=True)
    summary, taxonomy, plastics = dataset_summary(df)
    print("Evaluating holdouts and shuffled-label control", flush=True)
    models = evaluate_models(df)
    print("Evaluating grouped folds", flush=True)
    cv = grouped_cv(df)
    aggregate = (
        cv.groupby(["grouping", "features"])[["balanced_accuracy", "f1", "mcc", "auroc"]]
        .agg(["mean", "std"])
        .reset_index()
    )
    aggregate.columns = ["_".join(filter(None, col)) for col in aggregate.columns]
    outputs = {
        "dataset_summary.csv": summary,
        "taxonomy_top15.csv": taxonomy,
        "plastic_label_counts.csv": plastics,
        "model_evaluation.csv": models,
        "grouped_cross_validation.csv": cv,
        "grouped_cross_validation_summary.csv": aggregate,
    }
    for name, table in outputs.items():
        table.to_csv(out / name, index=False)
    ks = ks_2samp(
        df.loc[df.Degradation == 0, "Sequence Length"],
        df.loc[df.Degradation == 1, "Sequence Length"],
    )
    metadata = {
        "rows": len(df),
        "positive": int(df.Degradation.sum()),
        "sequence_length_ks_statistic": float(ks.statistic),
        "sequence_length_ks_pvalue": float(ks.pvalue),
        "evaluation_seed": 42,
        "bootstrap_replicates": 250,
        "input_sha256": hashlib.sha256(data_path.read_bytes()).hexdigest(),
        "versions": {
            "python": __import__("sys").version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "scikit_learn": sklearn.__version__,
        },
        "note": "Exact-sequence and organism grouping are leakage stress tests, not homology-clustered validation.",
    }
    (out / "analysis_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/processed/complete_data.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("runs/baselines"))
    args = parser.parse_args()
    run(args.data, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
