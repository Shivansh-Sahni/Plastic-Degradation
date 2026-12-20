"""Run a leakage-resistant MMseqs2-clustered sequence benchmark."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import tempfile
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    precision_recall_curve,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline

from .dataset import load_training, validate_training


def sequence_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def write_unique_fasta(df: pd.DataFrame, path: Path) -> pd.DataFrame:
    validate_training(df)
    unique = df[["Sequence", "Degradation"]].drop_duplicates("Sequence").copy()
    unique["sequence_sha256"] = unique["Sequence"].map(sequence_hash)
    with path.open("w", encoding="ascii") as stream:
        for row in unique.itertuples(index=False):
            stream.write(f">{row.sequence_sha256}\n{row.Sequence}\n")
    return unique


def parse_cluster_tsv(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            representative, member = line.rstrip("\n").split("\t")[:2]
            if member in mapping and mapping[member] != representative:
                raise ValueError(f"Sequence {member} occurs in multiple clusters")
            mapping[member] = representative
    return mapping


def cluster_sequences(
    fasta: Path, threshold: float, work: Path
) -> tuple[dict[str, str], list[str]]:
    executable = shutil.which("mmseqs")
    if not executable:
        raise RuntimeError("MMseqs2 is required but `mmseqs` was not found")
    prefix = work / f"identity_{round(threshold * 100)}"
    command = [
        executable,
        "easy-cluster",
        str(fasta),
        str(prefix),
        str(work / f"tmp_{round(threshold * 100)}"),
        "--min-seq-id",
        str(threshold),
        "-c",
        "0.8",
        "--cov-mode",
        "0",
        "--cluster-mode",
        "1",
        "-s",
        "7.5",
        "--threads",
        "4",
    ]
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
    clusters = prefix.with_name(prefix.name + "_cluster.tsv")
    return parse_cluster_tsv(clusters), [
        "mmseqs",
        *[arg.replace(str(work), "<work>") for arg in command[1:]],
    ]


def make_pipeline(c: float = 1.0) -> Pipeline:
    return Pipeline(
        [
            (
                "features",
                TfidfVectorizer(
                    analyzer="char",
                    ngram_range=(2, 4),
                    min_df=2,
                    max_features=60_000,
                    sublinear_tf=True,
                    dtype=np.float32,
                ),
            ),
            (
                "model",
                LogisticRegression(
                    C=c,
                    max_iter=400,
                    solver="liblinear",
                    random_state=42,
                ),
            ),
        ]
    )


def calculate_metrics(y: np.ndarray, pred: np.ndarray, prob: np.ndarray) -> dict[str, float | int]:
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    pr_precision, pr_recall, _ = precision_recall_curve(y, prob)
    eligible = pr_recall[pr_precision >= 0.95]
    return {
        "n": len(y),
        "positive_prevalence": float(y.mean()),
        "accuracy": accuracy_score(y, pred),
        "balanced_accuracy": balanced_accuracy_score(y, pred),
        "precision": precision_score(y, pred, zero_division=0),
        "sensitivity": recall_score(y, pred, zero_division=0),
        "specificity": tn / (tn + fp),
        "f1": f1_score(y, pred, zero_division=0),
        "macro_f1": f1_score(y, pred, average="macro", zero_division=0),
        "sensitivity_at_95_precision": float(eligible.max()) if len(eligible) else 0.0,
        "mcc": matthews_corrcoef(y, pred),
        "auroc": roc_auc_score(y, prob),
        "auprc": average_precision_score(y, prob),
        "brier": brier_score_loss(y, prob),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }


def bootstrap_intervals(predictions: pd.DataFrame, replicates: int = 1000) -> dict[str, float]:
    rng = np.random.default_rng(42)
    y = predictions["label"].to_numpy()
    prob = predictions["probability"].to_numpy()
    pred = predictions["prediction"].to_numpy()
    functions = {
        "balanced_accuracy": lambda i: balanced_accuracy_score(y[i], pred[i]),
        "f1": lambda i: f1_score(y[i], pred[i], zero_division=0),
        "macro_f1": lambda i: f1_score(y[i], pred[i], average="macro", zero_division=0),
        "mcc": lambda i: matthews_corrcoef(y[i], pred[i]),
        "auroc": lambda i: roc_auc_score(y[i], prob[i]),
        "auprc": lambda i: average_precision_score(y[i], prob[i]),
        "brier": lambda i: brier_score_loss(y[i], prob[i]),
    }
    values = {name: [] for name in functions}
    for _ in range(replicates):
        index = rng.integers(0, len(y), len(y))
        if np.unique(y[index]).size < 2:
            continue
        for name, function in functions.items():
            values[name].append(function(index))
    result = {}
    for name, samples in values.items():
        low, high = np.quantile(samples, [0.025, 0.975])
        result[f"{name}_ci_low"] = float(low)
        result[f"{name}_ci_high"] = float(high)
    return result


def evaluate(
    unique: pd.DataFrame, groups: pd.Series, threshold: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    splitter = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=42)
    rows, predictions = [], []
    for fold, (train, test) in enumerate(
        splitter.split(unique["Sequence"], unique["Degradation"], groups), start=1
    ):
        inner = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=fold + 100)
        print(f"Identity {threshold:.0%}, outer fold {fold}/3", flush=True)
        inner_probabilities = {c: np.zeros(len(train)) for c in (0.1, 1.0, 10.0)}
        # Reuse features across C values only within a single training fold.
        training = unique.iloc[train]
        for fit, holdout in inner.split(
            training.Sequence, training.Degradation, groups.iloc[train]
        ):
            vectorizer = make_pipeline()["features"]
            x_fit = vectorizer.fit_transform(training.iloc[fit].Sequence)
            x_holdout = vectorizer.transform(training.iloc[holdout].Sequence)
            for c, probabilities in inner_probabilities.items():
                model = make_pipeline(c)["model"]
                model.fit(x_fit, training.iloc[fit].Degradation)
                probabilities[holdout] = model.predict_proba(x_holdout)[:, 1]
            del x_fit, x_holdout
        inner_labels = unique.iloc[train]["Degradation"].to_numpy()
        selected_c = max(
            inner_probabilities,
            key=lambda c: average_precision_score(inner_labels, inner_probabilities[c]),
        )
        selected_inner_prob = inner_probabilities[selected_c]
        threshold_grid = np.linspace(0.05, 0.95, 181)
        selected_threshold = max(
            threshold_grid,
            key=lambda cutoff: matthews_corrcoef(inner_labels, selected_inner_prob >= cutoff),
        )
        pipeline = make_pipeline(selected_c)
        pipeline.fit(unique.iloc[train]["Sequence"], unique.iloc[train]["Degradation"])
        prob = pipeline.predict_proba(unique.iloc[test]["Sequence"])[:, 1]
        pred = (prob >= selected_threshold).astype(int)
        row = {
            "identity_threshold": threshold,
            "fold": fold,
            "n_train": len(train),
            "n_test": len(test),
            "train_clusters": groups.iloc[train].nunique(),
            "test_clusters": groups.iloc[test].nunique(),
            "selected_c": selected_c,
            "selected_threshold": selected_threshold,
        }
        row.update(calculate_metrics(unique.iloc[test]["Degradation"].to_numpy(), pred, prob))
        rows.append(row)
        predictions.append(
            pd.DataFrame(
                {
                    "identity_threshold": threshold,
                    "fold": fold,
                    "sequence_sha256": unique.iloc[test]["sequence_sha256"].to_numpy(),
                    "cluster": groups.iloc[test].to_numpy(),
                    "label": unique.iloc[test]["Degradation"].to_numpy(),
                    "probability": prob,
                    "prediction": pred,
                }
            )
        )
    return pd.DataFrame(rows), pd.concat(predictions, ignore_index=True)


def run(data_path: Path, output_dir: Path, thresholds: list[float]) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    if (
        not thresholds
        or len(set(thresholds)) != len(thresholds)
        or any(not 0 < t <= 1 or round(t, 2) != t for t in thresholds)
    ):
        raise ValueError("Specify distinct identity fractions in (0, 1] at whole percentages")
    raw = load_training(data_path)
    commands, fold_tables, prediction_tables = [], [], []
    with tempfile.TemporaryDirectory(prefix="plastic_homology_") as directory:
        work = Path(directory)
        unique = write_unique_fasta(raw, work / "unique.fasta").reset_index(drop=True)
        assignments = unique[["sequence_sha256", "Degradation"]].copy()
        for threshold in thresholds:
            mapping, command = cluster_sequences(work / "unique.fasta", threshold, work)
            commands.append(command)
            groups = unique["sequence_sha256"].map(mapping)
            if groups.isna().any():
                raise ValueError(f"Missing cluster assignments at {threshold}")
            assignments[f"cluster_{round(threshold * 100)}"] = groups
            folds, predictions = evaluate(unique, groups, threshold)
            fold_tables.append(folds)
            prediction_tables.append(predictions)

    folds = pd.concat(fold_tables, ignore_index=True)
    predictions = pd.concat(prediction_tables, ignore_index=True)
    summaries = []
    for threshold, part in predictions.groupby("identity_threshold", sort=False):
        row = {
            "identity_threshold": threshold,
            "clusters": assignments[f"cluster_{round(threshold * 100)}"].nunique(),
        }
        row.update(
            calculate_metrics(
                part["label"].to_numpy(),
                part["prediction"].to_numpy(),
                part["probability"].to_numpy(),
            )
        )
        row.update(bootstrap_intervals(part))
        summaries.append(row)
    folds.to_csv(output_dir / "homology_benchmark_folds.csv", index=False)
    pd.DataFrame(summaries).to_csv(output_dir / "homology_benchmark_summary.csv", index=False)
    predictions.to_csv(output_dir / "homology_benchmark_predictions.csv", index=False)
    assignments.to_csv(output_dir / "homology_cluster_assignments.csv", index=False)
    metadata = {
        "input": data_path.name,
        "python": platform.python_version(),
        "versions": {pkg: version(pkg) for pkg in ("numpy", "scipy", "scikit-learn", "pandas")},
        "input_sha256": hashlib.sha256(data_path.read_bytes()).hexdigest(),
        "unique_sequences": len(assignments),
        "identity_thresholds": thresholds,
        "coverage": 0.8,
        "coverage_mode": 0,
        "cluster_mode": 1,
        "mmseqs_version": subprocess.run(
            ["mmseqs", "version"],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip(),
        "commands": commands,
        "split": "3-fold StratifiedGroupKFold; whole MMseqs2 clusters assigned to folds",
        "model": "character 2-4-mer TF-IDF plus logistic regression; C selected by inner grouped AUPRC and decision threshold selected by inner grouped MCC",
        "bootstrap_replicates": 1000,
        "caution": "Internal homology-clustered evaluation; not external biological validation.",
    }
    (output_dir / "homology_benchmark_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--thresholds", nargs="+", type=float, default=[0.5, 0.3])
    args = parser.parse_args()
    run(args.data.resolve(), args.output_dir.resolve(), args.thresholds)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
