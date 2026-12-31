"""Check the saved out-of-fold predictions against the input and recompute point estimates."""

import argparse
import hashlib
import json
from math import isclose
from pathlib import Path

import pandas as pd

from .dataset import load_training
from .homology_benchmark import calculate_metrics, sequence_hash


def check_metrics(rows: pd.DataFrame, saved: pd.Series) -> None:
    metrics = calculate_metrics(
        rows.label.to_numpy(), rows.prediction.to_numpy(), rows.probability.to_numpy()
    )
    for key, actual in metrics.items():
        if not isclose(actual, saved[key], abs_tol=1e-10):
            raise ValueError(f"{key} mismatch: calculated {actual}, saved {saved[key]}")


def check_partition(rows: pd.DataFrame, clusters: pd.Series, truth: pd.Series) -> None:
    indexed = rows.set_index("sequence_sha256")
    if not indexed.index.is_unique or set(indexed.index) != set(truth.index):
        raise ValueError("Expected one prediction for every unique sequence")
    if not indexed.label.eq(truth.loc[indexed.index]).all():
        raise ValueError("Incorrect labels")
    if not indexed.cluster.eq(clusters.loc[indexed.index]).all():
        raise ValueError("Cluster assignments differ from predictions")
    if set(rows.fold) != {1, 2, 3} or (rows.groupby("cluster").fold.nunique() != 1).any():
        raise ValueError("Expected three folds with no shared clusters")
    if not rows.probability.between(0, 1).all():
        raise ValueError("Invalid probability")


def verify(data: Path, directory: Path) -> None:
    metadata = json.loads((directory / "homology_benchmark_metadata.json").read_text())
    if hashlib.sha256(data.read_bytes()).hexdigest() != metadata["input_sha256"]:
        raise ValueError("Input hash differs from benchmark metadata")
    frame = load_training(data).drop_duplicates("Sequence")
    truth = frame.set_index(frame.Sequence.map(sequence_hash)).Degradation

    def read(name):
        # Keep close class-boundary calls exact across pandas parser versions.
        precise = {"benchmark_predictions": "probability", "benchmark_folds": "selected_threshold"}
        convert = {precise[name]: float} if name in precise else None
        return pd.read_csv(directory / f"homology_{name}.csv", converters=convert)

    assignments = read("cluster_assignments").set_index("sequence_sha256")
    if (
        not assignments.index.is_unique
        or len(truth) != metadata["unique_sequences"]
        or set(truth.index) != set(assignments.index)
        or not assignments.Degradation.eq(truth.loc[assignments.index]).all()
    ):
        raise ValueError("Assignment table differs from input")
    predictions = read("benchmark_predictions")
    folds = read("benchmark_folds").set_index(["identity_threshold", "fold"])
    summary = read("benchmark_summary").set_index("identity_threshold")
    thresholds = set(metadata["identity_thresholds"])
    if (
        not thresholds
        or not summary.index.is_unique
        or not folds.index.is_unique
        or set(summary.index) != thresholds
        or set(predictions.identity_threshold) != thresholds
        or set(folds.index) != {(t, i) for t in thresholds for i in (1, 2, 3)}
    ):
        raise ValueError("Inconsistent thresholds or folds")
    for threshold, part in predictions.groupby("identity_threshold"):
        clusters = assignments[f"cluster_{round(threshold * 100)}"]
        check_partition(part, clusters, truth)
        if clusters.nunique() != summary.loc[threshold, "clusters"]:
            raise ValueError("Cluster count mismatch")
        for fold, rows in part.groupby("fold"):
            saved = folds.loc[(threshold, fold)]
            if (
                saved.n_test != len(rows)
                or saved.n_train != len(truth) - len(rows)
                or saved.test_clusters != rows.cluster.nunique()
                or saved.train_clusters != clusters.nunique() - rows.cluster.nunique()
            ):
                raise ValueError("Fold size mismatch")
            if (
                not rows.probability.ge(saved.selected_threshold)
                .astype(int)
                .eq(rows.prediction)
                .all()
            ):
                raise ValueError("Class calls do not match fold cutoff")
            check_metrics(rows, saved)
        check_metrics(part, summary.loc[threshold])
        print(
            f"{threshold:.0%} identity | {len(part):,} predictions | {clusters.nunique():,} clusters | verified"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/processed/complete_data.csv"))
    parser.add_argument("--results", type=Path, default=Path("results/benchmark"))
    args = parser.parse_args()
    try:
        verify(args.data, args.results)
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
