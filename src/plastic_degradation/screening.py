"""Summarize archived family tables and model votes without fitting models."""

from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

import pandas as pd
from sklearn.metrics import cohen_kappa_score

from .dataset import load_training


def candidate_analysis(
    consensus: Path, families: Path
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    summaries, agreements = [], []
    for path in sorted(consensus.glob("*.csv")):
        df = pd.read_csv(path, low_memory=False)
        family = path.stem.removeprefix("Combined_Prediction_Without_BiLSTM_")
        models = ["XGBoost_Prediction", "KMeans_Prediction", "RFC_Prediction"]
        if not df[models].isin([0, 1]).all().all():
            raise ValueError(f"Expected three binary votes per row in {path.name}")
        vote = df[models].sum(axis=1)
        row = {"family": family, "rows": len(df), "unique_sequences": df["Sequence"].nunique()}
        for model in models:
            row[f"{model}_positive_rate"] = df[model].mean()
        for n in range(4):
            row[f"votes_{n}"] = int((vote == n).sum())
        row["majority_positive"] = int((vote >= 2).sum())
        row["majority_positive_rate"] = (vote >= 2).mean()
        summaries.append(row)
        for a, b in combinations(models, 2):
            agreements.append(
                {
                    "family": family,
                    "model_a": a,
                    "model_b": b,
                    "agreement": (df[a] == df[b]).mean(),
                    "cohen_kappa": cohen_kappa_score(df[a], df[b]),
                }
            )
    family_rows = []
    for path in sorted(families.glob("*.csv")):
        df = pd.read_csv(path, usecols=["Sequence", "Degradation"], low_memory=False)
        family_rows.append(
            {
                "family": path.stem,
                "rows": len(df),
                "unique_sequences": df["Sequence"].nunique(),
                "duplicate_rows_by_sequence": len(df) - df["Sequence"].nunique(),
                "unlabeled_minus_one": int((df["Degradation"] == -1).sum()),
            }
        )
    return pd.DataFrame(summaries), pd.DataFrame(agreements), pd.DataFrame(family_rows)


def family_overlap(families: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    sets = {}
    membership = Counter()
    for path in sorted(families.glob("*.csv")):
        sequences = set(pd.read_csv(path, usecols=["Sequence"]).Sequence.dropna())
        sets[path.stem] = sequences
        membership.update(sequences)
    rows = []
    for a, b in combinations(sets, 2):
        intersection = len(sets[a] & sets[b])
        union = len(sets[a] | sets[b])
        rows.append(
            {
                "family_a": a,
                "family_b": b,
                "intersection": intersection,
                "jaccard": intersection / union if union else 0,
            }
        )
    distribution = Counter(membership.values())
    summary = pd.DataFrame(
        [
            {"families_per_sequence": count, "unique_sequences": n}
            for count, n in sorted(distribution.items())
        ]
    )
    return pd.DataFrame(rows), summary


def training_overlap(root: Path, training: pd.DataFrame) -> pd.DataFrame:
    known = set(training["Sequence"].dropna())
    rows = []
    for path in sorted(root.glob("*.csv")):
        data = pd.read_csv(path, low_memory=False)
        overlap = data["Sequence"].isin(known)
        votes = data[["XGBoost_Prediction", "KMeans_Prediction", "RFC_Prediction"]].sum(axis=1)
        rows.append(
            {
                "family": path.stem.removeprefix("Combined_Prediction_Without_BiLSTM_"),
                "rows": len(data),
                "training_overlap_rows": int(overlap.sum()),
                "training_overlap_rate": float(overlap.mean()),
                "training_overlap_unique_sequences": data.loc[overlap, "Sequence"].nunique(),
                "unmatched_rows": int((~overlap).sum()),
                "unmatched_unique_sequences": data.loc[~overlap, "Sequence"].nunique(),
                "majority_positive_overlap": int(((votes >= 2) & overlap).sum()),
                "majority_positive_unmatched": int(((votes >= 2) & ~overlap).sum()),
                "unanimous_positive_overlap": int(((votes == 3) & overlap).sum()),
                "unanimous_positive_unmatched": int(((votes == 3) & ~overlap).sum()),
            }
        )
    return pd.DataFrame(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--families", type=Path, required=True)
    parser.add_argument("--consensus", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path("data/processed/complete_data.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("runs/screening"))
    args = parser.parse_args()
    if not any(args.consensus.glob("*.csv")) or len(list(args.families.glob("*.csv"))) < 2:
        parser.error("Provide at least two family files and one consensus file")
    data = load_training(args.data)
    summary, agreement, families = candidate_analysis(args.consensus, args.families)
    overlap, membership = family_overlap(args.families)
    outputs = {
        "consensus_summary": summary,
        "model_agreement": agreement,
        "family_summary": families,
        "family_overlap": overlap,
        "family_membership": membership,
        "training_overlap": training_overlap(args.consensus, data),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in outputs.items():
        table.to_csv(args.output_dir / f"candidate_{name}.csv", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
