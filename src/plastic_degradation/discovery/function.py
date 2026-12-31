"""Predict explicit historical molecular-function tags. Only aggregates leave this module."""

import argparse
import ast
import csv
import hashlib
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold, KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from ..pet.inputs import require, save
from ..pet.ranking import SEED

ORIGINAL = "ffaeb7da3ce709452966d2bbc81076861db15c80662d901489b48d8ad69fefca"
TAGS = {
    "GO:0005524": "ATP binding",
    "GO:0003677": "DNA binding",
    "GO:0016787": "hydrolase activity",
    "GO:0016788": "hydrolase activity, acting on ester bonds",
    "GO:0004806": "triacylglycerol lipase activity",
}
AA = "ACDEFGHIKLMNPQRSTVWY"


def extract(rows):
    seen = set()
    stats = Counter()
    x, y, groups = [], [], []
    for row in rows:
        stats["input"] += 1
        seq = row["Sequence"]
        raw = row["GO_Annotations_MF"]
        if not seq or raw in ("", "[]"):
            stats["no_sequence_or_MF"] += 1
            continue
        if set(seq).difference(AA):
            stats["noncanonical"] += 1
            continue
        if seq in seen:
            stats["duplicate_after_eligible"] += 1
            continue
        group = row["Organism"].split()
        if not group:
            stats["no_organism"] += 1
            continue
        tags = {
            t["id"]
            for t in ast.literal_eval(raw)
            if t and t.get("id") and t.get("name") and t.get("namespace") == "molecular_function"
        }
        if not tags:
            stats["no_valid_tag"] += 1
            continue
        seen.add(seq)
        x.append([np.log(len(seq)), *[seq.count(a) / len(seq) for a in AA]])
        y.append([int(tag in tags) for tag in TAGS])
        groups.append(group[0])
    stats["retained"] = len(seen)
    stats["organism_tokens"] = len(set(groups))
    return np.array(x), np.array(y), np.array(groups), stats


def benchmark(x, y, groups):
    scores = []
    splits = {
        "random": KFold(5, shuffle=True, random_state=SEED).split(x),
        "organism_token": GroupKFold(5).split(x, groups=groups),
    }
    for split, iterator in splits.items():
        for fold, (train, test) in enumerate(iterator, 1):
            if split == "organism_token":
                require(not set(groups[train]).intersection(groups[test]), "Group leakage")
            for features, matrix in (("length", x[:, :1]), ("composition_length", x)):
                model = make_pipeline(StandardScaler(), Ridge(alpha=10.0, solver="cholesky"))
                pred = model.fit(matrix[train], y[train]).predict(matrix[test])
                for j, (tag, name) in enumerate(TAGS.items()):
                    label = y[test, j]
                    both = len(np.unique(label)) == 2
                    scores.append(
                        {
                            "split": split,
                            "fold": fold,
                            "features": features,
                            "term": tag,
                            "label": name,
                            "n": len(label),
                            "tagged": int(label.sum()),
                            "prevalence": label.mean(),
                            "AP": average_precision_score(label, pred[:, j]) if both else np.nan,
                            "AUC": roc_auc_score(label, pred[:, j]) if both else np.nan,
                        }
                    )
    return pd.DataFrame(scores)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Local historical Data.csv, outside this checkout")
    p.add_argument("--out", type=Path, default=Path("runs/function"))
    args = p.parse_args()
    with args.source.open("rb") as f:
        require(hashlib.file_digest(f, "sha256").hexdigest() == ORIGINAL, "Wrong input snapshot")
    csv.field_size_limit(10_000_000)
    with args.source.open(encoding="utf-8-sig", newline="") as f:
        x, y, groups, stats = extract(csv.DictReader(f))
    require(stats["input"] == 50315 and len(x) > 40000, "Unexpected archive coverage")
    folds = benchmark(x, y, groups)
    summary = folds.groupby(["split", "term", "label", "features"], as_index=False).agg(
        n=("n", "sum"),
        tagged=("tagged", "sum"),
        valid_folds=("AP", "count"),
        mean_prevalence=("prevalence", "mean"),
        mean_AP=("AP", "mean"),
        mean_AUC=("AUC", "mean"),
        min_AP=("AP", "min"),
        max_AP=("AP", "max"),
    )
    save(pd.DataFrame(stats.items(), columns=["category", "n"]), args.out, "coverage")
    save(folds, args.out, "folds")
    save(summary, args.out, "summary")
    print(dict(stats))


if __name__ == "__main__":
    main()
