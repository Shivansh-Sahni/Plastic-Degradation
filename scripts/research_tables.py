"""Build the Markdown result tables from published CSVs without rerunning any model."""

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FEATURE = {
    "sequence": "Sequence",
    "combined": "Combined",
    "length_only": "Length",
    "taxonomy_length": "Taxonomy + length",
}
SPLIT = {
    "stratified_random": "Random rows",
    "exact_sequence_grouped": "Exact sequence",
    "organism_grouped": "Organism",
    "taxonomic_family_grouped": "Taxonomic family",
    "permuted_label_sanity_check": "Shuffled labels",
}
GROUP = {"exact_sequence": "Exact sequence", "taxonomic_family": "Taxonomic family"}
COHORT = {
    "RND2": "Round 2",
    "RND3": "Round 3",
    "RND4": "Round 4",
    "TfCut2": "Round 5",
    "Erickson": "Erickson D6",
}
TARGETS = {
    "README.md": ("classification", "orders"),
    "docs/CLASSIFICATION.md": ("holdouts", "grouped", "clusters", "screen", "functions"),
}


def read(name):
    with (ROOT / "results" / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def table(headers, rows, text=1):
    def line(cells):
        if len(cells) != len(headers):
            raise ValueError("Incomplete Markdown row")
        return "| " + " | ".join(str(c).replace("|", r"\|") for c in cells) + " |"

    return "\n".join(
        [
            line(headers),
            line(["---"] * text + ["---:"] * (len(headers) - text)),
            *(line(cells) for cells in rows),
        ]
    )


def pct(x):
    return f"{float(x):.2%}"


def number(x):
    return f"{int(x):,}"


def metrics(row):
    return [
        pct(row["accuracy"]),
        pct(row["balanced_accuracy"]),
        f"{float(row['auroc']):.4f}",
        f"{float(row['auprc']):.4f}",
    ]


def tables():
    holds = read("baselines/model_evaluation")
    nested = read("benchmark/homology_benchmark_summary")
    head = ["Accuracy", "Balanced accuracy", "AUROC", "Average precision"]
    rows = [
        [SPLIT[r["split"]], FEATURE[r["features"]], number(r["n_test"]), *metrics(r)] for r in holds
    ]
    clusters = [
        [
            f"MMseqs2 {float(r['identity_threshold']):.0%}",
            number(r["clusters"]),
            number(r["n"]),
            *metrics(r),
        ]
        for r in nested
    ]
    focus = [
        r
        for r in rows
        if r[0] == "Random rows"
        or (r[1] == "Sequence" and r[0] in ("Organism", "Taxonomic family"))
    ]
    focus.extend([[r[0], "Sequence", *r[2:]] for r in clusters])
    cv = [
        [
            GROUP[r["grouping"]],
            FEATURE[r["features"]],
            pct(r["balanced_accuracy_mean"]),
            pct(r["balanced_accuracy_std"]),
            f"{float(r['auroc_mean']):.4f}",
            f"{float(r['f1_mean']):.4f}",
        ]
        for r in read("baselines/grouped_cross_validation_summary")
    ]
    overlaps = {r["family"]: r for r in read("screening/candidate_training_overlap")}
    votes = []
    for r in read("screening/candidate_consensus_summary"):
        overlap = overlaps.pop(r["family"])
        if r["rows"] != overlap["rows"] or int(r["votes_2"]) + int(r["votes_3"]) != int(
            r["majority_positive"]
        ):
            raise ValueError("Inconsistent archived vote counts")
        votes.append(
            [
                r["family"].replace("_", " "),
                number(r["rows"]),
                number(overlap["training_overlap_rows"]),
                number(r["majority_positive"]),
                number(r["votes_3"]),
            ]
        )
    go = [
        [
            r["label"].capitalize(),
            r["term"],
            number(r["tagged"]),
            f"{float(r['mean_AUC']):.4f}",
            f"{float(r['mean_AP']):.4f}",
        ]
        for r in read("function/summary")
        if r["split"] == "organism_token" and r["features"] == "composition_length"
    ]
    stable = {r["panel"]: r for r in read("frontier/consistent_subsets") if r["view"] == "mean"}
    rank = {
        r["panel"]: r
        for r in read("frontier/rank_ceiling")
        if r["view"] == "mean" and r["context"] == "none"
    }
    orders = []
    for key, label in COHORT.items():
        rec = rank[key]
        subset = stable[key]
        orders.append(
            [
                label,
                subset["proteins"],
                subset["settings"],
                number(rec["votes"]),
                number(rec["unavoidable"]),
                pct(rec["agreement"]),
                subset["max_proteins"],
            ]
        )
    if overlaps or [len(x) for x in [rows, clusters, cv, votes, go, orders, focus]] != [
        17,
        2,
        6,
        8,
        5,
        5,
        8,
    ]:
        raise ValueError("Review the changed study inventory before updating the tables")
    common = ["Split", "Features", "Evaluated", *head]
    return {
        "classification": table(common, focus, 2),
        "holdouts": table(common, rows, 2),
        "clusters": table(["Clustering", "Clusters", "Sequences", *head], clusters),
        "grouped": table(["Grouping", "Features", "Balanced accuracy", "SD", "AUROC", "F1"], cv, 2),
        "screen": table(
            ["Archived family", "Filtered rows", "Training matches", "Majority", "Unanimous"], votes
        ),
        "functions": table(
            ["Recorded function", "GO term", "Tagged", "Mean AUROC", "Mean AP"], go, 2
        ),
        "orders": table(
            [
                "Panel",
                "Proteins",
                "Settings",
                "Comparisons",
                "Minimum errors",
                "Best agreement",
                "Largest consistent subset",
            ],
            orders,
        ),
    }


def render(content, required, data):
    for key in required:
        start = f"<!-- table {key} -->"
        end = f"<!-- end {key} -->"
        if content.count(start) != 1 or content.count(end) != 1:
            raise ValueError("Expected one table named " + key)
        before, rest = content.split(start)
        _, after = rest.split(end)
        content = before + start + "\n\n" + data[key] + "\n\n" + end + after
    return content


def verify(write=False):
    data = tables()
    for file, required in TARGETS.items():
        p = ROOT / file
        saved = p.read_text(encoding="utf-8")
        updated = render(saved, required, data)
        if saved != updated:
            if not write:
                raise ValueError(
                    f"Stale results in {file}. Inspect the CSVs and run python scripts/research_tables.py --write"
                )
            p.write_text(updated, encoding="utf-8")
    print(f"{len(data)} research tables match the result files")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true", help="Replace marked Markdown tables only")
    verify(cli.parse_args().write)
