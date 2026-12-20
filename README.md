# Plastic degradation · protein sequence benchmarks

How well can a classifier distinguish proteins listed in PlasticDB or PMBD from randomly sampled bacterial proteins when related sequences stay in the same fold?

This repository contains the historical dataset, an audit, reproducible logistic regression baselines, and a sequence benchmark with MMseqs2 clustering. The main finding is that **the choice of holdout changes the result**. Taxonomy helps when identical sequences stay together, but the sequence-only model performs better when entire taxonomic families are held out.

[Run the checks](#quickstart) · [Explore the data](data/README.md) · [Read the methods](docs/METHODS.md) · [Inspect all results](results/README.md)

![Mean balanced accuracy across three folds. Holding out taxonomic families reduces the combined model from 96.5% to 66.6% and the sequence model from 95.5% to 92.9%.](docs/grouped-validation.svg)

[Source table for the figure](results/baselines/grouped_cross_validation_summary.csv) · [Individual folds](results/baselines/grouped_cross_validation.csv)

## Sequence benchmark

We collapsed 16,370 rows to 15,659 distinct sequences, then kept each MMseqs2 cluster in one outer fold. A separate inner split selected the model settings and classification threshold. The table pools held-out predictions from all three outer folds.

| Minimum identity for clustering | Clusters | Balanced accuracy | AUROC | Average precision | MCC |
|---|---:|---:|---:|---:|---:|
| 50% | 8,656 | 91.2% | 0.964 | 0.972 | 0.830 |
| 30% | 6,748 | 85.7% | 0.937 | 0.943 | 0.715 |

[Summary and intervals](results/benchmark/homology_benchmark_summary.csv) · [Fold settings](results/benchmark/homology_benchmark_folds.csv) · [Predictions](results/benchmark/homology_benchmark_predictions.csv) · [Cluster assignments](results/benchmark/homology_cluster_assignments.csv)

> **What the scores mean**
> The classifier separates historical database labels. The 8,000 random NCBI controls may include degraders. Only 122 rows name a plastic. These results cannot establish substrate specificity, degradation rate, or activity in a new protein. Independent biological validation remains open.

## Quickstart

From the repository root, run the data audit with Python 3.11 or newer. It uses only the standard library.

```sh
PYTHONPATH=src python3 -m plastic_degradation data/processed/complete_data.csv
```

For the package, tests and saved-result checks, use Python 3.13. The verifier checks the input hash, sequence coverage, labels, folds, thresholds and point estimates. It runs without MMseqs2 or model training.

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -c constraints.txt '.[ml]'
python -m unittest discover -s tests -v
plastic-verify
```

## Reproduce the experiments

```sh
plastic-baselines
mmseqs version
plastic-benchmark --data data/processed/complete_data.csv --output-dir runs/benchmark
plastic-verify --results runs/benchmark
```

Only the clustering run needs the separate `mmseqs` executable. Outputs go to `runs/` so a fresh run leaves the reference tables intact. See [methods and environment](docs/METHODS.md) for versions, split definitions and uncertainty estimates.

## Project guide

| Location | What you can inspect |
|---|---|
| [Data and provenance](data/README.md) | Original exports, training snapshot, source limitations and label definitions |
| [Python package](src/plastic_degradation/) | Audit, baseline comparisons, clustered evaluation, verification and screening summaries |
| [Results](results/README.md) | Reference outputs and historical model agreement across eight protein families |
| [Research integrity](governance/RESEARCH_INTEGRITY.md) | Evidence needed before interpreting a candidate as a confirmed degrader |
| [Archive](archive/README.md) | Original exploratory scripts and reference collection |
| [Contributing](CONTRIBUTING.md) | Development setup and checks for changes |

The project has no declared software license. Source databases and third-party papers retain their respective terms. When referencing these results, identify the Git commit, dataset checksum and evaluation split.
