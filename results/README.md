# Reference results

The [PET study index](pet/README.md) covers the matched assays, repeated designs, and biological diagnostics. This page describes the original model benchmarks and screening.

The [data audit](audit.json) gives the input hash, class counts, duplicate groups and missing fields. The [methods](../docs/METHODS.md) explain the units of analysis.

## Classifier evaluation

| Question | Evidence |
|---|---|
| How do features compare on different holdouts? | [16 comparisons and one shuffled-label control](baselines/model_evaluation.csv) |
| How consistent are the grouped folds? | [Fold scores](baselines/grouped_cross_validation.csv) and [means and standard deviations](baselines/grouped_cross_validation_summary.csv) |
| How do the historical classes differ? | [Dataset summary](baselines/dataset_summary.csv), [taxonomy counts](baselines/taxonomy_top15.csv) and [plastic label tokens](baselines/plastic_label_counts.csv) |
| How does performance change with clustering? | [Pooled estimates and intervals](benchmark/homology_benchmark_summary.csv) and [fold settings and metrics](benchmark/homology_benchmark_folds.csv) |
| Can I check the published numbers? | Join [predictions](benchmark/homology_benchmark_predictions.csv) to [assignments](benchmark/homology_cluster_assignments.csv) on `sequence_sha256`, or run `plastic-verify` |

## Historical family screening

The six tables below summarize archived inputs from a separate screen. The summary calculations were rerun using the original family and consensus exports. The underlying XGBoost, K-Means/SVM and random forest votes were inherited. There are no independent activity labels for estimating accuracy.

- The [family counts](screening/candidate_family_summary.csv), [pairwise overlap](screening/candidate_family_overlap.csv) and [membership distribution](screening/candidate_family_membership.csv) describe eight overlapping input files. Exactly 15,659 sequences occur in all eight. Summing family counts double-counts sequences.
- The [consensus summary](screening/candidate_consensus_summary.csv) and [pairwise model agreement](screening/candidate_model_agreement.csv) describe the filtered, non-eukaryotic prediction tables. A majority requires at least two positive votes.
- The [training overlap](screening/candidate_training_overlap.csv) compares filtered sequences against the training snapshot. In the polyhydroxyalkanoate depolymerase table, 896 of 6,852 rows exactly match training sequences. “Unmatched” means no exact match. Related sequences could still be present.

The large source files and serialized models are outside this repository. Only the historical screening summaries require those external tables. With the original exports, run the following command from the repository root.

```sh
plastic-screen-summary --families path/to/family-csvs --consensus path/to/consensus-csvs
```

Family files need `Sequence` and `Degradation`. Consensus files need `Sequence` and binary `XGBoost_Prediction`, `KMeans_Prediction` and `RFC_Prediction` columns. Each directory should contain only the relevant CSVs. Output goes to `runs/screening/`.
