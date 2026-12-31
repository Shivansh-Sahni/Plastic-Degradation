# How the benchmarks work

[Benchmark tables](CLASSIFICATION.md) · [Dataset history](../data/README.md) · [Project overview](../README.md)

Both analyses start from [complete_data.csv](../data/processed/complete_data.csv). Label 1 indicates a database-derived positive and label 0 a sampled control. The analyses estimate how well models distinguish these sources under different splits. Similar sequences, annotation availability and sampling bias can all contribute to that separation.

## Historical baselines

[Baseline code](../src/plastic_degradation/baselines.py) · [Environment](../results/baselines/analysis_metadata.json)

The baseline experiments retain all 16,370 rows. Logistic regression uses the liblinear solver, a maximum of 400 iterations, a 0.5 classification cutoff and seed 42. Every transformation is fitted within the training partition.

| Feature set | Transformation |
|---|---|
| Length | Median imputation and standardization |
| Taxonomy + length | One-hot encoding of phylum, class, order and family with an explicit missing category, plus length |
| Sequence | Sublinear TF-IDF on overlapping 2–4 character fragments present in at least two training sequences, capped at 60,000 features |
| Combined | All three inputs above |

The single holdouts use 20% of rows for the stratified random split and 20% of groups for each sequence, organism or family split. The latter can yield very different test sizes. Missing family labels form a single group. A separate random-split control shuffles only training labels and evaluates on the true test labels.

The [grouped comparison](grouped-validation.svg) uses **three-fold stratified grouped cross-validation**, separately grouped by exact sequence and taxonomic family. Each point is an unweighted mean of fold scores. Holding out a taxonomic family does not guarantee sequence separation. Family composition, missing annotations and fold prevalence can shift together. The combined model's family-held-out balanced accuracy varied substantially across folds (SD 14.1 percentage points).

## Clustered sequence benchmark

[Benchmark code](../src/plastic_degradation/homology_benchmark.py) · [Commands and environment](../results/benchmark/homology_benchmark_metadata.json)

1. Reject invalid sequences, conflicting labels and unlabeled rows. Keep the first copy of each exact sequence. Use SHA-256 of its ASCII sequence as the join key.
2. Cluster 15,659 distinct sequences independently at 50% and 30% identity with MMseqs2 `easy-cluster`. The run used 80% coverage, coverage mode 0, cluster mode 1, sensitivity 7.5 and four threads. Cluster membership is the split constraint. The thresholds do not guarantee an exhaustive bound on pairwise identity across folds.
3. Assign whole clusters to three outer folds using shuffled `StratifiedGroupKFold` with seed 42. Within each outer training set, form three new grouped folds with seed 100 plus the outer fold number.
4. Fit the sequence representation on each inner training partition. Select the regularization parameter C from 0.1, 1 and 10 by pooled inner average precision. Select the decision cutoff by maximizing inner Matthews correlation coefficient (MCC) over 181 values from 0.05 through 0.95.
5. Refit the sequence pipeline on all outer training sequences. Apply the chosen cutoff to that fold's held-out probabilities. Pool all outer predictions for the summary.

The clustered and baseline experiments differ in deduplication, tuning and aggregation. Compare rows within the same experiment to isolate the effect of grouping.

## Reading the metrics

Balanced accuracy averages sensitivity and specificity. AUROC summarizes ranking across thresholds. The `auprc` column uses scikit-learn average precision. The Brier score measures mean squared probability error. The `sensitivity_at_95_precision` column summarizes the held-out precision–recall curve and does not supply a prospectively validated cutoff.

Percentile intervals resample held-out rows with seed 42. Single holdouts use 250 resamples for F1 and AUROC. Clustered summaries use 1,000 resamples of pooled sequence predictions. These intervals omit cluster dependence, training variability and label uncertainty, so they may be too narrow.

## Running locally

Follow the [quickstart](../README.md#quickstart). The benchmark used MMseqs2 version `18-8cc5c` on the system path. The saved [metadata](../results/benchmark/homology_benchmark_metadata.json) replaces ephemeral working directories with `<work>`. The [tested install](../constraints.txt) uses pandas 3.0.6. The full rerun matched the previous 3.0.4 benchmark CSVs byte for byte. A different clustering build or numerical library may change assignments or scores.

```sh
plastic-baselines --output-dir runs/baselines
plastic-benchmark --data data/processed/complete_data.csv --thresholds 0.5 0.3 --output-dir runs/benchmark
plastic-verify --results runs/benchmark
```

The [verifier](../src/plastic_degradation/verify.py) checks each sequence against the input, fold counts, cluster separation, class calls and per-fold and pooled point estimates. It does not retrain the model, rerun clustering or recompute bootstrap intervals.
