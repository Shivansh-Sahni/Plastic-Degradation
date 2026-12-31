# Classification and functional annotation benchmarks

[Project overview](../README.md) · [Source populations](../data/README.md) · [Model methods](METHODS.md) · [Results index](../results/README.md)

The historical classifier distinguishes two sources of protein records. The family screen records votes for additional sequences. The function analysis predicts explicit Gene Ontology terms. Each has a different target and a different basis for validation.

## 1. Training data and model history

The [combined export](../data/raw/PlasticDB%20%26%20PMDB%20Enzyme%20Information.csv) contains 8,499 records. The [historical filter](../src/plastic_degradation/pet/provenance.py) leaves 8,370 database-derived rows. The [training snapshot](../data/processed/complete_data.csv) adds 8,000 random bacterial records. Models receive the historical binary label. A missing polymer, an absent functional annotation, and an experimentally measured zero have different meanings.

The [notebook exports](../archive/scripts/) document early classification and clustering experiments. The retained votes support a comparison of model agreement. A trustworthy AUROC for those models would also require a compatible set of labeled test examples and held-out scores. The benchmarks below use a reproducible logistic regression pipeline. The historical models cannot inherit its accuracy.

## 2. Single holdouts

Each run retains all 16,370 rows. The random holdout stratifies by class. Grouped holdouts keep an exact sequence, organism, or family within one partition. Group sizes vary. The final control shuffles labels in training and leaves the evaluation labels intact.

<!-- table holdouts -->

| Split | Features | Evaluated | Accuracy | Balanced accuracy | AUROC | Average precision |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Random rows | Length | 3,274 | 63.13% | 62.97% | 0.6414 | 0.5587 |
| Random rows | Taxonomy + length | 3,274 | 87.97% | 88.15% | 0.9519 | 0.9617 |
| Random rows | Sequence | 3,274 | 96.12% | 96.17% | 0.9923 | 0.9938 |
| Random rows | Combined | 3,274 | 97.16% | 97.18% | 0.9964 | 0.9969 |
| Exact sequence | Length | 3,272 | 62.47% | 62.32% | 0.6315 | 0.5496 |
| Exact sequence | Taxonomy + length | 3,272 | 87.16% | 87.29% | 0.9444 | 0.9542 |
| Exact sequence | Sequence | 3,272 | 95.54% | 95.58% | 0.9887 | 0.9911 |
| Exact sequence | Combined | 3,272 | 96.58% | 96.60% | 0.9943 | 0.9946 |
| Organism | Length | 2,468 | 51.46% | 56.94% | 0.6912 | 0.7116 |
| Organism | Taxonomy + length | 2,468 | 83.23% | 83.10% | 0.9354 | 0.9635 |
| Organism | Sequence | 2,468 | 94.33% | 95.12% | 0.9878 | 0.9936 |
| Organism | Combined | 2,468 | 93.88% | 92.98% | 0.9870 | 0.9928 |
| Taxonomic family | Length | 1,802 | 69.76% | 71.23% | 0.6670 | 0.5169 |
| Taxonomic family | Taxonomy + length | 1,802 | 71.14% | 73.16% | 0.9103 | 0.8591 |
| Taxonomic family | Sequence | 1,802 | 93.40% | 92.87% | 0.9733 | 0.9794 |
| Taxonomic family | Combined | 1,802 | 78.52% | 80.06% | 0.9701 | 0.9642 |
| Shuffled labels | Combined | 3,274 | 46.82% | 46.72% | 0.4732 | 0.5460 |

<!-- end holdouts -->

For the sequence models, each overlapping fragment of two to four residues contributes a term. The pipeline learns a vocabulary and inverse document frequencies in training. Taxonomy uses one-hot indicators for phylum, class, order, and family. Missing ranks are explicit categories. The substantial performance of taxonomy and length alone is a warning that source differences can be predictive.

[Raw holdouts, confusion matrices, and intervals](../results/baselines/model_evaluation.csv) · [Preprocessing and splits](../src/plastic_degradation/baselines.py)

## 3. Repeated evaluation across groups

The table reports unweighted means across three folds. SD is the standard deviation of fold-level balanced accuracy. Family holdouts can include related proteins in different taxonomic groups. A high AUROC can coexist with poor classification at a fixed decision threshold.

<!-- table grouped -->

| Grouping | Features | Balanced accuracy | SD | AUROC | F1 |
| --- | --- | ---: | ---: | ---: | ---: |
| Exact sequence | Combined | 96.54% | 0.16% | 0.9943 | 0.9654 |
| Exact sequence | Sequence | 95.46% | 0.37% | 0.9863 | 0.9537 |
| Exact sequence | Taxonomy + length | 87.85% | 0.88% | 0.9495 | 0.8690 |
| Taxonomic family | Combined | 66.58% | 14.13% | 0.9203 | 0.7582 |
| Taxonomic family | Sequence | 92.87% | 1.52% | 0.9726 | 0.9254 |
| Taxonomic family | Taxonomy + length | 65.09% | 15.24% | 0.8056 | 0.7514 |

<!-- end grouped -->

[Per-fold estimates](../results/baselines/grouped_cross_validation.csv) · [Mean and dispersion](../results/baselines/grouped_cross_validation_summary.csv) · [Comparison plot](grouped-validation.svg)

## 4. Nested cross-validation with sequence clustering

The benchmark keeps one record per exact sequence. MMseqs2 forms clusters independently at each identity setting with 80% coverage. Three outer folds estimate performance. Three inner folds select the regularization strength by average precision and the decision threshold by Matthews correlation coefficient. Each outer prediction contributes once to the pooled metrics below.

<!-- table clusters -->

| Clustering | Clusters | Sequences | Accuracy | Balanced accuracy | AUROC | Average precision |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MMseqs2 50% | 8,656 | 15,659 | 91.31% | 91.21% | 0.9644 | 0.9720 |
| MMseqs2 30% | 6,748 | 15,659 | 85.73% | 85.67% | 0.9372 | 0.9433 |

<!-- end clusters -->

The thresholds configure clustering. They cannot guarantee a maximum pairwise identity between every pair of sequences in different folds. Changing the identity setting changes the partition. The uncertainty intervals in the source table resample individual held-out predictions and omit training and cluster dependence.

[Metrics and intervals](../results/benchmark/homology_benchmark_summary.csv) · [Assignments](../results/benchmark/homology_cluster_assignments.csv) · [Predictions](../results/benchmark/homology_benchmark_predictions.csv) · [Refitting commands](METHODS.md)

## 5. Archived candidate voting

The eight original family inputs contain 143,822 distinct sequences. Of these, 113,278 occur in one file, 14,885 in two files, and 15,659 in all eight. The filtered non-eukaryotic tables below represent a later stage. The family names identify the archived files. They are not independently verified protein functions.

<!-- table screen -->

| Archived family | Filtered rows | Training matches | Majority | Unanimous |
| --- | ---: | ---: | ---: | ---: |
| Bacterial Stress Regulator | 11,844 | 127 | 1,169 | 837 |
| Cutinase Acetylxylan Esterase | 7,509 | 0 | 3,653 | 37 |
| Cutinase monofunctional | 42 | 0 | 20 | 0 |
| Epimerase | 37,083 | 68 | 16,008 | 1,204 |
| Esterase | 10,443 | 455 | 9,896 | 8,106 |
| Peptidase | 14,884 | 0 | 906 | 10 |
| Plant Biomass Hydrol Est | 22,619 | 645 | 16,656 | 8,673 |
| Polyhydroxyalkanoate depolymerase | 6,852 | 896 | 6,824 | 6,727 |

<!-- end screen -->

Training matches count rows with an exact sequence match to the training snapshot. Majority means at least two positive votes across the three archived predictions. Unanimous means all three were positive. The columns overlap. Rows without exact matches may still have close training relatives. These counts do not estimate the number of active proteins.

[Input membership](../results/screening/candidate_family_membership.csv) · [Family sizes](../results/screening/candidate_family_summary.csv) · [Consensus](../results/screening/candidate_consensus_summary.csv) · [Model agreement](../results/screening/candidate_model_agreement.csv) · [Overlap](../results/screening/candidate_training_overlap.csv)

## 6. Separate molecular-function benchmark

The recovered function archive contains 50,315 rows. Filtering for a canonical sequence, an organism, and at least one molecular-function annotation, then retaining one record per sequence, gives 45,155 eligible proteins. A multi-output ridge model uses log length and 20 amino acid fractions. Its scores rank the presence of five exact terms. The comparison below uses five folds grouped by the first token of the organism name.

<!-- table functions -->

| Recorded function | GO term | Tagged | Mean AUROC | Mean AP |
| --- | --- | ---: | ---: | ---: |
| Dna binding | GO:0003677 | 3,102 | 0.7517 | 0.1700 |
| Triacylglycerol lipase activity | GO:0004806 | 88 | 0.7244 | 0.0051 |
| Atp binding | GO:0005524 | 7,234 | 0.7598 | 0.3682 |
| Hydrolase activity | GO:0016787 | 328 | 0.6431 | 0.0138 |
| Hydrolase activity, acting on ester bonds | GO:0016788 | 51 | 0.7949 | 0.0356 |

<!-- end functions -->

AP denotes average precision. AUROC evaluates discrimination over all score thresholds, while AP summarizes precision as recall increases. For rare terms, a model can rank many untagged examples below tagged examples and still return many untagged proteins early in a search. Missing tags can reflect incomplete curation. The function analysis does not validate the historical screen or identify PET activity.

[Archive coverage](../results/function/coverage.csv) · [Length-only comparison](../results/function/summary.csv) · [Eligibility and reproduction limits](../results/function/README.md)

## 7. Transition to experimental outcomes

Of 74 distinct sequences linked to PET in the source records, the original sequence filter excluded ten. The [audit](../results/pet/omitted.csv) identifies those records for review. An association can refer to a parent polymer, an intermediate product, or a broader organism-level observation. A binary source label cannot distinguish them.

The [PET study](STUDY.md) starts from published assays with explicit materials and conditions. It evaluates ranks and activity retained during selection. The [design analysis](FRONTIER.md) uses matched published proteins to construct missing comparisons. Neither stage treats candidate votes as experimental outcomes.
