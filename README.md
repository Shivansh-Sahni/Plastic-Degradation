# Plastic Degradation

**Protein classification, PET hydrolysis analysis, and computational enzyme design**

Python 3.11+ · Package `plastic-degradation-research` · [Automated checks](https://github.com/Shivansh-Sahni/Plastic-Degradation/actions/workflows/check.yml)

[Installation](#quickstart) · [Classification benchmarks](docs/CLASSIFICATION.md) · [Results index](results/README.md) · [Reproduction guide](docs/REPRODUCTION.md) · [References](docs/references.bib)

Plastic Degradation is a Python research package for studying how protein sequences, material properties, and assay conditions inform enzyme selection. The project began with **16,370 protein records** collected from biodegradation databases and a bacterial protein sample. It now includes a separate protein-function benchmark, analysis of published polyethylene terephthalate (PET) hydrolysis measurements, and 18 computationally generated sequence hypotheses.

The analyses answer three different questions. Can a model recognize proteins represented in degradation databases? Which published enzymes perform well on the target PET material? Which missing comparisons would help explain why a sequence change has different effects on film and powder? Each stage uses its own evidence and evaluation criteria.

## 1. Data acquisition and curation

The original project combined 8,280 PMBD records with 219 PlasticDB records. Replaying the historical sequence filter removes 129 of the 8,499 rows and reproduces the retained database records in order. The training snapshot pairs those records with 8,000 bacterial proteins sampled from NCBI.

| Training source | Records | Distinct sequences | Records with polymer labels |
| --- | ---: | ---: | ---: |
| PlasticDB and Plastics Microbial Biodegradation Database (PMBD) | 8,370 | 7,663 | 122 |
| NCBI bacterial controls | 8,000 | 7,996 | 0 |
| **Total** | **16,370** | **15,659** | **122** |

The audit found 419 repeated sequence groups and no conflicting binary labels. Only 122 rows specify a polymer. The control proteins have unknown activity. The classification endpoint is therefore **membership in the historical database-derived class**. The archived snapshot is the reproducible starting point because original retrieval queries and database versions are incomplete.

[Source history](data/README.md) · [Data dictionary](data/DATA_DICTIONARY.md) · [Audit](results/audit.json) · [Filter reconstruction](results/pet/flow.csv)

## 2. Protein classification and candidate screening

The [historical experiments](archive/README.md) explored random forests, gradient boosting, clustering, and support vector machines. The reproducible comparison uses logistic regression to isolate the contributions of sequence length, taxonomy, and short amino acid fragments. The combined model uses all three. Every training fold learns its own sequence vocabulary and feature transformations.

<!-- table classification -->

| Split | Features | Evaluated | Accuracy | Balanced accuracy | AUROC | Average precision |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Random rows | Length | 3,274 | 63.13% | 62.97% | 0.6414 | 0.5587 |
| Random rows | Taxonomy + length | 3,274 | 87.97% | 88.15% | 0.9519 | 0.9617 |
| Random rows | Sequence | 3,274 | 96.12% | 96.17% | 0.9923 | 0.9938 |
| Random rows | Combined | 3,274 | 97.16% | 97.18% | 0.9964 | 0.9969 |
| Organism | Sequence | 2,468 | 94.33% | 95.12% | 0.9878 | 0.9936 |
| Taxonomic family | Sequence | 1,802 | 93.40% | 92.87% | 0.9733 | 0.9794 |
| MMseqs2 50% | Sequence | 15,659 | 91.31% | 91.21% | 0.9644 | 0.9720 |
| MMseqs2 30% | Sequence | 15,659 | 85.73% | 85.67% | 0.9372 | 0.9433 |

<!-- end classification -->

The first six rows report single holdouts on the original records. The last two pool out-of-fold predictions after exact deduplication and nested cross-validation. MMseqs2 grouped sequences at the indicated identity settings with 80% coverage. Whole clusters stayed together. The two protocols also differ in tuning and aggregation, so the score differences cannot be attributed solely to homology.

Accuracy counts correct classifications. Balanced accuracy averages sensitivity and specificity. The area under the receiver operating characteristic curve (AUROC) estimates how often a positive record outranks a randomly selected control, with half credit for ties. Average precision summarizes the precision–recall curve. None measures polymer conversion.

The [family screen](results/screening/candidate_family_membership.csv) contained **143,822 distinct sequences across eight overlapping input files**. The archive preserves votes from XGBoost, a clustering and support vector machine workflow, and random forest. A majority required two positive votes. The [training overlap audit](results/screening/candidate_training_overlap.csv) identifies repeated training sequences. Independent activity labels are unavailable for evaluating those votes.

[All holdouts and recorded votes](docs/CLASSIFICATION.md) · [Validation methods](docs/METHODS.md) · [Cluster assignments](results/benchmark/homology_cluster_assignments.csv)

## 3. Protein function and polymer chemistry

A separate [Gene Ontology benchmark](results/function/README.md) evaluated five molecular-function annotations in 45,155 eligible proteins. Only 51 carried the exact ester-bond hydrolase term. A composition and length model achieved a mean AUROC of 0.795 and average precision of 0.0356 when grouped by organism token. Rare annotations can remain difficult to retrieve even when AUROC appears favorable.

The [polymer evidence analysis](data/discovery/README.md) examined 413 sequence-bearing associations across 35 material labels. The GxSxG pattern occurred in both aromatic and aliphatic polyester groups. A shared motif alone cannot establish substrate specificity. The historical filter also excluded 10 of 74 distinct PET-linked sequences, including the only two with a marine isolation label. These findings motivated a separate analysis using measured PET activity.

## 4. PET hydrolysis and enzyme selection

The PET study starts from two published assay workbooks. The historical candidate votes play no role in assigning activity. PET hydrolysis can release terephthalic acid and related soluble products. Differences in processing, accessible surface, crystallinity, temperature, and solution chemistry complicate comparisons across materials.

| Source | Measurements used | Analysis |
| --- | --- | --- |
| [Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3) | 48-hour UV estimates on film and crystalline powder across temperatures and pH values | Repeated designs, paired changes, and screening decisions |
| [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x) | Chromatographic product measurements on film, amorphous powder, and crystalline powder | Material comparisons, buffer dependence, and time courses |

Each study retains its own units. Comparisons use ranks within a setting or matched changes in the same assay. The analysis accounts for ties, capped measurements, dose exceptions, and duplicate disagreement.

**Retrospective selection.** For 58 designs measured in earlier rounds and again in round 5, the analysis advanced one design per earlier round and setting. Across 24 groups, powder screening retained **93.4%** of the best later powder signal available in each group. Film screening retained **81.1%** and uniform random selection averaged **61.5%**. These percentages describe within-group signal retention. They cannot be interpreted as fractions of PET mass degraded.

**Screen size.** Using 191 earlier designs with no exact final-round sequence, the software evaluated all 696 panels of one to three settings. On the 58 retests, the selected three-setting panel achieved a mean correlation of 0.867 with later powder rankings, compared with 0.855 for all eight powder settings. The uncertainty range for the difference included zero. A conditional model also simulated 512 possible rank profiles per retested design to assess uncertainty in omitted settings.

[Assay sources](data/pet/README.md) · [Retest results](docs/STUDY.md) · [Panel selection and simulation](docs/DISCOVERY.md) · [Assay methods](docs/ANALYSIS.md)

## 5. Limits of a common enzyme ranking

For each protein pair, a setting contributes a vote when its measurements resolve which protein performed better. The software computes the largest possible number of votes satisfied by one total order across all settings. A proposed order and a separately checked upper bound establish each optimum. The calculation sees the outcomes and measures an in-sample limit.

<!-- table orders -->

| Panel | Proteins | Settings | Comparisons | Minimum errors | Best agreement | Largest consistent subset |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Round 2 | 28 | 16 | 3,108 | 250 | 91.96% | 6 |
| Round 3 | 74 | 16 | 41,931 | 8,992 | 78.56% | 6 |
| Round 4 | 89 | 16 | 62,310 | 17,874 | 71.31% | 3 |
| Round 5 | 81 | 16 | 51,581 | 12,618 | 75.54% | 4 |
| Erickson D6 | 18 | 90 | 12,524 | 1,905 | 84.79% | 3 |

<!-- end orders -->

The last column gives the largest group in which every pair has evidence and one order satisfies every comparison. Using round-5 duplicate means, **any five of 81 designs contain a pair that changes order** across the 16 settings. Counting only nonoverlapping duplicate ranges increases the largest consistent group from four to eight.

These five panels yield 696 optimization problems across the different groupings of conditions and measurement rules. They are separate from the 696 screening panels in Section 4.

The analysis assigns the reduction in unavoidable errors to temperature, material, and pH or buffer by averaging over all six orders of introducing those factors. Temperature accounted for the largest share in four panels. In round 2, pH led and many readings tied. These are descriptive contributions to ranking agreement. They do not identify a catalytic mechanism.

[Ordering proofs](docs/RANK_METHODS.md) · [Factor estimates](results/frontier/context_factors.csv) · [Consistent subsets](results/frontier/consistent_subsets.csv) · [Sensitivity analyses](docs/FRONTIER.md)

## 6. Biochemical interpretation and sequence generation

The prediction analyses evaluated amino acid composition, charge-related properties, hydropathy, motifs, protein surface characteristics, sequence relatedness, and protein language model scores. A model combining film measurements with sequence features achieved mean held-out R² of 0.581 for log-transformed powder activity when immediate parents were held together. Excluding close sequence relatives reduced R² to −0.260 and substantially reduced training size. These results limit the use of these scores for selecting new proteins.

The design stage instead targets a specific unresolved comparison. In nine published TfCut2 parent–variant pairs, four positions changed together. At 50 °C, 14 of 36 comparisons showed opposite mean changes on film and powder. Four remained separated on both materials across the duplicate ranges. The measured endpoints alone cannot identify which intervening change explains the reversal.

The [sequence generator](src/plastic_degradation/frontier/cohort.py) groups the two cysteine substitutions together and the other two substitutions together. It constructs one intermediate carrying each block alone on each background. This produces **18 unmeasured protein sequences**. The material comparisons determine the scientific question. The published sequence pairs determine which variants the software constructs. No activity score selects a winner.

- Seven defined reference collections contained no identical proposal. One archive also missed every measured endpoint, which limits what a missing match can establish.
- Two ESM-2 models agreed with 42.3% and 40.7% of measured round-5 pair comparisons when higher sequence likelihood was preferred.
- The structure analysis checked 39 chains under two sulfur-bond assumptions. These 78 template-based calculations assess geometry under restraints. They cannot establish folding, bond formation, or activity.
- In a separate masking analysis of measured comparisons, one intermediate reading sometimes established the existence of a reversal. Accounting for shared measurements reduced the apparent saving to one of 22 additional readings in the main 50 °C analysis.

[Proposal FASTA](results/frontier/proposals.fasta) · [Sequence identities and evidence status](results/frontier/corners.csv) · [Structural checks](docs/STRUCTURE_CHECKS.md) · [Prior work](docs/PRIOR_ART.md)

## Quickstart

Use Python 3.11 or later and run commands from a repository checkout. The following installation uses the pinned Python 3.13 environment on macOS or Linux.

```sh
git clone https://github.com/Shivansh-Sahni/Plastic-Degradation.git
cd Plastic-Degradation
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -c constraints.txt '.[pet]'
```

On other supported Python versions, install with `python -m pip install '.[pet]'`. The installed commands read data relative to the checkout root.

```sh
plastic-audit data/processed/complete_data.csv
plastic-verify
python scripts/check_release.py
python -m unittest discover -s tests
plastic-pet --check
plastic-discovery --check
plastic-frontier --check
```

After installation these checks run offline. The three PET commands reconstruct 42 primary, 28 discovery, and 31 ranking and design tables, plus the proposal FASTA. They use frozen inputs for optional model and coordinate calculations. Run the same commands without `--check` to write fresh results under `runs/`.

## Software and data access

| Task | Command or resource | Requirements |
| --- | --- | --- |
| Audit the training snapshot | `plastic-audit` | Processed CSV |
| Refit the holdout models | `plastic-baselines --output-dir runs/baselines` | Installed `ml` or `pet` dependencies |
| Refit clustered models | [`plastic-benchmark` instructions](docs/METHODS.md) | MMseqs2 on the system path |
| Verify saved classifier predictions | `plastic-verify` | Published predictions and assignments |
| Rebuild archived summaries | [`plastic-screen-summary`](results/README.md) and [`plastic-tags`](results/function/README.md) | Original external exports |
| Rebuild the PET analyses | [Reproduction guide](docs/REPRODUCTION.md) | Publisher workbooks and frozen features in this checkout |
| Inspect plots and individual cases | [Figure catalog](docs/FIGURES.md) and [offline readers](docs/READERS.md) | Download the HTML files and open locally |

## Repository organization

| Path | Contents |
| --- | --- |
| [data](data/README.md) | Source records, processed tables, publisher workbooks, and feature provenance |
| [src/plastic_degradation](src/plastic_degradation/) | Installable Python package and command implementations |
| [scripts](scripts/) | Verification, feature preparation, plotting, and report generation |
| [results](results/README.md) | Metrics, predictions, sensitivity analyses, proof summaries, and sequence files |
| [docs](docs/REPRODUCTION.md) | Methods, interactive readers, interpretation, figures, and bibliography |
| [tests](tests/) | Regression tests and independent checks of mathematical claims |
| [archive](archive/README.md) | Historical notebook exports and recovery notes |

## Research use and attribution

This repository reports computational research and secondary analyses of published experiments. The generated proteins have no measured activity in this project. Experimental superiority, global sequence novelty, and effectiveness in natural water remain unestablished.

For reuse, record the commit and cite the original datasets for the measurements used. The [source register](data/pet/README.md) and [bibliography](docs/references.bib) document attribution. No project-wide license has been granted. Individual sources retain their own terms.

[Contributing](CONTRIBUTING.md) · [Reproducibility](governance/REPRODUCIBILITY.md) · [Research integrity](governance/RESEARCH_INTEGRITY.md)
