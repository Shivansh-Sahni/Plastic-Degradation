# Protein-function annotation benchmark

A separate check of recovered protein-function work. The historical merged export has 50,315 rows, 50,280 distinct sequence strings, and just six exact sequence strings in common with the historical plastic training set. It does not establish a complete SAFPred run. The comparison below uses a new, simple baseline on the archive.

[Coverage](coverage.csv) · [Fold estimates](folds.csv) · [Summary](summary.csv) · [Code and input hash](../../src/plastic_degradation/discovery/function.py)

## What is predictable?

The target is whether an eligible row explicitly contains each of five molecular-function terms in its saved list. Missing annotations can reflect incomplete curation. The [GO annotation model](https://geneontology.org/docs/go-annotations/) uses an open-world assumption. No ancestral term propagation, experimental evidence filter, taxonomic transfer, or activity labels were added.

For ester-bond hydrolase activity (GO:0016788), only 51 of 45,155 retained sequences carry the exact term. Mean average precision was 0.0356 under the grouped split, with individual folds from 0.0016 to 0.1519. The length-only baseline gave 0.0038. The mean ROC area of 0.795 for the full model obscures the low precision on this rare tag. Neither metric identifies PET hydrolysis. ATP binding, with 7,234 tags, gave mean average precision 0.368. Frequencies, annotation depth, and taxonomic composition differ across labels.

## Procedure

Require a nonempty canonical sequence, organism, and at least one valid molecular-function annotation. Keep the first eligible occurrence of each exact sequence. Compare log length alone with log length plus 20 amino-acid fractions. Fit a multi-output ridge regression with penalty 10 and training-fold standardization. Use continuous scores for ranking, without interpreting them as calibrated probabilities. Average metrics over five shuffled folds or five whole first-organism-token groups assigned by GroupKFold. The latter keeps each token in one fold, but homologs can cross token boundaries. No identifiers, structures, interaction partners, or other annotations are predictors.

## Restricted reproduction

Only aggregate counts and scores are distributed. The original export is a local historical file with incomplete provenance. Its SHA-256 is `ffaeb7da3ce709452966d2bbc81076861db15c80662d901489b48d8ad69fefca`. If available, run from the project root after installing the pet extra.

```sh
plastic-tags /path/to/original/Data.csv --out runs/function
```

The extraction checks bytes before parsing the serialized fields. The public test suite exercises extraction on a small constructed example and verifies aggregate totals. Recreating the three tables requires the original file. The PET study and 28 discovery tables have no dependency on it.
