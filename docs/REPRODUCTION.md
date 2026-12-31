# Reproduction guide

The defaults preserve source data and write under `runs/`. Run commands at the repository root after [installation](../README.md#quickstart). To minimize numerical differences, use one BLAS thread and keep the [pinned environment](../constraints.txt). The primary rerun used Python 3.13.7. Python 3.12.4 also passed the full table comparison using a separate install.

## Classification and source records

The [data guide](../data/README.md) documents acquisition and the historical exclusion rule. From a checkout with the `pet` extra installed, run the following checks before the PET analysis.

```sh
plastic-audit data/processed/complete_data.csv
plastic-verify
python scripts/plot_results.py --check
python scripts/research_tables.py
```

The first command audits the archived CSV. The second checks stored predictions and cluster assignments. The last two check the classification chart and seven published Markdown tables. [Refitting instructions](METHODS.md) cover both holdout and nested models. MMseqs2 is needed only for reclustering. The [family screen](../results/README.md#historical-family-screening) and [protein-function benchmark](../results/function/README.md) explain how access to the original exports affects reproduction.

## Offline study and render

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python scripts/check_release.py
python scripts/make_explorer.py --check
python scripts/make_screen_reader.py --check
python scripts/make_rank_reader.py --check
python -m unittest discover -s tests -v
plastic-pet --check
plastic-discovery --check
plastic-frontier --check
plastic-pet
python scripts/pet_figures.py --results runs/pet --out runs/figures
plastic-discovery
plastic-frontier
python scripts/discovery_figures.py --out runs/figures
python scripts/frontier_figures.py --out runs/figures
```

The [offline explorer](explorer.html) stores the 162 shortlist comparisons locally. Rebuild it with `python scripts/make_explorer.py` under runs/. The release check verifies source and result bytes, key numerical claims, and local documentation links. The study check recreates all tables from the two workbooks, archived exports, manual source facts, and cached model features. It compares tables with relative tolerance 10⁻⁶ and absolute tolerance 10⁻⁷. Rerendered figures may differ in file bytes due to fonts and library versions. The CI workflow verifies the checked-in artwork and tests rendering.

The [discovery extension](DISCOVERY.md) checks a further 28 tables in a separate output directory. The [ordering and hypothesis extension](../data/frontier/README.md) adds 31 tables, 696 exact optima, a sequence file and a [ranking reader](rankings.html). The three figure scripts together produce eight figures in PDF, SVG, and PNG. The discovery figure script uses the checked-in tables. Rebuild the [screen reader](screens.html) with `python scripts/make_screen_reader.py`. It uses only local tables. Its default target is `docs/screens.html`. The [function benchmark](../results/function/README.md) requires the original private archive for refitting and exports aggregate scores only.

## Optional feature regeneration

Use a clean output directory. Original coordinates and model weights are fetched only by explicit commands after consulting their terms. File contents must match [pinned checksums](../data/pet/optional_sources.txt). If an upstream ZIP or coordinate file changes, inspect the source before updating its hash. Cached study analyses remain available.

### Structure checks

```sh
python -m pip install -c constraints.txt '.[pet,structures]'
python scripts/sources.py structure
python scripts/pet_structures.py
```

### Historical source score

Install MMseqs2 separately. The rerun used version `18-8cc5c`. For the earlier full benchmark and verification see [sequence methods](METHODS.md).

```sh
python scripts/transfer.py
plastic-audit data/processed/complete_data.csv
plastic-baselines
plastic-benchmark --data data/processed/complete_data.csv --output-dir runs/benchmark
plastic-verify --results runs/benchmark
```

### Frozen language model

Prepare only the published constructs in the study environment. Use a separate Python 3.12 environment for the optional CPU model. Leave the project environment active when invoking the separate executable. Only local safetensors weights are read.

```sh
python scripts/feature_inputs.py
python scripts/sources.py esm
python3.12 -m venv runs/esm-env
runs/esm-env/bin/python -m pip install torch==2.10.0 transformers==5.0.0 safetensors==0.7.0 numpy==1.26.4
runs/esm-env/bin/python scripts/frozen_esm.py
```

The model was evaluated on CPU in evaluation mode with no sampling. The source checkpoint includes a cached position-ID buffer that Transformers 5 reports as unused. The model uses rotary position embeddings. No trained tensor was reported missing. Compare generated CSVs in `runs/features/` with [the cache](../data/pet/features/), allowing for float and hardware differences. Regeneration of these features is separate from the offline table check.

## Updating the snapshot

1. Use a separate working branch and preserve source files. Check any upstream changes, row identifiers, conditions, and data rights.
2. Regenerate and compare outputs. Review changes in numerical claims, sensitivity analyses, captions, and attribution before replacing a reference. Check the design IDs on plots against the pair table.
3. Only after review, run `python scripts/check_release.py --refresh-manifest` to record intentional changes. Run all offline checks again. Do not include private archives, correspondence, external coordinates, or model weights in the release.

The original family and consensus exports remain external to this checkout. The six legacy screening tables require those private inputs to rebuild. This limitation does not affect any of the 42 PET study tables.

## Optional review coverage check

Download the unmodified PRO-34-e70282-s002.xlsx supplement from [Ahituv et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432417/) into `runs/`. Run `python scripts/check_panda.py runs/PRO-34-e70282-s002.xlsx`. The file is external to the repository. The script checks the exact hash and original rows 166–169. It uses the sheet’s literal UniName field, paper title, °C, pH, hours, and µM. It reports only aggregate counts and ratios. The test does not require matched substrate dose, surface area, matrix, or crystallinity. The 30 distinct names in the temperature window are field values, not a count of independent scaffolds. Treat this as a separate check of a review dataset, outside the 42-table analysis.
