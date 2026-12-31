# Contributing

Install the `pet` extra for the full research package. See the [reproduction guide](docs/REPRODUCTION.md) for classifier refits, optional input preparation, and the PET analyses.

Start from the [quickstart](README.md#quickstart). Keep reusable code in `src/plastic_degradation/` and put regression tests in `tests/`. Use a regular package install and reinstall after editing, or set `PYTHONPATH=src` when testing the working tree.

```sh
export PYTHONPATH=src
python -m unittest discover -s tests -v
python -m plastic_degradation data/processed/complete_data.csv
python -m plastic_degradation.verify
python scripts/plot_results.py --check
python -m plastic_degradation.pet --check
python -m plastic_degradation.discovery --check
python -m plastic_degradation.frontier --check
python scripts/make_rank_reader.py --check
python scripts/make_explorer.py --check
python scripts/make_screen_reader.py --check
python scripts/check_release.py
```

For changes to evaluation, include the input digest, split unit, seeds, software versions and changed metrics. Write fresh outputs to `runs/`. Review changes against the reference CSVs before replacing anything in `results/`. Regenerate the chart with `python scripts/plot_results.py` if the grouped summary changes.

The [project overview](README.md) and [classification benchmarks](docs/CLASSIFICATION.md) include generated tables. Update the source CSVs only after reviewing the analysis. Use `python scripts/research_tables.py --write` to refresh the marked tables, inspect the Markdown diff, then run `python scripts/check_release.py` to check the published values and links. Keep figures in the [figure catalog](docs/FIGURES.md).

Preserve original exports. Document any archival redactions or filename changes. Do not add credentials, personal paths, unpublished manuscripts or serialized model objects. See the [reproducibility notes](governance/REPRODUCIBILITY.md) and [research integrity policy](governance/RESEARCH_INTEGRITY.md).
