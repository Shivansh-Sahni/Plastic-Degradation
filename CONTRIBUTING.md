# Contributing

For the current PET analysis, install the pet extra and run [the full offline checks](docs/REPRODUCTION.md).

Start from the [quickstart](README.md#quickstart). Keep reusable code in `src/plastic_degradation/` and put regression tests in `tests/`. Use a regular package install and reinstall after editing, or set `PYTHONPATH=src` when testing the working tree.

```sh
export PYTHONPATH=src
python -m unittest discover -s tests -v
python -m plastic_degradation data/processed/complete_data.csv
python -m plastic_degradation.verify
python scripts/plot_results.py --check
python -m plastic_degradation.pet --check
python -m plastic_degradation.discovery --check
python scripts/make_explorer.py --check
python scripts/make_screen_reader.py --check
python scripts/check_release.py
```

For changes to evaluation, include the input digest, split unit, seeds, software versions and changed metrics. Write fresh outputs to `runs/`. Review changes against the reference CSVs before replacing anything in `results/`. Regenerate the chart with `python scripts/plot_results.py` if the grouped summary changes.

Preserve original exports. Document any archival redactions or filename changes. Do not add credentials, personal paths, unpublished manuscripts or serialized model objects. See the [reproducibility notes](governance/REPRODUCIBILITY.md) and [research integrity policy](governance/RESEARCH_INTEGRITY.md).
