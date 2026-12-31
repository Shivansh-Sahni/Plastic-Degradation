# Does a PET film screen pick the right enzyme for powder?

**Water Is Life · Computational study of PET hydrolysis**

An enzyme can rank highly on one form of polyethylene terephthalate (PET) and lose its lead on another. This project measures the cost of that mismatch using published activity measurements, including a second round of measurements on the same computationally designed proteins.

[Study report](docs/STUDY.md) · [Screen search](docs/DISCOVERY.md) · [Assay explorer](docs/explorer.html) · [Methods](docs/ANALYSIS.md) · [Source data](data/pet/README.md) · [Results index](results/pet/README.md) · [Reproduce](#quickstart)

![Film and powder ranks versus a later powder assay, with performance retained when one to three designs advance](docs/figures/01-retest.png)

**Among 58 already selected TfCut2 designs**, advancing one design from each earlier round and condition retained **93.4%** of the best observed round-5 powder activity when selection used powder, **81.1%** using film, and **61.5%** in expectation with random selection. These are averages of 24 within-group comparisons across three rounds and eight settings. They describe a retrospective decision for a selected set. They are neither percentage PET conversion nor a yield estimate for a new library.

- **What changes with the design?** In nine matched parent–variant pairs, the two materials gave opposite directions of mean change in 14 of 36 comparisons at 50 °C. Only four reversals had nonoverlapping duplicate ranges on both materials. [Pair-level evidence](results/pet/paired_effects.csv)
- **What happens at 30 °C?** In a separate buffered panel, 611 led on crystalline powder in phosphate at nominal pH 7.5. LCC ICCG led in HEPES at the same nominal pH. Film favored LCC ICCG in both. [Buffer comparisons](results/pet/buffers.csv)
- **Where did the project start?** Replaying the historical sequence filter accounts for the loss of 10 of 74 unique PET-linked sequences, including the only two labeled Marine. [Source audit](results/pet/omitted.csv) · [Earlier sequence benchmarks](docs/METHODS.md)

The core datasets come from [Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3) and [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x). [Ahituv et al.](https://doi.org/10.1002/pro.70282) already compared rank transfer across PET forms. The focus here is selection under a fixed budget, later measurements, and matched design effects. This is secondary research. No new enzyme was produced or tested. The data do not establish performance in natural water.

## How much screening is enough?

The [extended analysis](docs/DISCOVERY.md) used 191 earlier designs to choose small screening panels. The search recursively exchanged settings, checked every candidate at each budget, and compared the fixed choices with 58 later retests. The selected three-setting powder screen achieved mean correlation **0.867** with later powder rankings, versus **0.855** for all eight powder settings. The uncertainty range for the difference spans zero. This comparison is exploratory.

![Screen selection, parent-block sensitivity, and rank simulation error](docs/figures/05-screen-search.png)

| Question | Evidence |
|---|---|
| Which combinations did the search consider? | [Explore 696 panels and simulated profiles](docs/screens.html) · [Search history](results/discovery/screen_trace.csv) |
| How much does relatedness affect predictions? | [Parent and identity holdouts](docs/figures/06-relatedness.png) · [Condition scores](results/discovery/design_conditions.csv) |
| What do sequence and surface properties explain? | [19 feature tests](results/discovery/film_patterns.csv) · [Model and crystal comparisons](results/discovery/structure_agreement.csv) |
| Are enzyme names or taxon labels more informative? | [Archive chemistry](data/discovery/README.md) · [Blocked analysis](results/discovery/archive_prediction.csv) |
| Can a historical functional annotation be predicted? | [Separate GO benchmark](results/function/README.md) |

The generative model simulates joint assay ranks for published proteins. It does not create new enzyme sequences. Read the [methods](docs/DISCOVERY_METHODS.md) and [result index](results/discovery/README.md) for uncertainty, data overlap, and limitations.

## Inspect individual decisions

Download and open the HTML files locally. Use [screens.html](docs/screens.html) to compare panel budgets and inspect each simulation against observed ranks. Open [explorer.html](docs/explorer.html) locally in a browser. Switch between the retested designs and the three-material comparison. Select temperature, buffer, and shortlist size to see the top choices and compare the measured target values. No server or installation is needed.

## Quickstart

Run at the root of a checkout with Python 3.13. A standard Python 3.11+ install can omit the version constraint file if its versions are unavailable.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -c constraints.txt '.[pet]'
python -m unittest discover -s tests -v
python scripts/check_release.py
plastic-pet --check
plastic-discovery --check
python scripts/pet_figures.py
python scripts/discovery_figures.py
```

After installation the commands above work offline. The two checks rebuild 42 primary tables and 28 exploratory tables in temporary directories and compare them with the references. Use `plastic-pet` and `plastic-discovery` to keep fresh outputs under `runs/`. Figures go to `runs/figures/` in PDF, SVG, and 300 dpi PNG. [Optional feature regeneration](docs/REPRODUCTION.md) covers frozen ESM-2, structural descriptors, and MMseqs2. [Figure notes](docs/FIGURES.md) explain the plots.

## Original computational project

The training snapshot has 16,370 rows and 15,659 unique sequences. Only 122 rows have a polymer name. A nested classifier at the 30% MMseqs2 setting achieved 85.7% balanced accuracy for historical database membership. The random control proteins have unknown activity. This endpoint differs from polymer hydrolysis. See the [grouped benchmark](results/benchmark/homology_benchmark_summary.csv), [family screen](results/README.md), [archival note](archive/README.md), and [data dictionary](data/DATA_DICTIONARY.md).

## Research status

Use the [sources and attribution](data/pet/README.md) and [bibliography](docs/references.bib) when reusing results. Record the commit and [file hashes](checksums.sha256). No project-wide license has been granted. Existing third-party licenses apply to their respective materials. Read the [contribution guide](CONTRIBUTING.md) and [research integrity notes](governance/RESEARCH_INTEGRITY.md) before proposing changes.
