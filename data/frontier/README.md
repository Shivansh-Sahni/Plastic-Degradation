# Inputs for the PET comparison study

Follow the [repository quickstart](../../README.md#quickstart) from the checkout root. `plastic-frontier --check` runs **offline**. It rebuilds the fixed proposals from the verified [source workbooks](../pet/README.md), verifies every ordering witness against the underlying votes, and recomputes the analysis using the frozen reference, model and search summaries here. It does not download, refit or rerun the optional models. The [release checker](../../scripts/check_release.py) verifies input bytes. Normal runs write to `runs/`.

## Rebuild the primary hypotheses and proofs

```sh
plastic-frontier
python scripts/frontier_figures.py
python scripts/prove_pet_orders.py --out runs/order_proofs.json
```

The [proof builder](../../scripts/prove_pet_orders.py) uses SciPy HiGHS integer and linear programs. It checks each witness before saving it. Equivalent optimal orders, multipliers or branch choices can differ across solvers. The checked-in [proofs](order_proofs.json) let [independent code](../../src/plastic_degradation/frontier/orders.py) verify the exact optimum with integer arithmetic without depending on any solver decision. [Definitions and counts](../../docs/RANK_METHODS.md).

[The cohort](../../src/plastic_degradation/frontier/cohort.py) verifies the 81 distinct final-round designs with complete assays, original labels, all four changes and preserved TfCut2 markers. The panel is a closed completion of nine specific recorded comparisons. The FASTA lists only the 18 generated, unmeasured strings. The published endpoints remain in the source workbook. CC and IG are identifiers for paired historical changes. They carry no assertion that the proteins are active. Derived records credit [Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3), under the [source terms](../pet/README.md).

## Optional, computationally heavier checks

Use separate environments from the standard analysis. Set `PYTHONPATH=src` in each environment when running scripts that import the package. The checked-in tables support the offline analysis if the original upstream snapshot changes. Live model downloads, bibliographic results, and device-dependent numeric output are not guaranteed to reproduce earlier bytes.

### Nearest matches

[neighbors.csv](neighbors.csv) contains exact, full-query substring and global unit-cost Levenshtein results. Duplicates are removed within each database. Tied nearest examples are represented by a single hash. A longer protein containing the query would count as a containing match. No local homology threshold is implied.

Four collections come from this repository, including all source workbook sequences irrespective of assay status. External inputs include the [PANDA supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432417/) `PRO-34-e70282-s002.xlsx`, using nonempty `clean_AAseq_resolved` entries, and the [UniProtKB stream](https://rest.uniprot.org/uniprotkb/stream) on December 31, 2026, release 2026_04. Its release header is dated November 4. Use FASTA format with this query.

```text
(ec:3.1.1.101 OR protein_name:PETase OR protein_name:"polyethylene terephthalate" OR protein_name:cutinase OR protein_name:"polyester hydrolase")
```

The [script](../../scripts/check_pet_neighbors.py) enforces all three SHA-256 fingerprints. It will fail on a newer database. A current search should be recorded as a separate dated comparison. These are selected collections, with overlapping records and incomplete coverage of preprints, patents, supplementary libraries and unannotated proteins. UniProt data are governed by its [use terms](https://www.uniprot.org/help/license). No complete external FASTA or PANDA sheet is redistributed here.

```sh
python scripts/check_pet_neighbors.py --uniprot runs/reference.fasta --panda runs/PRO-34-e70282-s002.xlsx --hydb runs/HyDB_public_v0.1.120.zip
```

### Independent corpus and endpoint audit

The seventh collection is [Oussama Chahed, HyDB 1.9](https://doi.org/10.5281/zenodo.22114476), build 0.1.120, August 26, 2026. Its metadata declare [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [helper](../../scripts/check_hydb.py) reads only the observation, sequence and registry tables. No deposited code is executed. It checks two different scopes.

- Pool nonempty strings with explicit redistribution status YES, require each stored hash to match, and deduplicate. That gives 6,245 distinct strings from 8,713 rows across the two sequence tables. Only derived distances and reference hashes are released.
- Pool all nonempty published fingerprints across all three tables for an exact [coverage check](hydb_coverage.csv), including rows without public residue strings. The 6,390 hashes miss both the proposed and the measured states. No restricted sequence was recovered. These scopes overlap and must not be added.

For the [material count](hydb_materials.csv), restrict to nonduplicate records with `counts_direct_pet` equal to YES and `substrate_form` equal to FILM or POUDRE. Preserve the source labels. Missing labels, inconsistent extraction depth and study versions limit coverage. A source identifier with both forms may still lack a common readout, protein or experimental condition.

[lcc_composition.csv](lcc_composition.csv) is a derived subset of that archive. We matched every TPA share and printed spread against [Groseclose et al., supporting information, page 6, Table S3](https://doi.org/10.1021/acscatal.4c04321.s001) for [the 2024 article](https://doi.org/10.1021/acscatal.4c04321). Credit the authors and observe the [supporting file terms](https://creativecommons.org/licenses/by-nc/4.0/). SHA-256 of `cs4c04321_si_001.pdf` is `10dd72c6fab5d831649ab01262ae78eeb18c124b5d90b0240861d96822b9fa5d`. The derived contrasts use LCC-LANL minus LCC-ICCG in percentage points at 68 °C. The sensitivity limits subtract and add both printed spreads to that difference. We do not use them as confidence intervals or assume that the two rounded components sum to exactly 100. The original supporting file stays outside this repository.

### Fixed language-model scores

First run `python -m plastic_degradation.frontier.cohort` with the analysis installation. This writes the frozen input JSON. For the model step we used Python 3.12.4, Torch 2.10.0, Transformers 5.0.0, Safetensors 0.7.0 and NumPy 1.26.4. Save the ten files in [model_sources.txt](model_sources.txt) under `runs/cache/` using the indicated relative names. Each URL points to a pinned revision. Follow the source model terms. The runner requires offline safetensors and checks the input and model hashes.

```sh
python scripts/pet_panel_scores.py --size 8M --cache runs/cache
python scripts/pet_panel_scores.py --size 35M --cache runs/cache
```

[8M](pll_8M.csv) and [35M](pll_35M.csv) contain 99 records each. Each native residue was masked separately with the other 260 present. We averaged the log probability assigned to the actual residue over the chain, the four variable sites and the complementary 257 sites. The chain mean is checked against the weighted components. Positions exclude special tokens. Transformers reports an unused position-ID buffer for the checkpoints. These are sequence compatibility scores from related [ESM models](https://doi.org/10.1126/science.ade2574). Pretraining contamination has not been ruled out. The models never choose the hypotheses.

### Coordinate and exposure checks

Use the [four fixed RCSB files](coordinate_sources.txt) under `runs/cache/`. The heavy calculation used Python 3.12.4, OpenMM 8.6.1, PDBFixer 1.12.0, Biopython 1.89, NumPy 2.6.0, SciPy 1.18.1, pandas 3.0.6 and openpyxl 3.1.5. The neighbor audit additionally used RapidFuzz 4.0.1.

```sh
python scripts/prepare_pet_coordinates.py --cache runs/cache
python scripts/check_pet_geometry.py --cache runs/cache --out runs/geometry
python scripts/audit_pet_coordinates.py --cache runs/cache --poses runs/geometry
```

The [reference table](reference_geometry.csv) can be rebuilt separately with `--references-only` on the last command. The [78 readbacks](geometry.csv) include sequence and coordinate hashes, modeled topology and distances in Å. The local pose files and checkpoints remain in the output directory. A fresh run should start in an empty pose directory. Resuming is suitable only within the same frozen build. Coordinate headers contain dates. CPU iteration order and local side-chain placement can change floating-point results. Inspect sensitivity on regeneration. None of the poses represents an experimental structure of an unmeasured intermediate. See [methods and limitations](../../docs/STRUCTURE_CHECKS.md).

## Literature evidence

[Comparator register](comparators.csv) · [Search terms](searches.csv) · [Exact runs and response hashes](literature_runs.csv) · [Identifiers and flags](literature_index.csv) · [Interpretation](../../docs/PRIOR_ART.md)

```sh
python scripts/search_pet_literature.py --out runs/literature --interval 300
python scripts/search_openalex.py --out runs/literature
python scripts/index_pet_literature.py --cache runs/literature --out runs/literature-index
```

These optional commands access public metadata and require curl. The last command checks search strings, per-page completeness at collection, stored response hashes and unique source IDs. The UTC times in the register describe the actual searches. Metadata hashes cover the selected fields serialized as sorted-key JSON arrays. Raw titles and abstracts are kept out of this repository. Publisher rights and database terms apply.

The join key is lowercased DOI with the resolver prefix removed. When absent, keep the Europe PMC source and ID or OpenAlex ID. The year field is the first available bibliographic year and may differ from the first-publication filter. Query keys are pipe-separated. `abstract_epmc` records availability. The remaining flags are case-insensitive keyword screens on available text, defined in the [indexer](../../scripts/index_pet_literature.py). `effect` includes explicit interaction or rank terms. `missing` includes incomplete data and design vocabulary. `film_and_powder` requires both words. These fields are not inclusion decisions. The [coverage crosswalk](../../results/frontier/comparison_coverage.csv) includes manually chosen methods outside the biology query.
