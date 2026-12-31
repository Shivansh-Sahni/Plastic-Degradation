# Evidence register

Public sources checked December 30, 2026. Files are listed in the [SHA-256 manifest](../../checksums.sha256). Citations in [BibTeX](../../docs/references.bib) accompany this register. See [methods](../../docs/ANALYSIS.md) for exclusions, endpoints, and limitations.

## Publisher source data

| Local file | Authors and article | Publisher file and scope |
|---|---|---|
| [erickson.xlsx](erickson.xlsx) | Erika Erickson, Japheth E. Gado, Luisana Avilán, et al. [Sourcing thermotolerant poly(ethylene terephthalate) hydrolase scaffolds from natural diversity](https://doi.org/10.1038/s41467-022-35237-x), Nature Communications 13, 7850 (2022). | [Unmodified Source Data](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-35237-x/MediaObjects/41467_2022_35237_MOESM3_ESM.xlsx). D1 and D2 constructs, D3 film, D5 and D7 time, D6 material panel. D4 tests additional pH settings outside the balanced grid. [Supplementary Tables 11–13](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-35237-x/MediaObjects/41467_2022_35237_MOESM2_ESM.pdf) give dose and condition details. |
| [norton_baker.xlsx](norton_baker.xlsx) | Brenna Norton-Baker, Benjamin Fram, et al. [Iterative computational and rational design generates diverse PET hydrolases for plastic depolymerization](https://doi.org/10.1038/s41467-026-78471-3), Nature Communications 17, 11371 (2026). | [Unmodified Supplementary Data 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-78471-3/MediaObjects/41467_2026_78471_MOESM2_ESM.xlsx). Use the designs and activity sheets. Join by round and identifier. Round 5 includes other designs outside the focal lineage. |

Both articles state [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Retain the articles’ authorship, copyright notices, and any separate credit-line restrictions. The included workbooks are byte-preserved. Derived tables and graphics select observations, rename fields, and compute new combinations and summaries. No endorsement by the source authors is implied.

## Manually curated facts

- [reference_map.csv](reference_map.csv) connects 34 exact reference strings in the [archived TSV](../raw/plasticdb/degraders_list.tsv) to bibliographic checks. Hash the unmodified UTF-8 Ref value after TSV parsing. Row R06 contains three citations. R01/R19 and R26/R33 repeat papers. R22 is unpublished. There are 31 distinct primary DOIs and two additional DOIs in the composite field. Metadata matching does not establish that an enzyme was purified or tested on intact PET. The review-depth field distinguishes targeted reading and article extraction from metadata triage.
- [marine.csv](marine.csv) transcribes [Meyer Cifuentes et al.](https://doi.org/10.3389/fbioe.2022.930140), Figure 4 and accompanying text. 72 h, PBS pH 7.4, 30 °C, triplicates. The numbering crosses over. [UUT36764.1](https://www.ncbi.nlm.nih.gov/protein/UUT36764.1) maps to OK558825.1 and Ple629. [UUT36763.1](https://www.ncbi.nlm.nih.gov/protein/UUT36763.1) maps to OK558824.1 and Ple628. Both GenBank translations were compared exactly with the archived sequences. Retain the reported plus/minus values. No numeric film result was inferred.
- [matrices.csv](matrices.csv) transcribes the means in [Palacios-Mateo et al.](https://doi.org/10.1186/s43591-025-00132-x), [Supplementary Table S1](https://static-content.springer.com/esm/art%3A10.1186%2Fs43591-025-00132-x/MediaObjects/43591_2025_132_MOESM1_ESM.docx). LCC ICCG, 24 h. Temperatures come from the methods. Preserve authors’ reported totals independently of rounding in the components. Derived MHET molar shares use TPA + MHET. Net totals subtract same-matrix, same-dose, no-added-fiber values only where available. Do not infer a zero buffer blank or attribute a difference between 55 °C sludge and 70 °C buffer to matrix alone.

## Model and structure features

The [feature directory](features/) is a cache of derived values. The main pipeline needs no download. [Optional input hashes](optional_sources.txt) cover upstream files used in regeneration.

| Files | Origin and meaning |
|---|---|
| `source_scores.csv` and `withheld.csv` | Classifier refit after joint clustering. The latter records hashes of excluded historical sequences, component representatives, and labels. |
| `design_scores.csv` and `film_embeddings.csv` | [ESM-2, 8M](https://huggingface.co/facebook/esm2_t6_8M_UR50D) frozen masked scores and sequence embeddings. No weights are distributed. |
| `structure_features.csv` and `xray_check.csv` | [Published models](https://github.com/beckham-lab/AlphaFold-PETase-PDBs/tree/3e6899898e4bff6874d915ba30d6cdb3ad5a2138) and [RCSB PDB](https://www.rcsb.org/) crystal structures 7QJM through 7QJT. Model archive notes specify theoretical modeling and non-commercial research. Model files are excluded. B fields are preserved as read. Areas are in Å² and distances in Å. |

The [original data register](../README.md) covers PlasticDB, PMBD, and NCBI. The project has no blanket redistribution license. Check each source independently before releasing additional files.
