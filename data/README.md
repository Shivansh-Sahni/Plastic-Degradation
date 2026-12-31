# Dataset and source history

[Project overview](../README.md) · [Classification benchmarks](../docs/CLASSIFICATION.md) · [Result files](../results/README.md)

## Original classification dataset

The [training snapshot](processed/complete_data.csv) is the starting point for both evaluation pipelines. The [audit report](../results/audit.json) records its SHA-256 digest and missing fields. The [data dictionary](DATA_DICTIONARY.md) describes all 12 columns.

| Historical label | Source | Rows | Distinct sequences | Missing ≥1 taxonomy rank¹ | Plastic recorded |
|---|---|---:|---:|---:|---:|
| 1 | PlasticDB and PMBD | 8,370 | 7,663 | 1,687 | 122 |
| 0 | Random bacterial proteins from NCBI | 8,000 | 7,996 | 207 | 0 |

¹ Phylum, class, order or family. A model can exploit the different patterns of missing data. Random controls lack experimental confirmation of non-degradation. The historical candidate files use `-1` for unlabeled rows. The training code rejects that value.

The table contains 419 repeated sequence groups spanning 1,130 rows. No sequence appears with both labels. The baseline comparisons retain every row. The clustered benchmark keeps one row per exact sequence.

## Inputs preserved from the original repository

- [PlasticDB](raw/plasticdb/) contains the original FASTA, matching text copy and degrader TSV.
- [PMBD](raw/pmbd/) contains the original `hmmermaterial` FASTA and matching text copy. PMBD stands for Plastics Microbial Biodegradation Database.
- [Combined enzyme export](raw/PlasticDB%20%26%20PMDB%20Enzyme%20Information.csv) retains the historical filename, including its “PMDB” spelling. Its 8,499 rows cover every positive sequence in the training snapshot, including multiplicity. The filter can be reproduced as described below. Its original rationale remains uncertain.
- [Microbe workbook](raw/downloadmicrobes.xlsx) is an original reference file. Neither pipeline reads it.

The control sequence column matches the historical 8,000-row random bacterial protein export in order. The separate control export is redundant for running these analyses. Original database releases, sampling query, row-level evidence and taxonomy retrieval history are incomplete. The repository supports rerunning the analyses from the snapshot. Reconstructing the snapshot from current live databases would require additional provenance.

## Reconstructing the training labels

1. The combined export begins with 8,280 PMBD records followed by 219 PlasticDB records. For the historical comparison, blank the PMBD polymer column because it was absent from the downstream training data. This step applies to a copy.
2. In the [PlasticDB association table](raw/plasticdb/degraders_list.tsv), identify sequences linked to at least one “No” in the field `Degradation extrapolated from enzyme`. The field describes how an association was inferred. It cannot be interpreted as a negative assay.
3. Removing these sequences from the combined export excludes 129 rows representing 90 distinct sequences. Eight sequences carried both “Yes” and “No” across their associations. The rule applies across materials, so a flag attached to one association can suppress another.
4. Compare the retained organism, sequence, and polymer values, including order and multiplicity, with all 8,370 positive rows. The [replay](../src/plastic_degradation/pet/provenance.py) checks exact agreement. The 8,000 historical controls complete the snapshot. No model treats the unlabeled candidate sentinel as a negative example.

The [flow table](../results/pet/flow.csv) and [omission ledger](../results/pet/omitted.csv) quantify the consequences. Ten of 74 PET-linked sequences were removed. A PET database association can describe different biochemical steps. Restoring all ten as confirmed polymer hydrolases would require evidence the archive does not provide.

## Downstream data resources

| Resource | Analysis unit | Availability |
| --- | --- | --- |
| [Family screening](../results/README.md#historical-family-screening) | Sequence and archived model votes | Aggregates published. Source exports required for a rebuild. |
| [Molecular function](../results/function/README.md) | Eligible protein and explicit GO annotations | Aggregate tables and input digest. Original annotation export required for refitting. |
| [PET assays](pet/README.md) | Construct, material, condition, and time | Public source workbooks and endpoint definitions |
| [Chemical and structural features](discovery/README.md) | Source association or measured protein | Curated evidence and cached descriptors |
| [Design and ranking](frontier/README.md) | Published comparisons and proposed intermediates | Frozen search summaries, likelihoods, geometry, and ordering proofs |

Keep raw files byte-for-byte intact. Store any new cohort under a new version with retrieval dates, accessions, evidence levels, source terms and a transformation log.
