# Dataset and source history

For the measured PET study, start with the [publisher data and evidence register](pet/README.md). The notes below cover the historical classifier.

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
- [Combined enzyme export](raw/PlasticDB%20%26%20PMDB%20Enzyme%20Information.csv) retains the historical filename, including its “PMDB” spelling. Its 8,499 rows cover every positive sequence in the training snapshot, including multiplicity. The original filtering decisions for the remaining 129 rows are undocumented.
- [Microbe workbook](raw/downloadmicrobes.xlsx) is an original reference file. Neither pipeline reads it.

The control sequence column matches the historical 8,000-row random bacterial protein export in order. The separate control export is redundant for running these analyses. Original database releases, sampling query, row-level evidence and taxonomy retrieval history are incomplete. The repository supports rerunning the analyses from the snapshot. Reconstructing the snapshot from current live databases would require additional provenance.

Keep raw files byte-for-byte intact. Store any new cohort under a new version with retrieval dates, accessions, evidence levels, source terms and a transformation log.
