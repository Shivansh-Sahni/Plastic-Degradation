# Core data dictionary

Schema for `processed/complete_data.csv`.

| Column | Type | Meaning |
|---|---|---|
| `Organism` | string | Source organism or historical organism label |
| `Sequence` | string | Amino-acid sequence |
| `Plastic` | string/null | One or more historical plastic labels; mostly unavailable |
| `Sequence Length` | integer | Number of amino-acid characters |
| `Degradation` | integer | `1`: database-derived positive; `0`: random NCBI control |
| `Tax_ID` | integer/null | NCBI taxonomy identifier |
| `Superkingdom` | string/null | Taxonomic superkingdom |
| `Kingdom` | string/null | Taxonomic kingdom |
| `Phylum` | string/null | Taxonomic phylum |
| `Class` | string/null | Taxonomic class |
| `Order` | string/null | Taxonomic order |
| `Family` | string/null | Taxonomic family |

## Candidate tables

Candidate-family tables generally contain `Sequence`, `Sequence Length`, `Phylum`, `Class`, `Order`, `Family`, and `Degradation`. In these files, `Degradation = -1` is an unlabeled sentinel.

Prediction tables add `Predicted_Degradation` or model-specific prediction columns. A value of `1` is a model classification, not experimental evidence.

## Required future provenance columns

Future rebuilt datasets should add stable record ID, source database, source version, accession, evidence type, evidence citation, assay status, plastic ontology term, sequence hash, cluster ID, split assignment, retrieval date, and processing-version fields.
