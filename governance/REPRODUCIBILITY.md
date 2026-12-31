# Reproducibility

Run experiments in a fresh directory under `runs/`. Record input hashes, software versions, parameters, seeds and split assignments alongside the outputs. Never replace an input with its cleaned version.

Use the [methods](../docs/METHODS.md) to compare runs. Preserve one prediction per independent evaluation unit and document any missing predictions. Keep preprocessing, model selection and threshold tuning within the training data.

When updating [reference results](../results/README.md), check all corresponding tables, metadata, documentation and figures together. Keep generated files portable by removing machine-specific paths. Clearly label any inherited outputs and dependencies that are unavailable in a fresh checkout.
