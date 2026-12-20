"""Read historical training labels without reinterpreting candidate rows."""

from pathlib import Path

import pandas as pd

from .audit import AMBIGUOUS_AMINO_ACIDS, STANDARD_AMINO_ACIDS


def validate_training(frame: pd.DataFrame) -> None:
    if set(frame["Degradation"].unique()) != {0, 1}:
        raise ValueError("Training requires both 0 and 1 labels and no unlabeled rows")
    alphabet = STANDARD_AMINO_ACIDS | AMBIGUOUS_AMINO_ACIDS
    for index, sequence in frame["Sequence"].items():
        if not isinstance(sequence, str) or not sequence or set(sequence) - alphabet:
            raise ValueError(f"Invalid or missing uppercase sequence at index {index}")
    if (frame.groupby("Sequence")["Degradation"].nunique() > 1).any():
        raise ValueError("Conflicting labels for the same sequence")


def load_training(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, low_memory=False, keep_default_na=False, na_values=[""])
    validate_training(frame)
    return frame
