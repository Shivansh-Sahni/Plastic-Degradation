"""Audit the historical CompleteData CSV without third-party dependencies."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass
from pathlib import Path

EXPECTED_COLUMNS = (
    "Organism",
    "Sequence",
    "Plastic",
    "Sequence Length",
    "Degradation",
    "Tax_ID",
    "Superkingdom",
    "Kingdom",
    "Phylum",
    "Class",
    "Order",
    "Family",
)
TAXONOMY_COLUMNS = ("Phylum", "Class", "Order", "Family")
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AMINO_ACIDS = frozenset("BXZJUO")


@dataclass(frozen=True)
class AuditResult:
    path: str
    sha256: str
    rows: int
    columns: list[str]
    missing_columns: list[str]
    malformed_rows: int
    duplicate_columns: list[str]
    label_counts: dict[str, int]
    unique_sequences: int
    duplicate_sequence_groups: int
    rows_in_duplicate_groups: int
    conflicting_label_groups: int
    length_mismatches: int
    empty_sequences: int
    sequences_with_invalid_characters: int
    missing_values: dict[str, int]
    missing_taxonomy_by_label: dict[str, int]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _is_missing(value: str | None) -> bool:
    return value is None or value.strip() == ""


def _normalize_label(value: str | None) -> str:
    if value is None:
        return "<missing>"
    value = value.strip()
    return value if value else "<missing>"


def audit_complete_data(path: str | Path) -> AuditResult:
    """Return structural and data-quality statistics for a CompleteData-style CSV."""

    csv_path = Path(path)
    missing_values: Counter[str] = Counter()
    label_counts: Counter[str] = Counter()
    sequence_counts: Counter[str] = Counter()
    sequence_labels: dict[str, set[str]] = defaultdict(set)
    missing_taxonomy_by_label: Counter[str] = Counter()
    length_mismatches = 0
    empty_sequences = 0
    invalid_sequences = 0
    rows = 0
    malformed_rows = 0

    with csv_path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or []
        for record in reader:
            rows += 1
            if None in record or None in record.values():
                malformed_rows += 1
            for column in columns:
                if _is_missing(record.get(column)):
                    missing_values[column] += 1

            label = _normalize_label(record.get("Degradation"))
            label_counts[label] += 1
            if any(_is_missing(record.get(column)) for column in TAXONOMY_COLUMNS):
                missing_taxonomy_by_label[label] += 1

            sequence = (record.get("Sequence") or "").strip().upper()
            if not sequence:
                empty_sequences += 1
                continue

            sequence_counts[sequence] += 1
            sequence_labels[sequence].add(label)

            reported_length = (record.get("Sequence Length") or "").strip()
            try:
                if float(reported_length) != len(sequence):
                    length_mismatches += 1
            except ValueError:
                length_mismatches += 1

            if set(sequence) - STANDARD_AMINO_ACIDS - AMBIGUOUS_AMINO_ACIDS:
                invalid_sequences += 1

    duplicate_groups = [count for count in sequence_counts.values() if count > 1]
    conflicting_groups = sum(
        1 for sequence, labels in sequence_labels.items() if sequence and len(labels) > 1
    )

    return AuditResult(
        path=str(csv_path),
        sha256=_sha256(csv_path),
        rows=rows,
        columns=columns,
        malformed_rows=malformed_rows,
        duplicate_columns=sorted(k for k, n in Counter(columns).items() if n > 1),
        missing_columns=[column for column in EXPECTED_COLUMNS if column not in columns],
        label_counts=dict(sorted(label_counts.items())),
        unique_sequences=len(sequence_counts),
        duplicate_sequence_groups=len(duplicate_groups),
        rows_in_duplicate_groups=sum(duplicate_groups),
        conflicting_label_groups=conflicting_groups,
        length_mismatches=length_mismatches,
        empty_sequences=empty_sequences,
        sequences_with_invalid_characters=invalid_sequences,
        missing_values={column: missing_values[column] for column in columns},
        missing_taxonomy_by_label=dict(sorted(missing_taxonomy_by_label.items())),
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_path", type=Path, help="CompleteData-style CSV to audit")
    parser.add_argument(
        "--compact", action="store_true", help="emit compact rather than indented JSON"
    )
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    args = _parser().parse_args(list(argv) if argv is not None else None)
    try:
        result = audit_complete_data(args.csv_path)
    except (OSError, csv.Error, UnicodeError) as error:
        _parser().error(str(error))
    print(json.dumps(asdict(result), indent=None if args.compact else 2, sort_keys=True))
    return int(
        any(
            (
                not result.rows,
                result.missing_columns,
                result.duplicate_columns,
                result.malformed_rows,
                set(result.label_counts) != {"0", "1"},
                result.empty_sequences,
                result.length_mismatches,
                result.sequences_with_invalid_characters,
                result.conflicting_label_groups,
            )
        )
    )
