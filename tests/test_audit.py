import csv
import tempfile
import unittest
from pathlib import Path

from plastic_degradation.audit import EXPECTED_COLUMNS, audit_complete_data


def _write_fixture(path: Path) -> None:
    rows = [
        {
            "Organism": "Organism A",
            "Sequence": "ACDE",
            "Plastic": "PET",
            "Sequence Length": "4",
            "Degradation": "1",
            "Tax_ID": "1",
            "Superkingdom": "Bacteria",
            "Kingdom": "Example",
            "Phylum": "P1",
            "Class": "C1",
            "Order": "O1",
            "Family": "F1",
        },
        {
            "Organism": "Organism A duplicate",
            "Sequence": "ACDE",
            "Plastic": "",
            "Sequence Length": "4",
            "Degradation": "1",
            "Tax_ID": "1",
            "Superkingdom": "Bacteria",
            "Kingdom": "Example",
            "Phylum": "P1",
            "Class": "C1",
            "Order": "O1",
            "Family": "F1",
        },
        {
            "Organism": "Organism B",
            "Sequence": "ACDX",
            "Plastic": "",
            "Sequence Length": "3",
            "Degradation": "0",
            "Tax_ID": "2",
            "Superkingdom": "Bacteria",
            "Kingdom": "Example",
            "Phylum": "",
            "Class": "C2",
            "Order": "O2",
            "Family": "F2",
        },
    ]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=EXPECTED_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


class AuditTests(unittest.TestCase):
    def test_reports_duplicates_lengths_and_missing_taxonomy(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            csv_path = Path(directory) / "complete_data.csv"
            _write_fixture(csv_path)

            result = audit_complete_data(csv_path)

        self.assertEqual(result.rows, 3)
        self.assertEqual(result.label_counts, {"0": 1, "1": 2})
        self.assertEqual(result.unique_sequences, 2)
        self.assertEqual(result.duplicate_sequence_groups, 1)
        self.assertEqual(result.rows_in_duplicate_groups, 2)
        self.assertEqual(result.conflicting_label_groups, 0)
        self.assertEqual(result.length_mismatches, 1)
        self.assertEqual(result.missing_taxonomy_by_label, {"0": 1})

    def test_detects_missing_schema_columns(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            csv_path = Path(directory) / "minimal.csv"
            csv_path.write_text("Sequence,Degradation\nACDE,1\n", encoding="utf-8")

            result = audit_complete_data(csv_path)

        self.assertIn("Organism", result.missing_columns)
        self.assertEqual(result.rows, 1)


if __name__ == "__main__":
    unittest.main()
