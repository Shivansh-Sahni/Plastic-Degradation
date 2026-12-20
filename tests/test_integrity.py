import csv
import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import pandas as pd

from plastic_degradation.audit import EXPECTED_COLUMNS, audit_complete_data, main
from plastic_degradation.baselines import _splits
from plastic_degradation.dataset import validate_training
from plastic_degradation.homology_benchmark import parse_cluster_tsv
from plastic_degradation.screening import candidate_analysis
from plastic_degradation.verify import check_partition


class InputTests(unittest.TestCase):
    def test_invalid_groups_cannot_be_silently_deduplicated(self):
        for seqs, labels in [
            (["AC", "AC"], [0, 1]),
            (["AA", "CC"], [0, -1]),
            (["AA", "CC"], [1, 1]),
            (["AA", None], [0, 1]),
            (["AA", "C C"], [0, 1]),
        ]:
            with self.subTest(seqs=seqs, labels=labels), self.assertRaises(ValueError):
                validate_training(pd.DataFrame({"Sequence": seqs, "Degradation": labels}))

    def test_fractional_length_empty_sequence_and_bad_width_fail_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(EXPECTED_COLUMNS)
                writer.writerow(["org", "AC", "", 2.5, 1] + [""] * 7)
                writer.writerow(["org", "", "", 0, 0])
            report = audit_complete_data(path)
            self.assertEqual(report.empty_sequences, 1)
            self.assertEqual(report.length_mismatches, 1)
            self.assertEqual(report.malformed_rows, 1)
            self.assertEqual(report.missing_taxonomy_by_label, {"0": 1, "1": 1})
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main([str(path)]), 1)

    def test_cluster_conflict(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "clusters.tsv"
            path.write_text("a\tx\nb\tx\n")
            with self.assertRaisesRegex(ValueError, "multiple clusters"):
                parse_cluster_tsv(path)

    def test_missing_model_vote_is_not_a_negative(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "votes.csv").write_text(
                "Sequence,XGBoost_Prediction,KMeans_Prediction,RFC_Prediction\nAC,0,,1\n"
            )
            with self.assertRaisesRegex(ValueError, "binary votes"):
                candidate_analysis(folder, folder)


class FoldTests(unittest.TestCase):
    def test_group_holdouts(self):
        frame = pd.DataFrame(
            {
                "Sequence": list("abcdefghij") * 2,
                "Family": [None, "f", "g", "h", "i"] * 4,
                "Organism": list("abcde") * 4,
                "Degradation": [0, 1] * 10,
            }
        )
        columns = {
            "exact_sequence_grouped": "Sequence",
            "organism_grouped": "Organism",
            "taxonomic_family_grouped": "Family",
        }
        for name, train, test in _splits(frame):
            self.assertEqual(len(set(train) | set(test)), len(frame))
            if name in columns:
                groups = frame[columns[name]].fillna("<missing>")
                self.assertTrue(set(groups.iloc[train]).isdisjoint(groups.iloc[test]))

    def test_fold_integrity(self):
        rows = pd.DataFrame(
            {
                "sequence_sha256": list("abcd"),
                "label": [0, 1, 1, 0],
                "cluster": list("aabc"),
                "probability": [0.1, 0.9, 0.85, 0.2],
                "fold": [1, 1, 2, 3],
            }
        )
        indexed = rows.set_index("sequence_sha256")
        check_partition(rows, indexed.cluster, indexed.label)
        for bad in [
            rows.iloc[1:],
            pd.concat([rows, rows]),
            rows.assign(fold=[1, 2, 2, 3]),
            rows.assign(probability=[-1, 0, 0, 1]),
            rows.assign(label=[1, 1, 1, 0]),
        ]:
            with self.assertRaises(ValueError):
                check_partition(bad, indexed.cluster, indexed.label)
