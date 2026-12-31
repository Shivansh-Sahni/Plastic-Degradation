import tempfile
import unittest
from pathlib import Path

import pandas as pd

from plastic_degradation.homology_benchmark import (
    parse_cluster_tsv,
    sequence_hash,
    write_unique_fasta,
)


class HomologyBenchmarkTests(unittest.TestCase):
    def test_sequence_hash_is_stable(self) -> None:
        self.assertEqual(sequence_hash("ACDE"), sequence_hash("ACDE"))
        self.assertNotEqual(sequence_hash("ACDE"), sequence_hash("ACDF"))

    def test_unique_fasta_deduplicates_sequences(self) -> None:
        frame = pd.DataFrame(
            {
                "Sequence": ["ACDE", "ACDE", "FGHI"],
                "Degradation": [1, 1, 0],
            }
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "unique.fasta"
            unique = write_unique_fasta(frame, path)
            text = path.read_text()
        self.assertEqual(len(unique), 2)
        self.assertEqual(text.count(">"), 2)

    def test_cluster_parser_maps_members(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "clusters.tsv"
            path.write_text("rep1\trep1\nrep1\tmember1\nrep2\trep2\n")
            mapping = parse_cluster_tsv(path)
        self.assertEqual(mapping["member1"], "rep1")
        self.assertEqual(mapping["rep2"], "rep2")


if __name__ == "__main__":
    unittest.main()
