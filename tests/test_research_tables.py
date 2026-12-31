"""Check the numerical summaries and the boundaries of Markdown updates."""

import json
import unittest

from scripts.research_tables import ROOT, TARGETS, read, render, tables


class DocumentationTests(unittest.TestCase):
    def test_public_tables_and_unchanged_prose(self):
        results = tables()
        for name, keys in TARGETS.items():
            page = (ROOT / name).read_text(encoding="utf-8")
            self.assertEqual(render(page, keys, results), page)
        original = "intro\n<!-- table grouped -->\nold\n<!-- end grouped -->\nlast line"
        revised = render(original, ["grouped"], results)
        self.assertTrue(revised.startswith("intro\n"))
        self.assertTrue(revised.endswith("\nlast line"))
        self.assertEqual(render(revised, ["grouped"], results), revised)
        with self.assertRaises(ValueError):
            render(original + original, ["grouped"], results)

    def test_input_history(self):
        counts = []
        for name in ("pmbd/hmmermaterial.fasta", "plasticdb/PlasticDB.fasta"):
            with (ROOT / "data/raw" / name).open("rb") as f:
                counts.append(sum(line.startswith(b">") for line in f))
        self.assertEqual(counts, [8280, 219])
        flow = {r["stage"]: int(r["rows"]) for r in read("pet/flow")}
        audit = json.loads((ROOT / "results/audit.json").read_bytes())
        self.assertEqual(sum(counts), flow["combined archive"])
        self.assertEqual(sum(counts) - flow["removed by sequence rule"], audit["label_counts"]["1"])
        self.assertEqual(audit["rows"] - audit["missing_values"]["Plastic"], 122)
        self.assertEqual(audit["label_counts"], {"0": 8000, "1": 8370})
        self.assertEqual(audit["unique_sequences"], 15659)

    def test_family_input_union(self):
        membership = read("screening/candidate_family_membership")
        self.assertEqual(sum(int(r["unique_sequences"]) for r in membership), 143822)
        self.assertEqual(
            sum(int(r["families_per_sequence"]) * int(r["unique_sequences"]) for r in membership),
            sum(int(r["unique_sequences"]) for r in read("screening/candidate_family_summary")),
        )

    def test_public_result_inventory(self):
        for directory, count in [("pet", 42), ("discovery", 28), ("frontier", 31)]:
            self.assertEqual(len(list((ROOT / "results" / directory).glob("*.csv"))), count)


if __name__ == "__main__":
    unittest.main()
