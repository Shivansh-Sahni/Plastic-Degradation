"""Audit against raw coordinates, brute-force selections and independent tau calculations."""

import unittest
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

from plastic_degradation.pet import comparators, contrasts, designs, inputs, provenance, ranking
from plastic_degradation.pet.__main__ import compare

SRC = Path("data/pet")
RESULTS = Path("results/pet")


class RankTests(unittest.TestCase):
    def test_tie_boundary_is_exact(self):
        # Two chosen from a three-way tie after one compulsory selection.
        p = np.array([7, 5, 5, 5, 1])
        z = np.array([2.0, 3.0, 9.0, 7.0, 10.0])
        choices = [max(2.0, *pair) for pair in combinations([3.0, 9.0, 7.0], 2)]
        self.assertAlmostEqual(ranking.choice(p, z, 3), np.mean(choices))
        self.assertEqual(ranking.choice(p, z, 1), 2.0)
        self.assertEqual(ranking.choice(p, z, 5), 10.0)

    def test_random_expectation_by_enumeration(self):
        y = np.array([0.0, 0.0, 6.0, 3.0, 2.0])
        for k in range(1, 6):
            expected = np.mean([max(s) for s in combinations(y, k)])
            self.assertAlmostEqual(ranking.choice(np.zeros_like(y), y, k), expected)

    def test_ties_and_constants(self):
        self.assertTrue(np.isnan(ranking.tau(np.zeros(5), np.arange(5))))
        x = np.array([0.0, np.nan, 1.0, 1.0, 2.0, 0.0])
        self.assertAlmostEqual(ranking.tau(x, -x), -1)
        self.assertEqual(inputs.read_measure("500+", 10), (500, 10, True))
        self.assertEqual(inputs.read_measure("500*", 0.1), (500, 0.1, True))
        self.assertFalse(inputs.read_measure(520, 3)[2])
        for bad in [np.nan, -1, "missing"]:
            with self.assertRaises(ValueError):
                inputs.read_measure(bad, 0)

    def test_bootstrap_repeated_ids_equal_explicit_resampling(self):
        # Same resampled IDs across both matrices, including duplicated profiles.
        v = np.array([[1, 1, 3, 4, 5, 6], [6, 5, 4, 3, 2, 1.0]])
        x = {"F": v, "A": np.roll(v, 1, axis=1), "C": np.flip(v, axis=1)}
        got = ranking.paired_bootstrap(x, 40)
        counts = np.random.default_rng(ranking.SEED).multinomial(6, np.ones(6) / 6, size=40)
        for pair in ranking.PAIRS:
            want = []
            for row in counts:
                sel = np.repeat(np.arange(6), row)
                want.append(
                    [kendalltau(x[pair[0]][i, sel], x[pair[1]][i, sel]).statistic for i in range(2)]
                )
            np.testing.assert_allclose(got[pair], want, equal_nan=True, atol=1e-12)

    def test_bad_reference_detected(self):
        with TemporaryDirectory() as a, TemporaryDirectory() as b:
            Path(a, "x.csv").write_text("n\n2\n")
            Path(b, "x.csv").write_text("n\n3\n")
            with self.assertRaises(AssertionError):
                compare(Path(a), Path(b))


class SourceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        inputs.verify_files(SRC)
        cls.seq, cls.f, cls.p, cls.t, cls.diff = inputs.erickson(SRC)
        cls.meta, cls.a = inputs.engineered(SRC)

    def test_grid(self):
        self.assertEqual((len(self.f), len(self.p), len(self.t)), (1950, 1710, 540))
        self.assertTrue(self.diff.empty)
        self.assertEqual(self.p.capped.sum(), 44)
        self.assertTrue((self.p[self.p.capped].material == "F").all())
        self.assertEqual(set(self.f.groupby("enzyme").size()), {30})
        self.assertEqual(self.p.cell.nunique(), 1710)
        self.assertEqual(self.t.cell.nunique(), 540)

    def test_spot_checks(self):
        cell = self.p.set_index("cell")
        self.assertEqual(
            tuple(cell.loc["S47", ["enzyme", "temp", "buffer", "material"]]), ("503", 30, "G9", "C")
        )
        self.assertAlmostEqual(cell.loc["S47", "mg_L"], 201.4113152, places=6)
        self.assertAlmostEqual(self.t.set_index("cell").loc["F30", "mg_L"], 383.182071, places=5)

    def test_primary_result_independent_pivot(self):
        p = self.p[self.p.enzyme != "204"]
        diff = []
        for _, g in p.groupby(["buffer", "temp"]):
            w = g.pivot(index="enzyme", columns="material", values="mg_L")
            r = w.corr(method="kendall")
            diff.append(r.loc["A", "C"] - r.loc["F", "C"])
        self.assertTrue(min(diff) > 0)
        self.assertAlmostEqual(np.mean(diff), 0.3094774801, places=8)

    def test_optimum_reconstruction(self):
        data, summary = comparators.optimum(self.t)
        self.assertEqual(len(data), 3 * 276)
        self.assertAlmostEqual(data[data.setting_611 == "NP7.5"].tau.min(), 0.4703130874, places=8)
        self.assertEqual(summary.query("pair=='AC'")["size"].sum(), 192)

    def test_source_replay(self):
        with TemporaryDirectory() as td:
            provenance.run(SRC, Path(td), self.seq, self.f, self.p)
            r = pd.read_csv(Path(td, "pet_ledger.csv"), dtype={"Enzyme ID": str})
            self.assertEqual(
                (len(r), r.sequence_sha256.nunique(), r.D1.notna().sum()), (86, 74, 24)
            )
            self.assertEqual(
                set(r[r.row_flag.eq("Yes") & r.any_No]["Enzyme ID"]), {"00073", "00105"}
            )
            self.assertFalse(r[r["Isolation environment"] == "Marine"].PET_label.any())

    def test_no_round5_leakage_into_discovery(self):
        q = self.meta[self.meta.complete]
        prior = designs.early_panel(self.a, q)
        self.assertFalse(q.novel_in_r5.any())
        self.assertEqual(prior.groupby("rnd").seq_hash.nunique().tolist(), [4, 30, 24])
        self.assertEqual(len(prior), 58 * 32)
        self.assertTrue(set(prior.seq_hash).issubset(q.seq_hash))
        self.assertTrue(prior.abs_mean_difference.max() < 1e-8)
        self.assertFalse(
            prior.duplicated(["seq_hash", "material", "temp", "ph", "replicate"]).any()
        )

    def test_pairwise_signs(self):
        rows = contrasts.pair_table(SRC, self.meta, self.a)
        tab = rows.pivot(index=["parent", "temp", "ph"], columns="material", values="delta")
        self.assertEqual((tab.F * tab.C < 0).groupby(level="temp").sum().tolist(), [14, 0])

    def test_retest_recovered_using_raw_wells(self):
        # No tie at the top in the powder target comparisons tested here.
        old = designs.early_panel(self.a, self.meta[self.meta.complete])
        new = self.a[(self.a.rnd == "RND5") & (self.a.material == "C")]
        values = []
        for (_, t, h), g in old.groupby(["rnd", "temp", "ph"]):
            proxy = g.groupby(["seq_hash", "material"]).activity.mean().unstack()
            target = (
                new[(new.temp == t) & (new.ph == h)]
                .groupby("seq_hash")
                .activity.mean()
                .loc[proxy.index]
            )
            values.append([target[proxy[k].eq(proxy[k].max())].mean() / target.max() for k in "CF"])
        self.assertEqual(len(values), 24)
        np.testing.assert_allclose(np.mean(values, axis=0), [0.9338783929, 0.8108116665], atol=1e-8)


if __name__ == "__main__":
    unittest.main()
