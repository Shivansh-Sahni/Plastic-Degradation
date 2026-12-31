"""Regression, disjointness, calibration and generator tests for the discovery extension."""

import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from plastic_degradation.discovery import (
    archive,
    biochemistry,
    function,
    screens,
    sensitivity,
    simulate,
)
from plastic_degradation.pet.inputs import engineered

RESULTS = Path("results/discovery")


class ArchiveTests(unittest.TestCase):
    def test_coverage(self):
        x = archive.read(Path("data"))
        self.assertEqual((len(x), x.sequence_id.nunique(), x.Plastic.nunique()), (413, 208, 35))
        self.assertEqual((x.environment == "missing").sum(), 261)
        self.assertEqual(
            x.loc[x.Plastic.eq("PET"), "chemistry"].unique().tolist(), ["aromatic_ester"]
        )
        self.assertEqual(x.loc[x.Plastic.eq("PE"), "chemistry"].unique().tolist(), ["carbon"])
        self.assertTrue(x.loc[x.Enzyme.eq("PETase"), "name_bin"].eq("unclassified").all())
        self.assertEqual(archive.overlap(x).query("both").taxon.unique().tolist(), ["Bacillus"])

    def test_transitive_publication_exclusion(self):
        df = pd.DataFrame(
            {"sequence_id": ["a", "b", "b", "c", "d"], "ref_id": ["x", "x", "y", "y", "z"]}
        )
        z = archive.components(df.iloc[[0, 3, 4]], df)
        self.assertEqual(z[0], z[1])
        self.assertNotEqual(z[0], z[2])

    def test_function_rows_are_unique_and_no_ontology_expansion(self):
        item = {
            "Sequence": "ACD",
            "Organism": "First second",
            "GO_Annotations_MF": str(
                [
                    None,
                    {
                        "id": "GO:0016788",
                        "name": "ester",
                        "namespace": "molecular_function",
                        "parents": ["GO:0016787"],
                    },
                ]
            ),
        }
        x, y, group, counts = function.extract(
            [
                item,
                item,
                dict(item, Sequence="AAX"),
                dict(item, Sequence="DD", GO_Annotations_MF="[None]"),
            ]
        )
        self.assertEqual(counts["retained"], 1)
        self.assertEqual(counts["noncanonical"], 1)
        self.assertEqual(group.tolist(), ["First"])
        self.assertEqual(y.tolist(), [[0, 0, 0, 1, 0]])
        self.assertAlmostEqual(x[0, 1:].sum(), 1)

    def test_tag_totals(self):
        summary = pd.read_csv("results/function/summary.csv")
        self.assertEqual(summary.n.unique().tolist(), [45155])
        self.assertEqual(
            summary.loc[summary.term.eq("GO:0016788"), "tagged"].unique().tolist(), [51]
        )
        self.assertTrue(summary.valid_folds.eq(5).all())


class PatternTests(unittest.TestCase):
    def test_overlapping_motifs(self):
        self.assertEqual(biochemistry.describe("GASAGASAG")["motif_count"], 2)
        with self.assertRaises(ValueError):
            biochemistry.describe("AX")

    def test_family_permutation_control(self):
        scores = pd.read_csv(RESULTS / "film_patterns.csv")
        self.assertTrue(scores.family_p.ge(scores.raw_p).all())
        self.assertEqual(len(scores), 19)
        self.assertEqual(scores.n.unique().tolist(), [48])

    def test_identity_exclusion(self):
        a = pd.read_csv(RESULTS / "design_folds.csv")
        self.assertEqual(len(a), 162)
        b = a[a.split.eq("parent_plus_identity")]
        self.assertLess(b.closest_identity.max(), 0.9)
        self.assertEqual(b.parent.nunique(), 29)
        self.assertEqual(b.sample_id.nunique(), 81)
        self.assertLess(b.train_n.min(), 5)

    def test_vectorized_size_control_matches_independent_ridge(self):
        rng = np.random.default_rng(293)
        x = rng.normal(size=(15, 5))
        x[:, 0] = 7.0
        y = rng.uniform(size=15)
        train = np.array([[0, 3, 4, 5], [1, 3, 5, 9]])
        test = np.array([12, 13, 14])
        batch = sensitivity.batch_ridge(x, y, train, test)
        for i, t in enumerate(train):
            ref = make_pipeline(StandardScaler(), Ridge(alpha=10.0, solver="cholesky"))
            p = ref.fit(x[t], y[t]).predict(x[test])
            np.testing.assert_allclose(batch[i], np.maximum(p, 0))


class ScreenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.meta, cls.raw = engineered(Path("data/pet"))
        cls.training, cls.selected = screens.split(cls.meta, cls.raw)

    def test_discovery_excludes_all_final_sequences(self):
        self.assertEqual(len(self.training), 191 * 32)
        self.assertFalse(set(self.training.seq_hash) & set(self.meta.seq_hash))
        self.assertEqual(self.selected.seq_hash.nunique(), 58)
        self.assertEqual(set(self.training.rnd), {"RND2", "RND3", "RND4"})

    def test_future_measurements_cannot_change_training(self):
        changed = self.raw.copy()
        changed.loc[changed.rnd.eq("RND5"), "activity"] = 0.0
        a, b = screens.split(self.meta, changed)
        pd.testing.assert_frame_equal(a, self.training)
        pd.testing.assert_frame_equal(b, self.selected)

    def test_exchange_and_exhaustive_repair(self):
        self.assertEqual(len(screens.PANELS), 696)
        data = np.zeros(696)
        for p, v in [((0,), 2), ((0, 1), 3), ((1, 2), 4), ((11, 12, 13), 5)]:
            data[screens.INDEX[p]] = v
        winners, h = screens.refine(data)
        self.assertEqual(winners[3], (11, 12, 13))
        self.assertEqual(winners[2], (1, 2))
        self.assertIn("exchange", [x[1] for x in h])
        self.assertIn("repair", [x[1] for x in h])
        self.assertEqual(screens.refine(np.zeros(696))[0][3], (0, 1, 2))
        with self.assertRaises(ValueError):
            screens.refine(np.full(696, np.nan))

    def test_certificate_and_weight_counts(self):
        s = pd.read_csv(RESULTS / "screen_space.csv")
        f = pd.read_csv(RESULTS / "screen_validation.csv")
        for k, g in s.groupby("budget"):
            self.assertEqual(g.simulated_wins.sum(), 500)
            exact = f[f.fit.eq("all") & f.budget.eq(k)].iloc[0]
            self.assertAlmostEqual(g.worst_round_r.max(), exact.worst_round_r)
            self.assertEqual(g.loc[g.worst_round_r.idxmax(), "panel"], exact.panel)

    def test_constant_predictor_scores_zero(self):
        x = np.ones((5, 2))
        x[:, 1] = np.arange(5)
        np.testing.assert_allclose(screens.correlation(x, np.arange(5)), [0, 1])

    def test_rank_simulator(self):
        rng = np.random.default_rng(50)
        noise = rng.normal(size=(3, 8, 8))
        coef, lower = simulate.conditional(np.eye(24), (1, 2, 3), 0.1)
        np.testing.assert_allclose(coef, 0.0)
        np.testing.assert_allclose(lower, np.eye(8))
        a = simulate.sample((coef, lower), np.ones((3, 3)), noise)
        self.assertTrue(((a > 0) & (a < 1)).all())
        self.assertEqual(a.shape, (3, 8, 8))
        y = rng.random((3, 8))
        np.testing.assert_allclose(simulate.energy(y, np.repeat(y[:, None, :], 8, axis=1)), 0)
        with self.assertRaises(ValueError):
            simulate.conditional(np.eye(24), (16,), 0.5)

    def test_profiles_and_observations_remain_distinct(self):
        d = pd.read_csv(RESULTS / "simulation_profiles.csv")
        self.assertEqual(len(d), 58 * 8)
        self.assertEqual(d.in_early_screen.sum(), 58 * 3)
        self.assertTrue((d.q95 > d.q05).all())
        self.assertFalse(d.simulated_mean.equals(d.observed_midrank))
        np.testing.assert_allclose(d.groupby(["round", "target"]).observed_midrank.mean(), 0.5)


if __name__ == "__main__":
    unittest.main()
