"""Adversarial checks for inference with missing material readings and ordering proofs."""

import itertools
import json
import unittest
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from plastic_degradation.frontier import cohort, orders, paths, shared, stress, subsets, validation
from plastic_degradation.pet.inputs import digest

SRC = Path("data/frontier")
OUT = Path("results/frontier")


def result(name):
    return pd.read_csv(OUT / (name + ".csv"))


def reverses(a, b, margin=0):
    x, y = np.subtract(a, b)
    return (x > margin and y < -margin) or (y > margin and x < -margin)


def extremes(box):
    return list(itertools.product(*box))


class MissingReadTests(unittest.TestCase):
    def test_complete_points_and_hidden_axis_exhaustively(self):
        points = list(itertools.product(range(4), repeat=2))
        for a, b in itertools.product(points, repeat=2):
            if not reverses(a, b):
                continue
            for m in points:
                f, c, both = paths.certificate(*(np.column_stack((p, p)) for p in (a, b, m)))

                def event(p, a=a, b=b):
                    return reverses(a, p) or reverses(p, b)

                self.assertEqual(both, event(m))
                self.assertEqual(f, all(event((m[0], u)) for u in range(4)))
                self.assertEqual(c, all(event((u, m[1])) for u in range(4)))

    def test_interval_boxes_against_adversarial_values(self):
        # Integers include both equality boundaries and observations outside each gap.
        left = np.array([[0, 1], [6, 7]])
        right = left[::-1]
        for delta in (0, 1, 2):
            for x, y in itertools.product(
                itertools.combinations_with_replacement(range(8), 2), repeat=2
            ):
                middle = np.array([x, y])
                f, c, both = paths.certificate(left, right, middle, delta)
                full = all(
                    reverses(a, m, delta) or reverses(m, b, delta)
                    for a, b, m in itertools.product(
                        extremes(left), extremes(right), extremes(middle)
                    )
                )
                self.assertEqual(full, both)
                self.assertFalse((f or c) and not full)

    def test_robust_reversal_need_not_have_one_localizable_edge(self):
        a = np.array([[0, 0], [10, 10]])
        b = a[::-1]
        m = np.array([[5, 5], [0, 10]])
        self.assertEqual(paths.certificate(a, b, m), (True, False, True))
        self.assertFalse(paths.opposed(a, m) or paths.opposed(m, b))
        self.assertEqual(paths.certificate(b, a, m), (True, False, True))

    def test_inadmissible_inputs(self):
        a = np.array([[0, 0], [2, 2]])
        for b in [a, np.array([[0, 0], [4, 4]])]:
            with self.assertRaises(ValueError):
                paths.certificate(a, b, a)
        with self.assertRaises(ValueError):
            paths.certificate(a, a[::-1], a, margin=1)
        with self.assertRaises(ValueError):
            paths.intervals([[1, 2], [0, np.nan]], "mean")
        self.assertIsNone(stress.tolerance(a, a[::-1], 1))
        self.assertIsNone(validation.evaluate(a, a, a))

    def test_choice_blind_to_hidden_and_scale_invariant(self):
        a = np.array([[1.0, 1.0], [7.0, 7.0]])
        b = np.array([[2.0, 2.0], [0.0, 0.0]])
        self.assertEqual(paths.choose(a, b), 1)
        self.assertEqual(paths.choose(a * [[20], [5]], b * [[20], [5]]), 1)
        self.assertEqual(paths.choose(a[::-1], b[::-1]), 0)
        self.assertEqual(
            validation.evaluate(a, b, a)["first_material"],
            validation.evaluate(a, b, (a + b) / 2)["first_material"],
        )

    def test_disjoint_common_gaps(self):
        bounds = [np.array([[1, 3], [2, 3]]), np.array([[3, 6], [3, 5]])]
        outcome = shared.common(bounds, np.array([[2, 2], [4, 4]]))
        self.assertFalse(outcome["single_possible"])
        self.assertFalse(outcome["oracle"])

    def test_masks_and_witnesses(self):
        z = paths.inferential_masks()
        self.assertEqual(len(z), 16)
        self.assertTrue((z["rank"] == z.extra_readouts + 4).all())
        self.assertEqual(z.interaction_material_difference.sum(), 1)
        self.assertEqual(z.interaction_film.sum(), 4)
        x = result("witnesses")
        self.assertEqual(len(x), 28)
        self.assertTrue(x.additive.all())
        self.assertEqual(set(x[x.assumption.eq("corners")].reversing_edges), {0})
        self.assertEqual(set(x[x.assumption.eq("midpoint")].reversing_edges), {4})


class OrderingTests(unittest.TestCase):
    def test_consistent_subsets_exhaustive(self):
        # Each pair can be silent, conflicting or resolved one way or the other.
        for states in itertools.product(range(4), repeat=3):
            votes = np.zeros((3, 3), dtype=int)
            for (i, j), bits in zip(itertools.combinations(range(3), 2), states, strict=True):
                votes[i, j], votes[j, i] = bits & 1, bits >> 1
            candidate, count = subsets.largest(votes)
            for size in (3, 2, 1):
                valid = [
                    perm
                    for perm in itertools.permutations(range(3), size)
                    if all(
                        votes[a, b] > 0 and votes[b, a] == 0
                        for a, b in itertools.combinations(perm, 2)
                    )
                ]
                if valid:
                    self.assertIn(tuple(candidate), valid)
                    self.assertEqual(count, len(valid))
                    break

    def test_larger_partial_orders_and_unique_enumeration(self):
        # Compare with the definition directly, including cycles and all ties.
        rng = np.random.default_rng(2301)
        for n in [4, 5, 6]:
            for _ in range(8):
                votes = rng.integers(0, 2, size=(n, n))
                np.fill_diagonal(votes, 0)
                candidate, count = subsets.largest(votes)
                for size in reversed(range(1, n + 1)):
                    valid = [
                        perm
                        for perm in itertools.permutations(range(n), size)
                        if all(
                            votes[a, b] and not votes[b, a]
                            for a, b in itertools.combinations(perm, 2)
                        )
                    ]
                    if valid:
                        self.assertIn(tuple(candidate), valid)
                        self.assertEqual(count, len(valid))
                        break

    def test_lossless_subset_size_and_certificate(self):
        d = result("consistent_subsets")
        self.assertTrue(
            (d.conflicting_pairs + d.silent_pairs + d.one_direction_pairs == d.pairs).all()
        )
        a = d.query('panel=="TfCut2" and view=="mean"').iloc[0]
        self.assertEqual((a.conflicting_pairs, a.pairs, a.max_proteins), (2732, 3240, 4))
        self.assertEqual(sum(map(int, a.widths_low_to_high.split("|"))), 81)
        self.assertEqual(d.query('panel=="TfCut2" and view=="envelope"').max_proteins.item(), 8)

    def test_nontransitive_three_cycle(self):
        v = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
        # A>B, B>C and C>A cannot all hold. One triangle certifies two wins.
        brute = max(
            sum(v[i, j] for i, j in itertools.combinations(order, 2))
            for order in itertools.permutations(range(3))
        )
        self.assertEqual(orders.verify_order(v, [0, 1, 2], [[0, 1, 2, 1]], 1), brute)
        self.assertEqual(orders.verify_order(v.T, [2, 1, 0], [[0, 1, 2, -1]], 1), brute)
        for order, triangles in [
            ([0, 1, 2], []),
            ([0, 1, 0], [[0, 1, 2, 1]]),
            ([0, 2, 1], [[0, 1, 2, 1]]),
            ([0, 1, 2], [[2, 0, 1, 1]]),
        ]:
            with self.assertRaises(ValueError):
                orders.verify_order(v, order, triangles, 1)

    def test_integer_upper_bound_and_ties(self):
        v = np.array([[0, 2], [2, 0]])
        self.assertEqual(orders.verify_order(v, [1, 0], [], 4), 2)
        with self.assertRaises(ValueError):
            orders.verify_order(v, [0, 1], [], 0)

    def test_certificates_and_factor_accounting(self):
        info = json.loads((SRC / "order_proofs.json").read_text())
        detail = result("rank_cells")
        self.assertEqual(len(info), len(detail))
        self.assertEqual(len(detail), 696)
        summary, factors = orders.attribution(detail)
        self.assertTrue((summary.pairwise_upper >= summary.achievable).all())
        self.assertTrue((summary.achievable <= summary.votes).all())
        np.testing.assert_allclose(factors.groupby(["panel", "view"]).share_of_recoverable.sum(), 1)
        for (name, _), g in factors.groupby(["panel", "view"]):
            self.assertEqual(
                g.sort_values("mean_recovered").factor.iloc[-1],
                "medium" if name == "RND2" else "temperature",
            )
        # Reproduce the exception in the opposite-well check, rather than excluding it.
        transfer = (
            result("replicate_transfer").groupby(["panel", "context"]).agreement.mean().unstack()
        )
        self.assertEqual(set(transfer[transfer.temperature < transfer.none].index), {"RND2"})

    def test_shuffle_reference_included(self):
        z = result("shuffled_context").query('method=="all"')
        self.assertEqual(len(z), 16)
        self.assertTrue(z.partitions.eq(128).all())
        self.assertTrue(z.max_shuffled_upper.ge(z.true_pairwise).all())
        self.assertTrue(z[z.panel != "RND2"].shuffled_upper_at_least_true.eq(1).all())
        self.assertTrue(z[z.panel == "RND2"].shuffled_upper_at_least_true.ge(64).all())


class FrozenPanelTests(unittest.TestCase):
    def test_exact_inputs_and_source_status(self):
        d, p, combined = cohort.panel(Path("data/pet"))
        self.assertEqual(
            digest(cohort.model_input(combined)),
            "ca05476945845e419f7a7c499d90d14edbc7c2b18f3425917cf32a82e531c1cd",
        )
        self.assertEqual(cohort.fasta(p), (OUT / "proposals.fasta").read_text())
        q = d[d.evidence.eq("unmeasured_proposal")]
        self.assertEqual(len(q), 18)
        self.assertTrue(q.nearest_source_distance.eq(2).all())
        self.assertEqual(len(p), 36)
        self.assertEqual(p["PF05-P"][203], "N")
        self.assertEqual(p["PF03-IG"][106], "C")

    def test_measured_opposites_and_missingness(self):
        q = result("additional_pairs")
        self.assertEqual((len(q), q.complete.sum()), (128, 119))
        self.assertTrue(q[~q.complete].opposite.isna().all())
        a = q[q.background.ne("additional")]
        self.assertEqual((a.opposite.sum(), a.separated.sum()), (14, 4))
        x = result("observed_routes")
        self.assertFalse(x[["start", "finish"]].eq("PF05").any().any())
        self.assertFalse((x.relative_gap & ~x.both_materials).any())

    def test_independent_archive_misses_known_endpoints(self):
        info = result("external_coverage")
        self.assertEqual(info["items"].sum(), 36)
        self.assertTrue(info.matches.eq(0).all())
        self.assertEqual(result("reference_matches").shape[0], 7)
        z = result("composition_contrast")
        self.assertEqual(z.separated.sum(), 5)
        self.assertTrue(z.LANL_minus_ICCG_percentage_points.gt(0).all())

    def test_proxies_score_measured_pairs_only(self):
        d = result("proxy_agreement").query('axis=="none" and group=="all" and view=="mean"')
        self.assertTrue(d["items"].eq(81).all())
        self.assertTrue(d.votes.eq(51581).all())
        self.assertTrue(d[d.proxy.str.endswith("_mean_log_p")].agreement.lt(0.5).all())

    def test_independent_geometry_readbacks(self):
        a = pd.read_csv(SRC / "geometry.csv")
        self.assertEqual(len(a), 78)
        self.assertEqual(a.id.nunique(), 39)
        self.assertTrue(a.groupby("id").sequence_sha256.nunique().eq(1).all())
        self.assertTrue(a.max_readback_error_A.lt(0.002).all())
        self.assertEqual(a.introduced_sulfur_A.notna().sum(), 38)
        self.assertTrue(a[a.topology.eq("free")].modeled_bridges.eq(0).all())
        self.assertTrue(a[a.topology.eq("paired")].modeled_bridges.gt(0).all())

    def test_literature_search_window_and_coverage(self):
        runs = pd.read_csv(SRC / "literature_runs.csv", dtype=str).set_index("key")
        self.assertEqual(len(runs), 26)
        self.assertEqual(runs.at["01", "query"], runs.at["25", "query"])
        self.assertIn('"de novo"', runs.at["03", "query"])
        self.assertIn('"rank reversal"', runs.at["24", "query"])
        elapsed = datetime.fromisoformat(runs.at["25", "finished"]) - datetime.fromisoformat(
            runs.at["01", "started"]
        )
        self.assertGreaterEqual(elapsed.total_seconds(), 7200)
        scope = pd.read_csv(OUT / "literature_scope.csv", dtype=str).set_index("key")
        self.assertEqual(set(scope.index), set(runs.index))
        self.assertEqual(scope.raw_records.to_dict(), runs.records.to_dict())
        self.assertTrue(scope.distinct_ids.astype(int).le(scope.raw_records.astype(int)).all())
        self.assertTrue(scope.distinct_ids.eq("0").eq(scope.raw_records.eq("0")).all())
        d = result("literature_overlap").set_index("scope")
        self.assertEqual(
            d.loc["union", "distinct_ids"],
            d.loc["epmc", "distinct_ids"] + d.loc["openalex_only", "distinct_ids"],
        )
        self.assertEqual(result("comparison_coverage").doi.nunique(), 48)

    def test_shared_accounting(self):
        q = result("common_gaps")
        self.assertTrue(q.oracle_reads.le(q.policy_reads).all())
        self.assertTrue(q.oracle_reads.ge(q.unseen).all())
        self.assertTrue(q.policy_reads.le(q.both_reads).all())
        d = q.query('source=="designed_50" and view=="mean"').iloc[0]
        self.assertEqual((d.both_reads, d.policy_reads, d.oracle_reads), (22, 21, 21))

    def test_margin_monotonicity(self):
        q = result("margin_sensitivity")
        for _, d in q.groupby(["scope", "view", "temp"]):
            for k in ("full", "eligible", "relative_gap"):
                self.assertTrue(d.sort_values("margin_fraction")[k].is_monotonic_decreasing)


if __name__ == "__main__":
    unittest.main()
