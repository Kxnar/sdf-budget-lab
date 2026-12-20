"""Checks for scalarisation, empirical frontiers and paired evidence."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
import script_paths  # noqa: F401

# isort: split
from pareto_study import decision, fit_score, frontiers, selected_step, timings


def point(name, mae=1, tail=2, miss=0.1, size=228):
    return dict(policy=name, near_mae=mae, near_cvar99=tail, probe_miss=miss, bytes=size)


class ParetoTests(unittest.TestCase):
    def test_dominance_ties_and_cap(self):
        group = [
            point("A"),
            point("tie"),
            point("worse", tail=3),
            point("smaller", tail=3, size=84),
            point("trade", mae=2, miss=0),
        ]
        frontiers(group)
        self.assertEqual([r["front"] for r in group], [True, True, False, True, True])
        self.assertEqual([r["quality_front"] for r in group], [True, True, False, False, True])

    def test_invalid_comparisons(self):
        for group in (
            [],
            [point("A"), point("A")],
            [point("A", miss=2)],
            [point("A", mae=np.nan)],
            [point("A", tail=np.inf)],
            [point("A", size=0)],
        ):
            with self.subTest(group=group), self.assertRaises(AssertionError):
                frontiers(group)

    def test_mixed_units(self):
        # Errors .01, .03. First truth is ignored, second prediction is zero.
        y = np.array([0, -0.03])
        pred = np.array([0.01, 0])
        value = fit_score("balanced", np.abs(y - pred), y, pred, 0.02)
        self.assertAlmostEqual(value, (2 + 0.52 / 0.03 + 5) / 3)

    def test_trace_tie_breaking_and_malformed_records(self):
        trace = [
            dict(policy="tail", threshold=t, objective=1, bytes=size, selected=str(int(t == 1)))
            for t, size in enumerate([228, 84, 84])
        ]
        self.assertEqual(selected_step(trace, "tail", [0, 1, 2], 84, 228), (1, 1))
        for change in (
            dict(objective=0),
            dict(objective=float("nan")),
            dict(bytes=372),
            dict(bytes=85),
            dict(selected="1"),
            dict(threshold=2),
        ):
            with self.subTest(change=change), self.assertRaises(AssertionError):
                selected_step([trace[0] | change, *trace[1:]], "tail", [0, 1, 2], 84, 228)
        with self.assertRaises(AssertionError):
            selected_step(trace[:-1], "tail", [0, 1, 2], 84, 228)

    def test_control_loss_is_seed_specific(self):
        cases = [
            dict(shape="torus", feature=0.1, seed=i, policy=p, passed=True)
            for i, p in enumerate(["balanced", "tail"])
        ]
        result = decision(cases, [point("balanced", mae=0.9, tail=2.1, miss=0), point("tail")])
        self.assertTrue(result["within_tail_limit"])
        self.assertEqual(result["lost_controls"], [("torus", 1)])

    def test_timings_ignore_warmup_and_require_query_checksum(self):
        records = [
            dict(round=i, policy="mean", ns_per_query=i or 999, checksum=3) for i in range(9)
        ]
        self.assertEqual(timings(records, "mean", np.array([1, 2])), (4.5, 3.5))
        with self.assertRaises(AssertionError):
            timings(records, "mean", np.array([2, 2]))
