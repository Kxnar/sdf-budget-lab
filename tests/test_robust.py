"""Hand calculations and failure cases for the independent mixture verifier."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
import script_paths  # noqa: F401

# isort: split
from robust_study import choices, decision, positive, risks, verify_decision


class RobustTests(unittest.TestCase):
    def test_regret_and_absolute_risk_differ(self):
        losses = [[0, 10], [4, 4], [8, 0]]
        values, regret = risks(losses)
        np.testing.assert_allclose(regret, [8.2, 3.2, 6.2])
        np.testing.assert_allclose(values.max(axis=1), [9, 4, 7.2])
        expected = dict(low=1, nominal=3, high=3, robust=2)
        self.assertEqual(choices(losses, [84, 228, 84]), expected)
        # Adding a large uniform baseline changes absolute risk but cancels in regret.
        shifted = np.asarray(losses) + [100, 0]
        self.assertEqual(choices(shifted, [84, 228, 84]), expected)
        self.assertEqual(risks(shifted)[0].max(axis=1).argmin(), 0)
        self.assertEqual(choices(losses, [84] * 3)["nominal"], 2)

    def test_interval_includes_switching_reference(self):
        losses = [[1, 3], [3, 1], [1.75, 1.75]]
        for lo, hi in [(0, 1), (0.25, 0.75), (0.5, 0.5)]:
            p = np.linspace(lo, hi, 101)
            v = np.array([u * (1 - p) + n * p for u, n in losses])
            np.testing.assert_allclose(risks(losses, lo, hi)[1], (v - v.min(axis=0)).max(axis=1))

    def test_bad_inputs(self):
        for data in ([], [[1]], [[1, -1]], [[np.nan, 1]], [[1, np.inf]]):
            with self.assertRaises(AssertionError):
                risks(data)
        for lower, upper in [(-1, 1), (1, 0), (0, 2), (np.nan, 0)]:
            with self.assertRaises(AssertionError):
                risks([[1, 2]], lower, upper)
        for sizes in ([], [0], [84, 84]):
            with self.assertRaises(AssertionError):
                choices([[1, 2]], sizes)
        for value in (0, -1, float("nan"), float("inf")):
            with self.assertRaises(AssertionError):
                positive(value)

    def test_saved_choice_must_follow_validation(self):
        menu = [
            dict(candidate=k, fit_u=1, fit_n=1, valid_u=u, valid_n=n, bytes=84, near=0)
            for k, (u, n) in enumerate([(0, 10), (4, 4), (8, 0)], 1)
        ]
        trace = [
            dict(fit_loss=1, valid_u=u, valid_n=n, regret=r)
            for u, n, r in [(0, 10, 8.2), (4, 4, 3.2), (8, 0, 6.2)]
        ]
        winners = dict(low=1, nominal=2, high=3, robust=2)
        self.assertEqual(verify_decision(menu, trace, winners), winners)
        with self.assertRaises(AssertionError):
            verify_decision(menu, trace, winners | dict(robust=1))
        for change in [dict(regret=0), dict(fit_loss=2)]:
            with self.assertRaises(AssertionError):
                verify_decision(menu, [trace[0] | change, *trace[1:]], winners)

    def test_guardrails_and_control_pairing(self):
        cases = [
            dict(policy=p, seed=i, shape="torus", feature=0.1, passed=True)
            for i, p in enumerate(["nominal", "robust"])
        ]
        means = [
            dict(policy="nominal", regret=1, near=1, recall=1),
            dict(policy="robust", regret=1, near=1.05, recall=0.98),
        ]
        self.assertEqual(
            decision(cases, means),
            dict(
                lower_regret=False, near_limit=True, recall_limit=True, lost_controls=[["torus", 0]]
            ),
        )
