"""Small enumerations for the uniform-volume variance study."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
import script_paths  # noqa: F401

# isort: split
from variance_stats import aggregate, choose, compare, variance_pseudo
from variance_study import check_design, check_trace


class VarianceTests(unittest.TestCase):
    def test_equal_cells_and_pairs(self):
        mc = np.zeros((1, 8, 3))
        grid = np.array(
            [[[x, y, z] for z in (-0.5, 0.5) for y in (-0.5, 0.5) for x in (-0.5, 0.5)]]
        )
        check_design("grid", grid, mc, 2)
        with self.assertRaises(AssertionError):
            check_design("grid", grid[:, ::-1], mc, 2)
        mc[0, :4] = 0.25
        reflected = np.tile([[[0.25] * 3, [-0.25] * 3]], (1, 4, 1))
        check_design("antithetic", reflected, mc, 2)
        with self.assertRaises(AssertionError):
            check_design("antithetic", abs(reflected), mc, 2)
        with self.assertRaises(AssertionError):
            check_design("antithetic", reflected, mc, 3)

    def test_check_trial(self):
        # Each row has one label shared across five fields.
        data = np.zeros((8, 9))
        data[:, 3] = 1
        data[0, 4:] = [8, 4, 0, 2, 1]
        row = dict(
            method="mc", seed=240, n=8, choice=4, mae0=1.75, mae1=1.25, mae2=1, mae3=1, mae4=0.875
        )
        check_trace([row], "mc", 2, 40, data, [84] * 5)
        for change in [dict(seed=241), dict(choice=3), dict(mae4=0), dict(n=4)]:
            with self.assertRaises(AssertionError):
                check_trace([row | change], "mc", 2, 40, data, [84] * 5)

    def test_jackknife_against_literal_deletion(self):
        scores = np.array([[1, 2], [2, 6], [3, 3], [5, 8]], dtype=float)
        full = scores.var(axis=0, ddof=1).mean()
        omitted = [np.delete(scores, i, axis=0).var(axis=0, ddof=1).mean() for i in range(4)]
        np.testing.assert_allclose(variance_pseudo(scores), 4 * full - 3 * np.array(omitted))

    def test_variance_and_selection_can_disagree(self):
        constant = np.array([[2, 1]] * 3)
        mc = np.array([[0, 1], [1, 2], [2, 3]])
        reference = np.array([[0, 1], [2, 5]])
        result = compare(constant, mc, [84, 84], reference, paired=True)
        self.assertAlmostEqual(result["variance_delta"], -1)
        self.assertEqual(result["regret_delta"], 2)
        self.assertEqual(result["regret_trial_se"], 0)
        self.assertAlmostEqual(result["regret_reference_se"], 1)
        self.assertEqual(result["bias"], -0.5)
        self.assertAlmostEqual(aggregate([result, result])["regret_reference_se"], 2**-0.5)
        paired = compare(mc, mc, [84, 84], reference, paired=True)
        independent = compare(mc, mc, [84, 84], reference, paired=False)
        self.assertEqual(paired["variance_trial_se"], 0)
        self.assertGreater(independent["variance_trial_se"], 0)

    def test_ties_and_invalid_inputs(self):
        self.assertEqual(choose([[1, 1, 1]], [228, 84, 84])[0], 1)
        for scores in ([], [[np.nan, 1]], [[1, -1]], [[1, np.inf]], [[1]]):
            with self.assertRaises(AssertionError):
                choose(scores, [84, 84])
        with self.assertRaises(AssertionError):
            choose([[1, 1]], [0, 84])
        with self.assertRaises(AssertionError):
            variance_pseudo(np.ones((2, 2)))
        with self.assertRaises(AssertionError):
            compare(np.ones((3, 2)), np.ones((3, 2)), [84, 84], np.ones((1, 2)), paired=True)
