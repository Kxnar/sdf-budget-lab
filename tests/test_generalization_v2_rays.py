import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
import script_paths  # noqa: F401

# isort: split
from generalization_v2_rays import decoded_corners, polynomial_roots, signed_intervals, transitions


class SegmentedRayTests(unittest.TestCase):
    def test_narrow_pair(self):
        roots, _, _ = polynomial_roots([0.25 - 1e-12, -1, 1, 0])
        self.assertEqual(len(roots), 2)
        self.assertLess(roots[1] - roots[0], 3e-6)

    def test_tangent(self):
        roots, tangencies, _ = polynomial_roots([0.25, -1, 1, 0])
        self.assertEqual(roots, [])
        self.assertEqual(tangencies, [0.5])

    def test_three_crossings(self):
        roots, _, _ = polynomial_roots([-0.09375, 0.6875, -1.5, 1])
        np.testing.assert_allclose(roots, [0.25, 0.5, 0.75], atol=3e-15)

    def test_near_tangent_signs(self):
        self.assertEqual(len(polynomial_roots([0.25 + 1e-16, -1, 1, 0])[0]), 0)
        self.assertEqual(len(polynomial_roots([0.25 - 1e-16, -1, 1, 0])[0]), 2)

    def test_nearly_repeated_cubic(self):
        c = np.polynomial.polynomial.polymul(
            np.polynomial.polynomial.polymul([-0.5, 1], [-0.500001, 1]), [-0.8, 1]
        )
        self.assertEqual(len(polynomial_roots(c)[0]), 3)

    def test_zero(self):
        self.assertTrue(polynomial_roots([0, 0, 0, 0])[2])

    def test_endpoints_not_interior(self):
        self.assertEqual(polynomial_roots([0, -1, 1, 0])[0], [])

    def test_reversed_signs_fail(self):
        ray = np.array([0, 0, 0, 0, 1, 0, 0, -1, 1])
        self.assertFalse(
            signed_intervals(
                lambda p: np.where(abs(p[:, 0]) < 0.5, 1.0, -1.0),
                ray,
                np.array([-0.5, 0.5]),
                np.array([-0.5, 0.5]),
            )
        )

    def test_decoded_precision(self):
        values = np.array([[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]])
        q = decoded_corners(values, "q8")
        self.assertTrue(np.all(np.isfinite(q)))
        self.assertTrue(
            np.array_equal(decoded_corners(values, "f32"), values.astype(np.float32).astype(float))
        )

    def test_higher_order_interface_sides(self):
        ray = np.array([0, 0, 0, 0, 1, 1, 1, 0, 1])
        corners = np.array([[bool(c & 1), bool(c & 2), bool(c & 4)] for c in range(8)], dtype=float)
        for degree in (2, 3):
            values = np.prod(corners[:, :degree] - 0.5, axis=1)
            segments = np.array(
                [[0, 0.5, 0, 0, 0, 1, 1, 1, *values], [0.5, 1, 0, 0, 0, 1, 1, 1, *values]]
            )
            result = transitions(segments, ray)
            if degree == 2:
                self.assertEqual(len(result["roots"]), 0)
                np.testing.assert_array_equal(result["tangencies"], [0.5])
            else:
                np.testing.assert_array_equal(result["roots"], [0.5])
                self.assertEqual(len(result["jumps"]), 0)
            self.assertFalse(result["ambiguous"])


if __name__ == "__main__":
    unittest.main()
