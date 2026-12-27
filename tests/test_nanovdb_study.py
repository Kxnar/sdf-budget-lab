"""NanoVDB comparison rules, independent of the optional C++ headers."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT  # noqa: F401

# isort: split
from nanovdb_study import MENU, select, verify_band, verify_order


class NanoStudyTests(unittest.TestCase):
    def test_nonmonotone_menu_and_exact_capacity(self):
        sizes = [dict(n=n, float=8193, fp8=8193) for n in MENU]
        sizes[0]["float"] = 8192
        sizes[3]["float"] = 8192
        result = select(sizes, 8)
        self.assertEqual(result["nano_float"], (MENU[3], 8192))
        self.assertEqual(result["nano_fp8"], (0, 0))
        with self.assertRaises(AssertionError):
            select(sizes[:-1], 8)

    def test_load_gate_and_order(self):
        methods = ["a", "b"]
        rows = []
        for r in range(12):
            for j, m in enumerate(methods if r % 4 in (0, 3) else methods[::-1]):
                rows.append(dict(round=r, position=j, method=m, ns=1, load_before=2, load_after=2))
        verify_order(rows, methods)
        for key, value in [("ns", 0), ("load_before", 2.5), ("load_after", 3), ("method", "b")]:
            with self.subTest(key=key), self.assertRaises(AssertionError):
                verify_order([dict(rows[0], **{key: value}), *rows[1:]], methods)

    def test_support_requires_every_stencil_corner_on_both_grids(self):
        volume = np.array([[0.55, 0, 0, 0], [0.49, 0, 0, -0.06], [0, 0, 0, -0.55]])
        grids = {"nano_float": (32, 1), "nano_fp8": (128, 1)}
        verify_band(volume, volume[:1], grids, "sphere")
        with self.assertRaises(AssertionError):
            verify_band(volume, volume[:2], grids, "sphere")
        with self.assertRaises(AssertionError):
            verify_band(volume, volume[:0], grids, "sphere")
