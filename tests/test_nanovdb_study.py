"""NanoVDB comparison rules, independent of the optional C++ headers."""

import sys
import unittest
from collections import defaultdict
from pathlib import Path
from statistics import median

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT

# isort: split
from nanovdb_study import (
    CAPS,
    MENU,
    METHODS,
    SETS,
    SHAPES,
    SPARSE,
    read,
    select,
    verify_band,
    verify_order,
)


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

    def test_published_cells(self):
        self.check_table(ROOT / "docs" / "nanovdb", METHODS)

    def test_sparse_replay(self):
        folder = ROOT / "docs" / "sparse-precision"
        self.check_table(folder, METHODS + SPARSE)
        rows = read(folder / "cells.csv")
        old = read(ROOT / "docs/nanovdb/cells.csv")
        baseline = [r for r in rows if r["method"] in METHODS]
        self.assertEqual(len(baseline), len(old))
        for a, b in zip(old, baseline):
            for k in ("bytes", "queries_sha256", "predictions_sha256", "mae", "max_abs"):
                self.assertEqual(a[k], b[k])

        def key(r):
            return r["shape"], r["kib"], r["method"]

        fields = [key(r) for r in rows if r["status"] == "ok" and r["dataset"] == "near"]
        builds = read(folder / "builds.csv")
        self.assertEqual(fields, [key(r) for r in builds])
        for b in builds:
            self.assertTrue(0 < float(b["seconds"]) < 60)
            for k in ("load_before", "load_after"):
                self.assertTrue(0 <= float(b[k]) < 2.5)
            if b["method"] in SPARSE:
                n = int(b["candidates"])
                self.assertTrue(37449 <= n <= 135753)
                self.assertEqual(8 * n, int(b["oracle_calls"]))
                self.assertLessEqual(1 + 8 * int(b["branches"]), n)

    def check_table(self, folder, methods):
        sizes = read(ROOT / "docs/nanovdb/sizes.csv")
        self.assertEqual(len(sizes), len(SHAPES) * len(MENU))
        cells = read(folder / "cells.csv")
        rounds = defaultdict(list)
        for row in read(folder / "rounds.csv"):
            rounds[row["shape"], int(row["kib"]), row["dataset"]].append(row)
        queries = {}
        for shape in SHAPES:
            menu = [r for r in sizes if r["shape"] == shape]
            for cap in CAPS:
                chosen = select(menu, cap)
                for dataset in SETS:
                    key = shape, cap, dataset
                    passes = rounds.pop(key, [])
                    active = [m for m in methods if m not in chosen or chosen[m][0]]
                    if dataset == "band" and not any(m in chosen for m in active):
                        active = []
                    verify_order(passes, active)
                    for method in methods:
                        row = cells.pop(0)
                        self.assertEqual((row["shape"], int(row["kib"]), row["dataset"]), key)
                        self.assertEqual(row["method"], method)
                        if method not in active:
                            status = "no_fit" if method in chosen else "no_band"
                            self.assertEqual(row["status"], status)
                            self.assertFalse(row["median_ns"] or row["mae"] or row["max_abs"])
                            continue
                        self.assertEqual(row["status"], "ok")
                        self.assertTrue(0 < int(row["bytes"]) <= cap * 1024)
                        if method in chosen:
                            n, size = chosen[method]
                            self.assertEqual((int(row["n"]), int(row["bytes"])), (n, size))
                            self.assertEqual(float(row["voxel_size"]), 2 / n)
                        self.assertTrue(
                            0 <= float(row["mae"]) <= float(row["max_abs"]) < float("inf")
                        )
                        points = int(row["count"]), row["queries_sha256"]
                        group = key if dataset == "band" else (shape, dataset)
                        self.assertEqual(queries.setdefault(group, points), points)
                        if dataset == "band":
                            self.assertTrue(0 < points[0] < 32768)
                        else:
                            self.assertEqual(points[0], 32768)
                        samples = [r for r in passes if r["method"] == method]
                        times = [float(r["ns"]) for r in samples]
                        loads = [
                            float(r[k]) for r in samples for k in ("load_before", "load_after")
                        ]
                        self.assertEqual(float(row["min_load"]), min(loads))
                        self.assertEqual(float(row["max_load"]), max(loads))
                        self.assertEqual(float(row["median_ns"]), median(times))
                        self.assertEqual(float(row["forward_ns"]), median(times[::2]))
                        self.assertEqual(float(row["reverse_ns"]), median(times[1::2]))
        self.assertFalse(cells or rounds)
