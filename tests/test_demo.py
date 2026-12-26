"""Check the offline slice data, including optional regeneration and sdf_bench parity."""

import csv
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from hashing import sha
from script_paths import ROOT

DATA = ROOT / "docs/demo/fields.js"
EXPORTER = os.environ.get("SDF_DEMO_EXPORT_EXE")
SHAPES = ("torus", "double_sphere")
BUDGETS = (8192, 16384, 32768, 65536)
METHODS = ("uniform", "adaptive_mse", "adaptive_risk")
ENCODINGS = [(method, "f32") for method in METHODS] + [
    ("packed", precision) for precision in ("f32", "q16", "q8")
]


def interpolate(cells, x, y):
    for i, j, divisions, a, b, c, d in cells:
        u = (1 + x) * divisions / 2 - i
        v = (1 + y) * divisions / 2 - j
        if 0 <= u < 1 and 0 <= v < 1:
            return (1 - u) * ((1 - v) * a + v * c) + u * ((1 - v) * b + v * d)
    raise ValueError((x, y))


def read_fields(path):
    text = path.read_text(encoding="utf-8")
    fields = json.loads(text.removeprefix("const fields = ").removesuffix(";\n"))
    result = {(f["shape"], f["budget"], (f["method"], f["precision"])): f for f in fields}
    if len(result) != len(fields):
        raise ValueError("Duplicate demo field")
    return result


class DemoTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fields = read_fields(DATA)

    def test_complete_menu_and_caption_claims(self):
        self.assertEqual(set(self.fields), set(itertools.product(SHAPES, BUDGETS, ENCODINGS)))
        for shape, cap in itertools.product(SHAPES, BUDGETS):
            grid, *trees = [self.fields[shape, cap, encoding] for encoding in ENCODINGS]
            self.assertLess(grid["volume"], min(tree["volume"] for tree in trees))
            if cap in (8192, 32768):
                self.assertEqual(grid["correct"], 0)
                if shape == "torus":
                    self.assertGreater(min(min(cell[3:]) for cell in grid["cells"]), 0)
            else:
                self.assertEqual(grid["cells"][0][2] % 2, 0)
                if shape == "double_sphere":
                    self.assertTrue(all(f["correct"] == 128 for f in [grid, *trees]))

    def test_cells_and_native_probe_counts(self):
        self.check_cells(self.fields)

    def check_cells(self, fields):
        for key, field in fields.items():
            with self.subTest(key=key):
                self.assertTrue(0 < field["bytes"] <= field["budget"])
                self.assertTrue(0 < field["volume"] <= field["tail"] < math.inf)
                self.assertTrue(0 < field["near"] < math.inf)
                cells = field["cells"]
                n = max(cell[2] for cell in cells)
                occupied = set()
                for i, j, divisions, *values in cells:
                    self.assertTrue(0 <= i < divisions and 0 <= j < divisions)
                    self.assertEqual(n % divisions, 0)
                    self.assertTrue(all(math.isfinite(value) for value in values))
                    step = n // divisions
                    for u, v in itertools.product(range(step), repeat=2):
                        tile = (i * step + u, j * step + v)
                        self.assertNotIn(tile, occupied)
                        occupied.add(tile)
                self.assertEqual(len(occupied), n * n)
                if field["shape"] == "torus":
                    angles = [2 * math.pi * k / 256 for k in range(256)]
                    signs = [
                        interpolate(cells, 0.55 * math.cos(a), 0.55 * math.sin(a)) < 0
                        for a in angles
                    ]
                else:
                    signs = [
                        interpolate(cells, 0.04 * (-0.4 + 0.8 * k / 127), 0) > 0 for k in range(128)
                    ]
                self.assertEqual((sum(signs), len(signs)), (field["correct"], field["count"]))

    @unittest.skipUnless(EXPORTER, "Set SDF_DEMO_EXPORT_EXE to check the native build")
    def test_native_replay(self):
        exporter = Path(EXPORTER).resolve()
        with tempfile.TemporaryDirectory(dir=exporter.parent) as tmp:
            generated = Path(tmp) / "fields.js"
            with generated.open("wb") as output:
                subprocess.run([exporter], stdout=output, check=True)
            # normal_distribution and shuffle can produce different fits for the same seed.
            toolchain = subprocess.check_output([exporter, "--toolchain"], text=True).strip()
            if toolchain == "Linux x86_64 GNU 16.2.1":
                self.assertEqual(sha(DATA), sha(generated))
            fields = read_fields(generated)
            self.assertEqual(fields.keys(), self.fields.keys())
            self.check_cells(fields)
            for shape in SHAPES:
                out = Path(tmp) / shape
                subprocess.run(
                    [
                        exporter.with_name("sdf_bench" + exporter.suffix),
                        "--shape",
                        shape,
                        "--seeds",
                        "0",
                        "--budgets",
                        ",".join(map(str, BUDGETS)),
                        "--slice-plane",
                        "xy",
                        "--slice-size",
                        "17",
                        "--repeats",
                        "3",
                        "--out",
                        out,
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                )
                with (out / "metrics.csv").open() as stream:
                    rows = {
                        (int(row["budget_bytes"]), row["method"], row["dataset"]): row
                        for row in csv.DictReader(stream)
                    }
                for cap, method in itertools.product(BUDGETS, METHODS):
                    field = fields[shape, cap, (method, "f32")]
                    volume = rows[cap, method, "uniform"]
                    self.assertEqual(field["bytes"], int(volume["representation_bytes"]))
                    self.assertAlmostEqual(field["volume"], float(volume["mae"]), places=9)
                    self.assertAlmostEqual(field["tail"], float(volume["cvar99"]), places=9)
                    self.assertAlmostEqual(
                        field["near"], float(rows[cap, method, "near"]["mae"]), places=9
                    )
                    with (out / f"slice_{cap}.csv").open() as stream:
                        for row in csv.DictReader(stream):
                            x, y = float(row["x"]), float(row["y"])
                            if max(abs(x), abs(y)) <= 0.75:
                                value = interpolate(field["cells"], x, y)
                                self.assertAlmostEqual(value, float(row[method]), places=8)
