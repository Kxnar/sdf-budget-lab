"""Check all browser payloads without a GPU or a native toolchain."""

import base64
import csv
import json
import math
import struct
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT

DEMO = ROOT / "docs/demo"


def assets():
    result = {}
    for group in ("washer", "detail", "ring"):
        source = (DEMO / "rays" / f"{group}.js").read_text()
        payload = json.loads(source.removeprefix(f'window.rayData["{group}"]=').removesuffix(";\n"))
        result.update(payload["fields"])
    return result


class RayAssets(unittest.TestCase):
    def test_every_stop(self):
        fields = assets()
        expected = set()
        for shape, methods, caps in (
            ("washer", ("gauss", "guarded"), (8, 16, 32, 64, 128, 256, 384)),
            ("ring", ("grid", "gauss", "guarded"), (8, 16, 32, 64, 96)),
        ):
            for kind in methods:
                for cap in caps:
                    expected.add(f"{shape}-{kind}-{cap}")
        self.assertEqual(set(fields), expected)
        for key, f in fields.items():
            with self.subTest(field=key):
                values = base64.b64decode(f["data"], validate=True)
                self.assertEqual(len(values) + 64, f["bytes"])
                self.assertLessEqual(f["bytes"], 1024 * int(key.split("-")[-1]))
                if f["n"]:
                    self.assertEqual(len(values), 4 * f["n"] ** 3)
                    if key == "ring-grid-32":
                        self.assertTrue(all(v[0] > 0 for v in struct.iter_unpack("<f", values)))
                        self.assertEqual(f["components"], 0)
                    continue
                stack = [(0, 0)]
                seen = set()
                length = 0
                while stack:
                    index, depth = stack.pop()
                    self.assertLessEqual(depth, 8)
                    self.assertNotIn(index, seen)
                    seen.add(index)
                    descriptor = struct.unpack_from("<I", values, index)[0]
                    address = descriptor & ~3
                    length += 4
                    if descriptor & 3:
                        self.assertEqual(descriptor & 3, 1)
                        self.assertTrue(
                            all(map(math.isfinite, struct.unpack_from("<8f", values, address)))
                        )
                        length += 32
                    else:
                        stack.extend((address + 4 * i, depth + 1) for i in range(8))
                self.assertEqual(length, len(values))

    def test_mesh_labels(self):
        fields = assets()
        with (ROOT / "docs/guarded/cells.csv").open() as stream:
            rows = {
                r["method"]: r
                for r in csv.DictReader(stream)
                if r["shape"] == "washer" and r["kib"] == "384"
            }
        for fit in ("gauss", "guarded"):
            row = rows[fit + "_f32"]
            for name in ("bytes", "components", "chi", "boundary", "nonmanifold"):
                self.assertEqual(fields[f"washer-{fit}-384"][name], int(row[name]))
        for key in ("washer-guarded-32", "ring-grid-96"):
            self.assertEqual(
                [fields[key][k] for k in ("components", "chi", "boundary", "nonmanifold")],
                [1, 0, 0, 0],
            )

    def test_size(self):
        self.assertLess(sum(p.stat().st_size for p in DEMO.rglob("*") if p.is_file()), 4_000_000)
        self.assertLess((ROOT / "docs/cube-32KiB.png").stat().st_size, 3_000_000)
