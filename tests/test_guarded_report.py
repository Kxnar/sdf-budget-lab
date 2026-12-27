import sys
import tempfile
import unittest
from pathlib import Path
from shutil import copyfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT

# isort: split
from fair_study import read, write
from guarded_report import REPORT, audit, comparisons, health, rebuild, tables
from guarded_study import EVIDENCE


class GuardedReportTests(unittest.TestCase):
    def test_replay(self):
        self.assertEqual(REPORT, ROOT / "docs/guarded.md")
        rebuild(EVIDENCE, REPORT, True)

    def test_incomplete_support(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for file in ("controls.csv", "sizes.csv"):
                copyfile(EVIDENCE / file, folder / file)
            rows = read(EVIDENCE / "cells.csv")
            wide = next(
                r for r in rows if r["method"] == "wide_q8" and int(r["common_count"]) < 32768
            )
            for key, value in (
                ("unsupported", "1"),
                ("bytes", "1"),
                ("residual", "1"),
                ("jump_max", "1"),
                ("missed", "4000"),
                ("common_count", "0"),
            ):
                with self.subTest(key=key):
                    old = wide[key]
                    wide[key] = value
                    write(folder / "cells.csv", rows)
                    with self.assertRaises(AssertionError):
                        audit(folder)
                    wide[key] = old

    def test_decisions_at_threshold(self):
        fields = audit(EVIDENCE)
        for (shape, kib, name), r in fields.items():
            if name == "guarded_f32":
                r["near_mean"] = "1.25"
                r["common_mean"] = "1.25001"
                r["false"] = "1"
            elif name == "gauss_f32":
                r["near_mean"] = r["common_mean"] = "1"
            elif name == "narrow_f32":
                r["false"] = "1"
            elif name == "wide_f32":
                r["false"] = "0"
        report = tables(fields, comparisons(fields), health(fields))
        self.assertIn("48 vs 48 · hit", report)
        self.assertIn("48 vs 0 · miss", report)
        self.assertIn("1.250× · hit", report)
        self.assertIn("1.250× · miss", report)
