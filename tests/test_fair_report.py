import sys
import tempfile
import unittest
from pathlib import Path
from shutil import copyfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT

# isort: split
from fair_report import HIGH, REPORT, paired, rebuild, verify
from fair_study import EVIDENCE, SHAPES, largest, read, write


class FairReportTests(unittest.TestCase):
    def test_menu_is_not_monotone(self):
        sizes = [{"n": "16", "q8": "8100"}, {"n": "20", "q8": "8200"}, {"n": "24", "q8": "8192"}]
        self.assertEqual(largest(sizes, 8, "q8"), 24)
        self.assertEqual(largest(sizes, 4, "q8"), 0)

    def test_published_tables(self):
        self.assertEqual(REPORT, ROOT / "docs/fair-fit.md")
        rebuild(EVIDENCE, REPORT, True)

    def test_pooled_wins_do_not_imply_shape_majority(self):
        fields = verify(EVIDENCE)
        for i, s in enumerate(SHAPES):
            for j, k in enumerate(HIGH):
                fields[s, k, "fitted_f32"]["near_mean"] = "1"
                fields[s, k, "gauss_f32"]["near_mean"] = "0.5" if i < 6 or j == 0 else "2"
        first = paired(fields)[0]
        self.assertEqual((first["wins"], first["shapes"], first["advantage"]), (30, 6, 0))

    def test_reject_corrupt_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for file in ("controls.csv", "sizes.csv"):
                copyfile(EVIDENCE / file, folder / file)
            rows = read(EVIDENCE / "cells.csv")
            fitted = next(r for r in rows if r["method"] == "fitted_f32" and r["status"] == "ok")
            for key, bad in (
                ("residual", "1"),
                ("jump_max", "0.1"),
                ("bytes", "1"),
                ("missed", "5000"),
                ("status", "no-fit"),
            ):
                with self.subTest(key=key):
                    saved = fitted[key]
                    fitted[key] = bad
                    write(folder / "cells.csv", rows)
                    with self.assertRaises(AssertionError):
                        verify(folder)
                    fitted[key] = saved
            write(folder / "cells.csv", rows[:-1])
            with self.assertRaisesRegex(AssertionError, "coverage"):
                verify(folder)
