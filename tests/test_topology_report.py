import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "brick"))
from topology_report import (
    EVIDENCE,
    compare_runs,
    criteria,
    diagonal_check,
    fits,
    matches,
    read_run,
    signature,
    table,
)


class TopologyReportTests(unittest.TestCase):
    def test_evidence(self):
        first, second = (read_run(EVIDENCE / f"run-{i}.csv") for i in (1, 2))
        compare_runs(first, second)
        self.assertTrue(criteria(first))
        diagonal_check(EVIDENCE / "diagonals.csv", first)
        self.assertIn(table(first), (EVIDENCE.parent / "brick-topology.md").read_text())
        # Confirm that the plain rows reproduce the previous independent meshing study.
        with (EVIDENCE.parent / "brick-meshing" / "run-1.csv").open() as stream:
            for row in csv.DictReader(stream):
                if row["round"] != "0" or row["cells"] != "128":
                    continue
                plain = first[row["shape"], int(row["kib"])]["plain"]
                for field in ("bytes", "vertices", "triangles", "median_deg", "max_distance"):
                    self.assertEqual(plain[field], row[field])
                for prefix in ("", "ref_"):
                    closed, components = signature(plain, prefix)
                    self.assertEqual(closed, row[prefix + "closed"])
                    self.assertEqual(len(components), int(row[prefix + "components"]))
                    self.assertEqual(sum(components), int(row[prefix + "euler"]))

    def test_failures_are_counted(self):
        groups = read_run(EVIDENCE / "run-1.csv")
        example = groups["knot", 8]["topology"]
        # Two lists may agree on component count and total Euler number alone.
        self.assertFalse(matches(example | {"chi": "-22|0|2|2|2"}))
        self.assertFalse(matches(example | {"closed": "0"}))
        example["patch_bytes"] = "129"
        self.assertFalse(fits(example))
        self.assertFalse(criteria(groups))
        with self.assertRaisesRegex(AssertionError, "Changed patch_bytes"):
            compare_runs(groups, read_run(EVIDENCE / "run-2.csv"))

    def test_malformed_evidence(self):
        with (EVIDENCE / "run-1.csv").open() as f:
            rows = list(csv.DictReader(f))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "broken.csv"

            def reject(alteration):
                with path.open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, rows[0].keys())
                    writer.writeheader()
                    writer.writerows(alteration)
                with self.assertRaises(AssertionError):
                    read_run(path)

            reject(rows[:-1])
            reject([rows[1], rows[0], *rows[2:]])
            for change in [
                {"vertices": "1"},
                {"ms0": "nan"},
                {"ms5": "0"},
                {"patch_bytes": "5"},
                {"ref_chi": "0"},
                {"bytes": "8193"},
                {"probe_mean": "-1"},
            ]:
                reject([rows[0] | change, *rows[1:]])
