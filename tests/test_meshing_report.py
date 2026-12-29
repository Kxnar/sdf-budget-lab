import csv
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "brick"))
from meshing_report import EVIDENCE, ORDERS, compare_runs, ratio, read_run, timings


class MeshingReportTests(unittest.TestCase):
    def test_balanced_interleaving(self):
        for column in zip(*ORDERS):
            self.assertEqual(Counter(column), Counter("0123401234"))
        pairs = Counter((a, b) for order in ORDERS for a, b in zip(order, order[1:]))
        self.assertEqual(len(pairs), 20)
        self.assertEqual(set(pairs.values()), {2})

    def test_best_control_is_picked_within_each_round(self):
        trials = [
            {"a": 10, "b": 4, "raster_ms": 2},
            {"a": 3, "b": 15, "raster_ms": 1},
        ]
        self.assertEqual(ratio(trials, ("a", "b")), 2.5)

    def test_public_timings(self):
        first, second = [read_run(EVIDENCE / f"run-{i}.csv") for i in (1, 2)]
        compare_runs(first, second)
        report = (EVIDENCE.parent / "brick-meshing.md").read_text(encoding="utf-8")
        for run in (first, second):
            self.assertIn(timings(run), report)
        next(iter(second.values()))[0]["median_deg"] = "180"
        with self.assertRaisesRegex(AssertionError, "metadata"):
            compare_runs(first, second)

    def test_reject_invalid_rows(self):
        with (EVIDENCE / "run-1.csv").open(encoding="ascii", newline="") as stream:
            records = list(csv.DictReader(stream))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "invalid.csv"

            def reject(rows):
                with path.open("w", encoding="ascii", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=records[0].keys())
                    writer.writeheader()
                    writer.writerows(rows)
                with self.assertRaises(AssertionError):
                    read_run(path)

            reject(records[:-1])
            reject(records[:10] + records[:10] + records[20:])
            for change in [
                {"order": "01234"},
                {"vertices": "5"},
                {"raster_ms": "nan"},
                {"batch_ms": "0"},
                {"max_distance": "-1"},
            ]:
                reject([records[0] | change, *records[1:]])
