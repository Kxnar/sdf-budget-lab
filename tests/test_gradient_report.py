import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "brick"))
from gradient_report import EVIDENCE, read_run, summarize


class GradientReportTests(unittest.TestCase):
    def test_recorded_results(self):
        for run, four, six in [(1, "2.972", "4.660"), (2, "2.994", "4.661")]:
            summary = summarize(EVIDENCE / f"run-{run}.csv")
            self.assertIn(f"four: {four}x median", summary)
            self.assertIn(f"six: {six}x median", summary)
            self.assertEqual(summary.count("18/18 faster"), 2)
            self.assertIn("17/73728 differ", summary)
            self.assertIn("max_fine_error: 2.08044e-09", summary)
            self.assertEqual(summary.count("0 undefined"), 3)

    def test_reject_missing_repeats_changed_order_and_nonfinite_time(self):
        rows = (EVIDENCE / "run-1.csv").read_text().splitlines()
        for change in [
            rows[:-1],
            rows[:1] + [rows[2], rows[1]] + rows[3:],
            rows[:-1] + [rows[-1].rsplit(",", 1)[0] + ",nan"],
        ]:
            with tempfile.TemporaryDirectory() as folder:
                path = Path(folder) / "broken.csv"
                path.write_text("\n".join(change))
                with self.assertRaises(AssertionError):
                    read_run(path)
