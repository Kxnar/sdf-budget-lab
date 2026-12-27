import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "brick"))
from brick_report import CAPS, END, EVIDENCE, LABELS, REPORT, START, lines, load, record


class BrickReportTests(unittest.TestCase):
    def test_published_tables_match_the_rows(self):
        text = REPORT.read_text(encoding="utf-8")
        self.assertEqual(text.split(START)[1].split(END)[0], lines(*load(EVIDENCE)))

    def test_final_panel_is_complete(self):
        cells, controls, shapes, _ = load(EVIDENCE)
        self.assertEqual(len(shapes), 16)
        self.assertEqual(len(cells), len(shapes) * len(CAPS) * len(LABELS))
        for row in controls:
            self.assertEqual(row["centres"], row["inside"])
            self.assertEqual(row["expected_components"], row["components"])
            self.assertEqual(row["expected_chi"], row["chi"])

    def test_record_counts_wins_ties_and_losses(self):
        cells = {
            ("a", cap, method): {"error": value}
            for cap, ours, theirs in ((4, 1, 2), (8, 3, 3), (16, 6, 4))
            for method, value in (("brick", ours), ("grid_q8", theirs))
        }
        score, ratios = record(cells, [("a", 4), ("a", 8), ("a", 16)], "grid_q8", "error")
        self.assertEqual(score, "1/1/1")
        self.assertEqual(ratios, [0.5, 1, 1.5])


if __name__ == "__main__":
    unittest.main()
