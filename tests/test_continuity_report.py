import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "brick"))
from brick_report import read
from continuity_report import (
    CAPS,
    END,
    EVIDENCE,
    LABELS,
    REPORT,
    SPEED_REPORT,
    START,
    lines,
    load,
    speed_lines,
    targets,
)


class ContinuityReportTests(unittest.TestCase):
    def test_published_tables_match_the_rows(self):
        text = REPORT.read_text(encoding="utf-8")
        self.assertEqual(text.split(START)[1].split(END)[0], lines(*load(EVIDENCE)))

    def test_published_speed_tables_match_the_rows(self):
        text = SPEED_REPORT.read_text(encoding="utf-8")
        rows = [read(EVIDENCE / name) for name in ("query.csv", "index.csv")]
        self.assertEqual(text.split(START)[1].split(END)[0], speed_lines(*rows))

    def test_speed_rows_must_cover_every_shape(self):
        query, index = (read(EVIDENCE / name) for name in ("query.csv", "index.csv"))
        with self.assertRaisesRegex(AssertionError, "Missing timing rows"):
            speed_lines(query[1:], index)

    def test_final_panel_is_complete(self):
        cells, controls, _ = load(EVIDENCE)
        self.assertEqual(len(controls), 20)
        self.assertEqual(sum(row["group"] == "sharp" for row in controls), 13)
        self.assertEqual(len(cells), 20 * len(CAPS) * len(LABELS))
        for row in controls:
            self.assertEqual(row["centres"], row["inside"])
            self.assertEqual(row["expected_components"], row["components"])
            self.assertEqual(row["expected_chi"], row["chi"])

    def test_development_rows_load(self):
        cells, controls, _ = load(EVIDENCE / "development")
        self.assertEqual(len(cells), len(controls) * len(CAPS) * len(LABELS))

    def test_targets_can_miss(self):
        def row(near, loose, bad):
            return {"near_mean": near, "loose": loose, "mesh_failed": bad}

        cells = {
            ("a", 4, "blended"): row(1.2, 2, 1),
            ("a", 4, "brick"): row(1.0, 0, 0),
            ("a", 4, "fitted_grid_q8"): row(1.1, 1, 0),
        }
        self.assertEqual([hit for _, _, hit in targets(cells, [("a", 4)])], [False] * 4)
        cells["a", 4, "blended"] = row(1.05, 1, 0)
        self.assertEqual([hit for _, _, hit in targets(cells, [("a", 4)])], [True] * 4)


if __name__ == "__main__":
    unittest.main()
