import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "brick"))
from brick_report import read
from continuity_report import (
    ALL_START,
    CAPS,
    END,
    EVIDENCE,
    FOLLOW_UP,
    FOLLOW_UP_START,
    LABELS,
    MOVED_START,
    REPORT,
    SPEED_REPORT,
    START,
    all_shapes_lines,
    follow_up_lines,
    lines,
    load,
    load_all,
    load_follow_up,
    moved_lines,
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

    def test_published_follow_up_tables_match_the_rows(self):
        text = REPORT.read_text(encoding="utf-8").split(FOLLOW_UP_START)[1].split(END)[0]
        cells, controls, _ = load(EVIDENCE)
        extra, *rest = load_follow_up()
        self.assertEqual(text, follow_up_lines(cells, controls, extra, *rest))
        rest[-1][1]["loose"] = "99"
        with self.assertRaisesRegex(AssertionError, "Mesh rows disagree"):
            follow_up_lines(cells, controls, extra, *rest)
        del extra[next(iter(extra))]
        with self.assertRaisesRegex(AssertionError, "Missing or unexpected rows"):
            follow_up_lines(cells, controls, extra, *rest)

    def test_blending_gives_the_same_meshes_for_both_payloads(self):
        cells, _, _ = load(EVIDENCE)
        for (shape, kib, method), row in load_follow_up()[0].items():
            if method == "brick_read_blended":
                for name in ("loose", "mesh_failed", "kept"):
                    self.assertEqual(row[name], cells[shape, kib, "blended"][name])

    def test_follow_up_agrees_with_the_final_rows(self):
        # Where both versions chose the same payload, reading it the same way must
        # give the published row.
        cells, _, _ = load(EVIDENCE)
        extra, payloads, *_ = load_follow_up()
        same = [(r["shape"], int(r["kib"])) for r in payloads if r["same_payload"] == "1"]
        self.assertEqual(len(same), 59)
        for shape, kib in same:
            for added, published in (
                ("brick_read_blended", "blended"),
                ("blended_read_directly", "brick"),
            ):
                for name, value in cells[shape, kib, published].items():
                    if name != "method" and value == value:
                        self.assertEqual(extra[shape, kib, added][name], value)

    def test_published_tables_over_all_shapes_match_the_rows(self):
        text = REPORT.read_text(encoding="utf-8")
        cells, groups = load_all()
        self.assertEqual(len(groups) * len(CAPS), 252)
        close, moved = (read(FOLLOW_UP / "development" / f"{n}.csv") for n in ("close", "moved"))
        table = text.split(ALL_START)[1].split(END)[0]
        self.assertEqual(table, all_shapes_lines(cells, groups, close))
        self.assertIn("| **All** (42) | 238 of 252 | -61% | +103.2%, Orbits at 4 KiB |", table)
        self.assertEqual(text.split(MOVED_START)[1].split(END)[0], moved_lines(cells, moved))
        with self.assertRaisesRegex(AssertionError, "Shares do not match"):
            all_shapes_lines(cells, groups, close[1:])
        moved[0]["blended"] = "1"
        with self.assertRaisesRegex(AssertionError, "Rows disagree"):
            moved_lines(cells, moved)

    def test_older_shapes_agree_with_the_development_rows(self):
        cells, *_ = load(EVIDENCE / "development")
        extra, _ = load_all()
        same = read(FOLLOW_UP / "development" / "same-payload.csv")
        self.assertEqual(len(same), 22 * len(CAPS))
        for row in same:
            place = row["shape"], int(row["kib"])
            if row["same_payload"] == "1":
                self.assertEqual(
                    extra[*place, "brick_read_blended"]["near_mean"],
                    cells[*place, "blended"]["near_mean"],
                )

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
