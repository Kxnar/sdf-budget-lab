"""Rebuild the tables in docs/brick-continuous.md and docs/brick-speed.md from their rows."""

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from brick_report import CAPS, MEASURES, kept, read, record, total
from script_paths import ROOT
from verification import require

EVIDENCE = ROOT / "docs" / "brick-continuous"
REPORT = ROOT / "docs" / "brick-continuous.md"
SPEED_REPORT = ROOT / "docs" / "brick-speed.md"
START, END = "<!-- continuous results -->\n", "<!-- end results -->\n"
OURS = "blended"
LABELS = {
    "blended": "Continuous bricks",
    "brick": "Bricks, version one",
    "fitted_grid_q8": "Fitted q8 grid",
    "grid_q8": "Plain q8 grid",
}
RIVALS = tuple(LABELS)[1:]
FOLLOW_UP = EVIDENCE / "follow-up"
FOLLOW_UP_START = "<!-- follow-up results -->\n"
GRIDS = {
    "fitted_grid_q8": "Trilinear, fitted (the plan's opponent)",
    "refit_grid_q8": "Trilinear, refitted to the bricks' points",
    "cubic_grid_q8": "Cubic, same samples as the fitted grid",
    "refit_cubic_grid_q8": "Cubic, refitted to the bricks' points",
}
READINGS = {
    "brick": "Version one's choices, read as version one",
    "brick_read_blended": "Version one's choices, blended",
    "blended_read_directly": "Ordered ties, read as version one",
    "blended": "Ordered ties, blended",
}
COUNTS = ("loose", "mesh_failed", "missed", "false")


def load_cells(folder):
    cells = {}
    for row in read(folder / "cells.csv"):
        key = row["shape"], int(row["kib"]), row["method"]
        require(key not in cells, f"Duplicate row {key}")
        require(int(row["bytes"]) <= 1024 * key[1], f"Cap exceeded by {key}")
        cells[key] = {
            k: v if k in ("shape", "method") else float(v or "nan") for k, v in row.items()
        }
    return cells


def load(folder):
    cells = load_cells(folder)
    controls = read(folder / "controls.csv")
    expected = {(r["shape"], k, m) for r in controls for k in CAPS for m in LABELS}
    require(cells.keys() == expected, "Missing or unexpected rows")
    return cells, controls, read(folder / "timing.csv")


def targets(cells, pairs):
    """Score the targets fixed in docs/brick-continuous-plan.md."""
    rows = []
    for label, measure in (("loose pieces", "loose"), ("bad meshes", "mesh_failed")):
        ours, theirs = (total(cells, pairs, m, measure) for m in (OURS, "fitted_grid_q8"))
        rows.append(
            (f"No more {label} than the fitted grid", f"{ours} vs {theirs}", ours <= theirs)
        )
    score, _ = record(cells, pairs, "fitted_grid_q8", "near_mean", OURS)
    wins = int(score.split("/")[0])
    rows.append((
        "Lower near error than the fitted grid in at least 90% of cases",
        f"{wins} of {len(pairs)}",
        wins >= 0.9 * len(pairs),
    ))
    cost = median(record(cells, pairs, "brick", "near_mean", OURS)[1])
    rows.append((
        "Median near error at most 10% above version one",
        f"{100 * (cost - 1):+.1f}%",
        cost <= 1.10,
    ))
    return rows


def summary(cells, pairs, labels=LABELS):
    out = [
        (
            "| Method | Volume error | Near error | Points inside thin parts kept | Loose pieces |"
            " Bad meshes | Missed rays | False rays |"
        ),
        "| :-- | --: | --: | --: | --: | --: | --: | --: |",
    ]
    for method, label in labels.items():
        errors = [mean(cells[s, k, method][m] for s, k in pairs) for m in MEASURES]
        loose, bad, missed, false = (total(cells, pairs, method, m) for m in COUNTS)
        out.append(
            f"| {label} | {errors[0]:.5f} | {errors[1]:.5f} |"
            f" {kept(cells, pairs, method)} | {loose} | {bad}/{len(pairs)} | {missed:,} |"
            f" {false:,} |"
        )
    return out


def lines(cells, controls, timing):
    shapes = [row["shape"] for row in controls]
    pairs = [(s, k) for s in shapes for k in CAPS]
    groups = defaultdict(list)
    for row in controls:
        groups[row["group"]] += [(row["shape"], k) for k in CAPS]
    out = ["## Results\n"]
    out.append(
        f"All {len(shapes)} shapes at all {len(CAPS)} limits, {len(pairs)} cases. Errors are means"
        " over cases with equal weight.\n"
    )
    out += summary(cells, pairs)
    out.append("\n### Targets\n")
    out.append("| Target | Result | |")
    out.append("| :-- | --: | :-- |")
    out += [
        f"| {name} | {text} | {'hit' if hit else '**miss**'} |"
        for name, text, hit in targets(cells, pairs)
    ]
    for name, chosen in groups.items():
        out.append(f"\n### {name.capitalize()} shapes\n")
        out += summary(cells, chosen)
    out.append("\n### Case by case\n")
    out.append(
        "Wins/ties/losses for the continuous bricks. For errors, also the median paired ratio and"
        " the worst one. Below 1 favours them.\n"
    )
    out.append(
        "| Against | Shapes | Volume | Median | Worst | Near | Median | Worst | Loose pieces |"
        " Bad meshes | Missed rays | False rays |"
    )
    out.append("| :-- | :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |")
    for rival in RIVALS:
        for name, chosen in groups.items():
            row = []
            for measure in MEASURES:
                score, ratios = record(cells, chosen, rival, measure, OURS)
                row += [score, f"{median(ratios):.2f}", f"{max(ratios):.2f}"]
            row += [record(cells, chosen, rival, m, OURS)[0] for m in COUNTS]
            out.append(f"| {LABELS[rival]} | {name} | {' | '.join(row)} |")
    out.append("\n### Steps at leaf faces\n")
    out.append(
        "Where the surface passes within 0.02 of a leaf face. The jump is the difference between"
        " the two sides. The step is the error in how the field changes over 0.004 across the face."
        " Medians over cases of each case's median and 95th percentile, then the largest"
        " anywhere.\n"
    )
    out.append("| Method | Jump | 95th | Largest | Step | 95th | Largest |")
    out.append("| :-- | --: | --: | --: | --: | --: | --: |")
    for method in (OURS, "brick"):
        row = []
        for kind in ("jump", "step"):
            row += [
                median(cells[s, k, method][f"{kind}_{q}"] for s, k in pairs)
                for q in ("median", "p95")
            ]
            row.append(max(cells[s, k, method][f"{kind}_max"] for s, k in pairs))
        out.append(f"| {LABELS[method]} | {' | '.join(f'{v:.5f}' for v in row)} |")
    out.append("\n### By limit\n")
    out.append("| KiB " + summary(cells, pairs)[0])
    out.append("| --: " + summary(cells, pairs)[1])
    for cap in CAPS:
        out += [f"| {cap} {row}" for row in summary(cells, [(s, cap) for s in shapes])[2:]]
    out.append("\n### Every shape and limit\n")
    out.append(
        "Each entry is continuous bricks / version one / fitted grid / plain grid. Errors are"
        " multiplied by 1,000. Wrong rays add misses and false hits.\n"
    )
    out.append(
        "| Shape | KiB | Volume error | Near error | Points inside thin parts kept | Loose pieces |"
        " Wrong rays | Bad mesh |"
    )
    out.append("| :-- | --: | --: | --: | --: | --: | --: | --: |")
    for shape, cap in pairs:
        rows = [cells[shape, cap, m] for m in LABELS]
        entry = [" / ".join(f"{1000 * r[m]:.2f}" for r in rows) for m in MEASURES]
        thin = rows[0]["centres"]
        entry.append(" / ".join(f"{r['kept'] / thin:.0%}" for r in rows) if thin else "—")
        entry.append(" / ".join(str(int(r["loose"])) for r in rows))
        entry.append(" / ".join(str(int(r["missed"] + r["false"])) for r in rows))
        entry.append(" / ".join("yes" if r["mesh_failed"] else "no" for r in rows))
        out.append(f"| {shape} | {cap} | {' | '.join(entry)} |")
    out.append("\n### Query time\n")
    out.append(
        "Nanoseconds per scalar query, median over shapes. The ratio is the median over shapes of"
        " the paired median, with its range. Above 1 means the continuous bricks are slower.\n"
    )
    out.append("| KiB | Points | Against | Continuous bricks | Rival | Ratio | Range |")
    out.append("| --: | :-- | :-- | --: | --: | --: | --: |")
    timed = defaultdict(list)
    for row in timing:
        timed[int(row["kib"]), row["points"], row["rival"]].append(row)
    for (cap, points, rival), rows in timed.items():
        require(len(rows) == len(shapes), "Missing timing rows")
        ours, theirs, ratio = (
            [float(r[k]) for r in rows] for k in ("blended_ns", "rival_ns", "ratio")
        )
        out.append(
            f"| {cap} | {points} | {LABELS[rival]} | {median(ours):.0f} | {median(theirs):.0f} |"
            f" {median(ratio):.2f} | {min(ratio):.2f}–{max(ratio):.2f} |"
        )
    return "\n".join(out) + "\n"


def speed_lines(query, index):
    """Summarise the timing pairs over shapes, then the memory of the index."""
    pairs = defaultdict(list)
    for row in query:
        pairs[row["points"], int(row["kib"]), row["ours"], row["rival"]].append(row)
    shapes = {row["shape"] for row in index}
    for key, rows in pairs.items():
        require({r["shape"] for r in rows} == shapes, f"Missing timing rows for {key}")
        require(len(rows) == len(shapes), f"Duplicate timing rows for {key}")

    def ratio(points, cap, ours, rival):
        values = [float(r["ratio"]) for r in pairs[points, cap, ours, rival]]
        return f"{median(values):.1f} ({min(values):.1f}–{max(values):.1f})"

    out = ["Times a grid's, median over shapes and range:\n"]
    out.append("| Points | KiB | Before | Now, one at a time | Now, batch against batch |")
    out.append("| :-- | --: | --: | --: | --: |")
    places = list(dict.fromkeys((points, cap) for points, cap, _, _ in pairs))
    places.sort(key=lambda place: ("near", "volume", "mesh").index(place[0]))
    for points, cap in places:
        row = [
            ratio(points, cap, *pair)
            for pair in (("blended", "grid"), ("reader", "grid"), ("reader_batch", "grid_batch"))
        ]
        out.append(f"| {points} | {cap} | {' | '.join(row)} |")
    out.append("\nThe same reader against the other ways to read a brick:\n")
    out.append(
        "| Points | KiB | Now / before | Now / version one | Batch / one at a time |"
        " Spread between rounds |"
    )
    out.append("| :-- | --: | --: | --: | --: | --: |")
    for points, cap in places:
        row = []
        for pair in (("reader", "blended"), ("reader", "brick"), ("reader_batch", "reader")):
            values = [float(r["ratio"]) for r in pairs[points, cap, *pair]]
            row.append(f"{median(values):.2f} ({min(values):.2f}–{max(values):.2f})")
        spread = [
            float(r[f"ratio_{q}"]) / float(r["ratio"])
            for q in ("p10", "p90")
            for r in pairs[points, cap, "reader", "blended"]
        ]
        half = len(spread) // 2
        row.append(f"{median(spread[:half]):.2f}–{median(spread[half:]):.2f}")
        out.append(f"| {points} | {cap} | {' | '.join(row)} |")
    out.append("\n| KiB | Index | Payload and index | Time to build the index |")
    out.append("| --: | --: | --: | --: |")
    for cap in sorted({int(r["kib"]) for r in index}):
        rows = [r for r in index if int(r["kib"]) == cap]
        extra = [int(r["index_bytes"]) / 1024 for r in rows]
        size = [e + int(r["payload_bytes"]) / 1024 for e, r in zip(extra, rows, strict=True)]
        built = [float(r["prepare_us"]) / 1000 for r in rows]
        out.append(
            f"| {cap} | {median(extra):.1f} KiB ({min(extra):.1f}–{max(extra):.1f}) |"
            f" {median(size):.1f} KiB | {median(built):.2f} ms |"
        )
    return "\n".join(out) + "\n"


def resolution_lines(cells, pairs, resolution):
    """Mesh checks on three grids. The middle one must repeat the rows it is compared with."""
    found = {(r["shape"], int(r["kib"]), r["method"], int(r["side"])): r for r in resolution}
    methods, sides = {OURS: "Continuous bricks", **GRIDS}, (97, 129, 161)
    require(len(found) == len(resolution), "Duplicate resolution rows")
    require(
        found.keys() == {(s, k, m, n) for s, k in pairs for m in methods for n in sides},
        "Missing or unexpected resolution rows",
    )
    for s, k in pairs:
        for m in methods:
            for name in ("loose", "mesh_failed"):
                require(
                    int(found[s, k, m, 129][name]) == cells[s, k, m][name],
                    f"Mesh rows disagree for {s}, {k}, {m}",
                )
    out = ["| Method | Loose pieces | Bad meshes | Bad at 4 to 32 KiB | Bad at 64 and 128 KiB |"]
    out.append("| :-- | --: | --: | --: | --: |")
    for method, label in methods.items():
        row = []
        for name, caps in (
            ("loose", CAPS),
            ("mesh_failed", CAPS),
            ("mesh_failed", CAPS[:4]),
            ("mesh_failed", CAPS[4:]),
        ):
            counts = [
                sum(int(found[s, k, method, n][name]) for s, k in pairs if k in caps) for n in sides
            ]
            row.append(" / ".join(map(str, counts)))
        out.append(f"| {label} | {' | '.join(row)} |")
    return out


def follow_up_lines(cells, controls, extra, payloads, timing, resolution):
    """Summarise the grids and readings that were added after the final test."""
    shapes = [row["shape"] for row in controls]
    pairs = [(s, k) for s in shapes for k in CAPS]
    added = [m for m in (*GRIDS, *READINGS) if m not in LABELS]
    require(
        extra.keys() == {(s, k, m) for s, k in pairs for m in added}, "Missing or unexpected rows"
    )
    cells = {**cells, **extra}
    out = summary(cells, pairs, {OURS: "Continuous bricks", **GRIDS})
    out.append("\nThe continuous bricks against each grid, case by case:\n")
    out.append(
        "| Grid | Lower near error | Median | Closest | Lower volume error | Fewer loose pieces |"
        " Fewer bad meshes |"
    )
    out.append("| :-- | --: | --: | --: | --: | --: | --: |")
    for s, k in pairs:
        # The grid that is best at each measure, chosen anew for each one.
        cells[s, k, "best"] = {
            m: min(cells[s, k, grid][m] for grid in GRIDS) for m in (*MEASURES, *COUNTS)
        }
    for method, label in {**GRIDS, "best": "Best of the four in each case"}.items():
        near, ratios = record(cells, pairs, method, "near_mean", OURS)
        rest = [
            record(cells, pairs, method, m, OURS)[0]
            for m in ("volume_mean", "loose", "mesh_failed")
        ]
        closest = max(ratios)
        shape, cap = pairs[ratios.index(closest)]
        out.append(
            f"| {label} | {near} | {median(ratios) - 1:+.0%} |"
            f" {closest - 1:+.1%}, {shape} at {cap} KiB |"
            f" {' | '.join(rest)} |"
        )
    out.append(
        "\nEntries like these are wins/ties/losses. The median and the closest case are changes in"
        " near error.\n"
    )
    same = [int(row["same_payload"]) for row in payloads]
    require(len(same) == len(pairs), "Missing payload rows")
    require(
        all(cells[s, k, OURS]["bytes"] == cells[s, k, "brick"]["bytes"] for s, k in pairs),
        "Payload sizes differ",
    )
    out.append(
        f"Ordered ties changed the payload in {len(same) - sum(same)} of {len(same)} cases, but not"
        " its size. Each kind of payload, read both ways:\n"
    )
    out += summary(cells, pairs, READINGS)
    out.append(
        "\nThe mesh checks on grids of 97³ / 129³ / 161³ points. The tables above use 129³.\n"
    )
    out += resolution_lines(cells, pairs, resolution)
    out.append("\nQuery time, one point at a time, median over shapes and range:\n")
    out.append(
        "| Points | KiB | Cubic / trilinear grid | Bricks / cubic grid |"
        " Bricks with the index / cubic grid |"
    )
    out.append("| :-- | --: | --: | --: | --: |")
    timed = defaultdict(list)
    for row in timing:
        timed[row["points"], int(row["kib"]), row["ours"], row["rival"]].append(row)
    for rows in timed.values():
        require(sorted(r["shape"] for r in rows) == sorted(shapes), "Missing timing rows")
    for points in ("near", "volume", "mesh"):
        for cap in (8, 32, 128):
            row = []
            for pair in (("cubic", "grid"), ("blended", "cubic"), ("reader", "cubic")):
                values = [float(r["ratio"]) for r in timed[points, cap, *pair]]
                row.append(f"{median(values):.1f} ({min(values):.1f}–{max(values):.1f})")
            out.append(f"| {points} | {cap} | {' | '.join(row)} |")
    return "\n".join(out) + "\n"


def load_follow_up(folder=FOLLOW_UP):
    rows = (read(folder / f"{name}.csv") for name in ("same-payload", "timing", "resolution"))
    return load_cells(folder), *rows


def replace_tables(text, tables, start=START):
    head, rest = text.split(start)
    return head + start + tables + END + rest.split(END, 1)[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=EVIDENCE)
    parser.add_argument("--print", action="store_true", help="write the tables to stdout only")
    parser.add_argument("--check", action="store_true", help="fail if the report is stale")
    args = parser.parse_args()
    cells, controls, timing = load(args.data)
    tables = lines(cells, controls, timing)
    if args.print:
        print(tables)
        return
    speed = speed_lines(read(EVIDENCE / "query.csv"), read(EVIDENCE / "index.csv"))
    added = follow_up_lines(*load(EVIDENCE)[:2], *load_follow_up())
    for report, new, start in (
        (REPORT, tables, START),
        (REPORT, added, FOLLOW_UP_START),
        (SPEED_REPORT, speed, START),
    ):
        text = report.read_text(encoding="utf-8")
        updated = replace_tables(text, new, start)
        if args.check:
            require(updated == text, f"{report.name} does not match its rows")
        else:
            report.write_text(updated, encoding="utf-8")


if __name__ == "__main__":
    main()
