"""Check and summarize the paired CPU measurements from sdf_brick_gradients."""

import csv
import math
import sys
from collections import defaultdict
from itertools import permutations, product
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT
from verification import require

SHAPES = ("knot", "gear", "orbits", "cube", "spring", "ring")
CAPS = (8, 32, 128)
ORDERS = ["".join(p) for p in permutations("012")] * 2
EVIDENCE = ROOT / "docs" / "brick-gradients"


def read_run(path):
    rows = defaultdict(list)
    with path.open(encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["shape"], int(row["kib"])
            rows[key].append(row)
    require(set(rows) == set(product(SHAPES, CAPS)), "Incomplete shape/budget panel")
    for key, trials in rows.items():
        require(len(trials) == len(ORDERS), f"Wrong repeat count for {key}")
        for i, row in enumerate(trials):
            require(int(row["round"]) == i and row["order"] == ORDERS[i], "Timing order changed")
            require(0 < int(row["bytes"]) <= key[1] * 1024, "Invalid payload size")
            require(int(row["index_bytes"]) >= 0, "Invalid index size")
            require(int(row["points"]) == 4096, "Wrong probe count")
            require(0 <= int(row["different"]) <= 4096, "Bad disagreement count")
            for field in ("max_error", "max_fine_error"):
                require(0 <= float(row[field]) < math.inf, "Invalid gradient error")
            require(
                (float(row["max_error"]) > 1e-5) == (int(row["different"]) > 0),
                "Mismatch between count and maximum",
            )
            for method in ("analytic", "four", "six"):
                ns = float(row[method + "_ns"])
                require(0 < ns < math.inf, f"Bad timing for {key}")
                require(0 <= float(row[method + "_deg"]) <= 180, "Bad angle")
                require(0 <= int(row[method + "_undefined"]) < 4096, "Bad zero count")
            for col in row:
                if col not in ("round", "order") and not col.endswith("_ns"):
                    require(row[col] == trials[0][col], f"{col} changed within {key}")
    return rows


def summarize(path):
    rows = read_run(path)
    lines = []
    for rival in ("four", "six"):
        ratios = []
        for trials in rows.values():
            ratios.append(median(float(r[rival + "_ns"]) / float(r["analytic_ns"]) for r in trials))
        lines.append(
            f"{rival}: {median(ratios):.3f}x median, {min(ratios):.3f}–{max(ratios):.3f}x, "
            f"{sum(x > 1 for x in ratios)}/{len(ratios)} faster"
        )
    first = [group[0] for group in rows.values()]
    different = sum(int(row["different"]) for row in first)
    lines.append(f"{different}/{sum(int(row['points']) for row in first)} differ by more than 1e-5")
    for field in ("max_error", "max_fine_error"):
        lines.append(f"{field}: {max(float(row[field]) for row in first):.6g}")
    for method in ("analytic", "four", "six"):
        angles = [float(row[method + "_deg"]) for row in first]
        zeros = sum(int(row[method + "_undefined"]) for row in first)
        lines.append(f"{method}: {min(angles):.3f}–{max(angles):.3f} degrees, {zeros} undefined")
    for cap in CAPS:

        def at_cap(key):
            return median(median(float(r[key]) for r in rows[shape, cap]) for shape in SHAPES)

        times = " / ".join(f"{at_cap(m + '_ns'):.1f}" for m in ("analytic", "four", "six"))
        lines.append(f"{cap} KiB: {times} ns, {at_cap('analytic_deg'):.2f} degrees")
    return "\n".join(lines)


if __name__ == "__main__":
    for filename in sys.argv[1:] or sorted(EVIDENCE.glob("run-*.csv")):
        print(Path(filename).name)
        print(summarize(Path(filename)))
