"""Validate and summarize paired end-to-end brick mesh timings."""

import csv
import math
import sys
from itertools import product
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

EVIDENCE = ROOT / "docs" / "brick-meshing"
SHAPES = ("knot", "gear", "orbits", "cube", "spring", "ring")
CAPS = (8, 32, 128)
RESOLUTIONS = (16, 63, 128)
CASES = list(product(SHAPES, CAPS, RESOLUTIONS))
CONTROLS = ("original_ms", "scalar_ms", "batch_ms", "tiled_ms")
ORDERS = ["".join(str((i + shift) % 5) for i in (0, 1, 4, 2, 3)) for shift in range(5)]
ORDERS += [order[::-1] for order in ORDERS]
FIELDS = (
    "shape kib cells bytes index_bytes plan_bytes vertices triangles undefined median_deg "
    "max_distance components euler closed ref_components ref_euler ref_closed"
).split()


def metadata(row):
    return tuple(row[name] for name in FIELDS)


def read_run(path):
    with path.open(encoding="ascii", newline="") as stream:
        reader = csv.DictReader(stream)
        header = FIELDS + ["round", "order", *CONTROLS, "raster_ms"]
        require(reader.fieldnames == header, "Unexpected columns")
        rows = list(reader)
    require(len(rows) == len(CASES) * len(ORDERS), "Incomplete timing panel")
    groups = {}
    references = {}
    fields = {}
    for start in range(0, len(rows), len(ORDERS)):
        trials = rows[start : start + len(ORDERS)]
        first = trials[0]
        name, cap, n = first["shape"], int(first["kib"]), int(first["cells"])
        key = name, cap, n
        require(key not in groups, f"Duplicate case {key}")
        groups[key] = trials
        for i, trial in enumerate(trials):
            require(None not in trial and None not in trial.values(), "Malformed row")
            require(
                trial["round"] == str(i) and trial["order"] == ORDERS[i], "Timing order changed"
            )
            require(metadata(trial) == metadata(first), f"Inputs or results changed for {key}")
            for column in (*CONTROLS, "raster_ms"):
                require(0 < float(trial[column]) < math.inf, f"Invalid time for {key}")
        payload, index = int(first["bytes"]), int(first["index_bytes"])
        require(0 < payload <= cap * 1024 and index >= 0, "Invalid field size")
        require(
            fields.setdefault((name, cap), (payload, index)) == (payload, index), "Changed field"
        )
        require(int(first["plan_bytes"]) >= 8 * (n + 1) ** 2, "Missing scratch plane")
        vertices, triangles = int(first["vertices"]), int(first["triangles"])
        require(0 <= int(first["undefined"]) < vertices and triangles > 0, "Invalid mesh counts")
        require(0 <= float(first["median_deg"]) <= 180, "Invalid normal angle")
        require(0 <= float(first["max_distance"]) < math.inf, "Invalid field residual")
        for prefix in ("", "ref_"):
            require(int(first[prefix + "components"]) > 0, "Missing surface")
            require(first[prefix + "closed"] in ("0", "1"), "Invalid manifold flag")
            int(first[prefix + "euler"])
        if first["closed"] == "1":
            require(triangles == 2 * (vertices - int(first["euler"])), "Inconsistent Euler number")
        ref = tuple(first[f] for f in ("ref_components", "ref_euler", "ref_closed"))
        require(references.setdefault((name, n), ref) == ref, "Reference changed across budgets")
    require(list(groups) in (CASES, CASES[::-1]), "Unexpected case order or coverage")
    return groups


def compare_runs(a, b):
    require(list(a) == list(reversed(b)), "Expected opposite case orders")
    for key in a:
        require(metadata(a[key][0]) == metadata(b[key][0]), f"Run metadata differ for {key}")


def ratio(trials, controls=CONTROLS):
    # The best control can change even between rounds of the same case.
    return median(min(float(r[c]) for c in controls) / float(r["raster_ms"]) for r in trials)


def timings(groups):
    lines = []
    for cells in RESOLUTIONS:
        selected = [trials for key, trials in groups.items() if key[2] == cells]
        best = [ratio(t) for t in selected]
        original = [ratio(t, ("original_ms",)) for t in selected]
        times = [
            median(median(float(r[c]) for r in t) for t in selected)
            for c in (*CONTROLS, "raster_ms")
        ]
        columns = " | ".join(f"{t:.2f}" for t in times)
        lines.append(
            f"| {cells} | {columns} | {median(original):.2f}× | {median(best):.2f}× | "
            f"{sum(x > 1 for x in best)}/{len(best)} |"
        )
    return "\n".join(lines)


def topology_differs(row):
    return any(row[f] != row["ref_" + f] for f in ("components", "euler", "closed"))


def summarize(groups):
    lines = [timings(groups)]
    for cells in RESOLUTIONS:
        selected = {key: trials for key, trials in groups.items() if key[2] == cells}
        first = [t[0] for t in selected.values()]
        worst = min(selected, key=lambda k: ratio(selected[k]))
        ratios = [ratio(t) for t in selected.values()]
        winners = [min(CONTROLS, key=lambda c: float(r[c])) for t in selected.values() for r in t]
        rounds_won = sum(ratio([r]) > 1 for t in selected.values() for r in t)
        angles = [float(r["median_deg"]) for r in first]
        failures = [f"{r['shape']}/{r['kib']}" for r in first if topology_differs(r)]
        lines.extend(
            [
                f"{cells}: {min(ratios):.3f}–{max(ratios):.3f}x, slowest vs controls {worst}",
                f"{rounds_won}/{len(winners)} rounds won, fastest control counts "
                + ", ".join(f"{c[:-3]} {winners.count(c)}" for c in CONTROLS),
                (
                    f"{len(first)*(cells+1)**3:,} nodes, {sum(int(r['vertices']) for r in first):,}"
                    f" vertices, {sum(int(r['triangles']) for r in first):,} triangles"
                ),
                (
                    f"{min(angles):.3f}–{max(angles):.3f} degrees,"
                    f" {sum(int(r['undefined']) for r in first)} undefined, max |reference|"
                    f" {max(float(r['max_distance']) for r in first):.6g}"
                ),
                f"largest plan {max(int(r['plan_bytes']) for r in first):,} bytes",
                f"{len(failures)} topology disagreements: {', '.join(failures)}",
            ]
        )
    ratios = [ratio(t) for t in groups.values()]
    lines.append(f"Overall: {median(ratios):.3f}x, {sum(r>1 for r in ratios)}/{len(ratios)} faster")
    return "\n".join(lines)


if __name__ == "__main__":
    paths = list(map(Path, sys.argv[1:])) or [EVIDENCE / f"run-{i}.csv" for i in (1, 2)]
    panels = [read_run(path) for path in paths]
    if len(panels) == 2:
        compare_runs(*panels)
    for path, panel in zip(paths, panels):
        print(path.name, sha(path))
        print(summarize(panel))
