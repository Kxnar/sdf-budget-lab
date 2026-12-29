"""Validate the fixed-lattice reconstruction panel and summarize paired comparisons."""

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

EVIDENCE = ROOT / "docs" / "brick-topology"
SHAPES = ("knot", "gear", "orbits", "cube", "spring", "ring")
CAPS = (8, 32, 128)
CASES = list(product(SHAPES, CAPS))
METHODS = ("plain", "fine", "reduced", "all", "refit", "topology")
META = (
    "shape kib method cells bytes reserve patch_bytes flips vertices triangles closed chi"
    " ref_closed ref_chi mean_distance max_distance median_deg undefined opposed probe_mean"
    " probe_max"
).split()
ROUNDS = [f"ms{i}" for i in range(len(METHODS))]
COLUMNS = META + ["fit_ms", "sample_ms", "allocate_ms", "patch_ms"] + ROUNDS


def signature(row, prefix=""):
    values = tuple(map(int, row[prefix + "chi"].split("|")))
    require(values == tuple(sorted(values)), "Unsorted component list")
    flag = row[prefix + "closed"]
    require(flag in ("0", "1"), "Invalid manifold flag")
    return flag, values


def matches(row):
    return row["closed"] == "1" and signature(row) == signature(row, "ref_")


def fits(row):
    return int(row["bytes"]) + int(row["patch_bytes"]) <= 1024 * int(row["kib"])


def validate(row):
    require(None not in row and None not in row.values(), "Malformed record")
    method = row["method"]
    n = 256 if method == "fine" else 128
    require(int(row["cells"]) == n, "Wrong resolution")
    reserve, cap = int(row["reserve"]), int(row["kib"]) * 1024
    if method in ("plain", "fine"):
        require(reserve == 0, "Full budget expected")
    else:
        require(64 <= reserve <= cap // 2 and reserve.bit_count() == 1, "Unexpected reserve")
    require(0 < int(row["bytes"]) <= cap - reserve, "Field exceeds allowance")
    size, flips = int(row["patch_bytes"]), int(row["flips"])
    if method in ("all", "refit", "topology"):
        require(0 <= flips <= (n + 1) ** 3, "Invalid edit count")
        require(6 + flips <= size <= 6 + 4 * flips, "Invalid patch size")
        require(0 < float(row["patch_ms"]) < math.inf, "Missing encoding time")
    else:
        require(size == flips == float(row["patch_ms"]) == 0, "Unexpected patch")
    closed, components = signature(row)
    vertices, triangles = int(row["vertices"]), int(row["triangles"])
    require(0 <= int(row["undefined"]) < vertices, "Invalid vertex count")
    require(0 <= int(row["opposed"]) <= triangles and triangles > 0, "Invalid face count")
    if closed == "1":
        require(triangles == 2 * (vertices - sum(components)), "Euler mismatch")
    for mean, maximum in (("mean_distance", "max_distance"), ("probe_mean", "probe_max")):
        require(0 < float(row[mean]) <= float(row[maximum]) < math.inf, "Invalid distance")
    require(0 <= float(row["median_deg"]) <= 180, "Invalid angle")
    for name in ["fit_ms", "sample_ms", "allocate_ms", *ROUNDS]:
        require(0 < float(row[name]) < math.inf, "Invalid timing")


def read_run(path):
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == COLUMNS, "Unexpected columns")
        rows = list(reader)
    require(len(rows) == len(CASES) * len(METHODS), "Missing cases")
    groups, references = {}, {}
    for start in range(0, len(rows), len(METHODS)):
        block = rows[start : start + len(METHODS)]
        first = block[0]
        key = first["shape"], int(first["kib"])
        require(key not in groups, "Duplicate case")
        for method, row in zip(METHODS, block):
            validate(row)
            require(row["method"] == method, "Unexpected method")
            require((row["shape"], int(row["kib"])) == key, "Mixed cases")
            ref = signature(row, "ref_")
            require(references.setdefault((key[0], row["cells"]), ref) == ref, "Reference changed")
            require(
                row["fit_ms"] == first["fit_ms"] and row["sample_ms"] == first["sample_ms"],
                "Shared setup changed",
            )
            if method == "refit":
                require(fits(row) or int(row["reserve"]) == key[1] * 512, "Early stopping")
                continue
            base = first if method in ("plain", "fine") else block[2]
            for field in ("bytes", "reserve", "allocate_ms"):
                require(row[field] == base[field], "Inconsistent base field")
        group = dict(zip(METHODS, block))
        require(int(group["topology"]["flips"]) <= int(group["all"]["flips"]), "Extra flips")
        require(matches(group["all"]) and matches(group["refit"]), "All-sign control failed")
        require(group["all"]["vertices"] == group["refit"]["vertices"], "Full sign grids differ")
        groups[key] = group
    require(list(groups) in (CASES, CASES[::-1]), "Case order or coverage changed")
    return groups


def compare_runs(a, b):
    require(list(a) == list(reversed(b)), "Expected reverse case order")
    for key, group in a.items():
        for method, row in group.items():
            for field in META:
                require(row[field] == b[key][method][field], f"Changed {field} at {key}/{method}")


def diagonal_check(path, groups):
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.DictReader(f)
        require(
            reader.fieldnames == ["shape", "kib", "axis", "closed", "chi"], "Bad diagonal header"
        )
        rows = list(reader)
    keys = list(product(SHAPES, (0, *CAPS), "0xyz"))
    require(len(rows) == len(keys), "Incomplete set of diagonals")
    results = {}
    for key, r in zip(keys, rows):
        require(None not in r and key == (r["shape"], int(r["kib"]), r["axis"]), "Wrong diagonal")
        results[key] = signature(r)
        require(r["closed"] == "1", "Non-manifold diagonal result")
    for (shape, cap), g in groups.items():
        require(results[shape, 0, "0"] == signature(g["plain"], "ref_"), "Source changed")
        require(results[shape, cap, "0"] == signature(g["plain"]), "Field changed")
    lines = []
    for axis in "0xyz":
        changed = [s for s in SHAPES if results[s, 0, axis] != results[s, 0, "0"]]
        misses = [(s, k) for s, k in CASES if results[s, k, axis] != results[s, 0, axis]]
        lines.append(f"Diagonal {axis}: {len(misses)} disagreements, changed sources {changed}")
    return "\n".join(lines)


def paired(groups, method, name):
    return [float(g[method][name]) / float(g["plain"][name]) for g in groups.values()]


def criteria(groups):
    patched = [g["topology"] for g in groups.values()]
    return (
        all(matches(r) and fits(r) for r in patched)
        and all(any(not matches(g[m]) for g in groups.values()) for m in ("plain", "fine"))
        and median(int(r["patch_bytes"]) for r in patched)
        < median(int(g["all"]["patch_bytes"]) for g in groups.values())
        and median(paired(groups, "topology", "mean_distance")) <= 1.05
    )


def table(groups):
    lines = []
    for method in METHODS:
        rows = [g[method] for g in groups.values()]

        def mid(column):
            return median(float(r[column]) for r in rows)

        ms = median(median(float(r[t]) for t in ROUNDS) for r in rows)
        lines.append(
            f"| {method} | {sum(map(matches, rows))} | {sum(map(fits, rows))} | "
            f"{mid('patch_bytes'):g} | {mid('mean_distance'):.6f} | {mid('probe_mean'):.6f} | "
            f"{mid('median_deg'):.2f}° | {ms:.2f} |"
        )
    return "\n".join(lines)


def summarize(groups):
    print(table(groups))
    print("Criteria:", "pass" if criteria(groups) else "FAIL")
    for m in METHODS:
        misses = [key for key, g in groups.items() if not matches(g[m])]
        print(m, "mismatches:", misses)
        if m != "plain":
            ratios = [
                median(float(g[m][t]) / float(g["plain"][t]) for t in ROUNDS)
                for g in groups.values()
            ]
            print(
                f"  paired time / plain: {median(ratios):.3f}x ({sum(x>1 for x in ratios)} slower)"
            )
    print(
        "Reference changes:",
        sorted(
            {
                k[0]
                for k, g in groups.items()
                if signature(g["plain"], "ref_") != signature(g["fine"], "ref_")
            }
        ),
    )
    for name in ("mean_distance", "max_distance", "probe_mean", "probe_max", "median_deg"):
        ratios = paired(groups, "topology", name)
        worst = max(zip(ratios, groups))
        print(
            f"{name}: median {median(ratios):.5f}x, {sum(x>1 for x in ratios)} worse, worst {worst}"
        )
    for method in METHODS:
        rows = [g[method] for g in groups.values()]
        print(
            method,
            "opposed faces:",
            sum(int(r["opposed"]) for r in rows),
            "of",
            sum(int(r["triangles"]) for r in rows),
            "flips:",
            sum(int(r["flips"]) for r in rows),
            "largest patch:",
            max(int(r["patch_bytes"]) for r in rows),
        )
    both = [g for g in groups.values() if fits(g["refit"]) and fits(g["topology"])]
    print("Over-budget refits:", [key for key, g in groups.items() if not fits(g["refit"])])
    if both:
        for name in ("mean_distance", "probe_mean"):
            ratios = [float(g["refit"][name]) / float(g["topology"][name]) for g in both]
            print(
                f"Refit / topology {name} where both fit: {median(ratios):.5f}x,"
                f" {sum(r < 1 for r in ratios)}/{len(both)} lower"
            )
    for name in ("all", "topology"):
        sizes = [int(g[name]["patch_bytes"]) for g in groups.values()]
        print(name, "total patch bytes:", sum(sizes))
    for column in ("fit_ms", "sample_ms", "allocate_ms", "patch_ms"):
        times = [float(g["topology"][column]) for g in groups.values()]
        print(f"{column}: {median(times):.2f} ms ({min(times):.2f}–{max(times):.2f})")


if __name__ == "__main__":
    paths = list(map(Path, sys.argv[1:])) or [EVIDENCE / f"run-{i}.csv" for i in (1, 2)]
    panels = [read_run(path) for path in paths]
    if len(panels) == 2:
        compare_runs(*panels)
    if len(sys.argv) == 1:
        print(diagonal_check(EVIDENCE / "diagonals.csv", panels[0]))
    for path, panel in zip(paths, panels):
        print(path.name, sha(path))
        summarize(panel)
    require(all(criteria(panel) for panel in panels), "Topology study criteria failed")
