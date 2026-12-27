"""Audit the complete stage-one rows and regenerate the tables without a native build."""

import argparse
import itertools
import math
import sys
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT
from verification import require

# isort: split
from fair_study import CAPS, ENCODINGS, EVIDENCE, METHODS, SHAPES, largest, read, write

REPORT = ROOT / "docs/fair-fit.md"
HIGH = CAPS[4:]
METRICS = ("near_mean", "near_p99", "near_max", "band_mean", "band_p99", "band_max")
PAIRS = (
    ("gauss", "fitted"),
    ("gauss", "plain"),
    ("vertices", "plain"),
    ("fitted", "plain"),
    ("gauss", "vertices"),
    ("gauss", "packed"),
)
BEGIN = "<!-- fair tables -->"
END = "<!-- end fair tables -->"


def topology(row):
    return tuple(int(row[k]) for k in ("components", "chi", "boundary", "nonmanifold"))


def expected(shape):
    return (
        (2, 4, 0, 0)
        if shape in ("double_sphere", "shell")
        else (1, 0 if shape in ("torus", "link") else 2, 0, 0)
    )


def verify(folder):
    controls = read(folder / "controls.csv")
    require([r["shape"] for r in controls] == list(SHAPES), "Missing control")
    hits = {}
    for c in controls:
        s = c["shape"]
        require(
            0 <= float(c["zero"]) < 1e-10
            and 0 <= float(c["gap"]) <= 0.025
            and 4056 <= int(c["good"]) <= 4096
            and c["signs"] == "1",
            f"Invalid distance control {s}",
        )
        require(
            topology(c) == expected(s) and int(c["exhausted"]) == 0,
            f"Invalid surface reference {s}",
        )
        hits[s] = int(c["hits"])
        require(0 < hits[s] < 3456, "Invalid reference rays")
    menu = read(folder / "sizes.csv")
    require(
        [(r["shape"], int(r["n"])) for r in menu]
        == list(itertools.product(SHAPES, range(16, 257, 4))),
        "Incomplete size scan",
    )
    require(all(int(r["f32"]) > int(r["q8"]) > 0 for r in menu), "Invalid grid sizes")
    rows = read(folder / "cells.csv")
    fields = {(r["shape"], int(r["kib"]), r["method"]): r for r in rows}
    require(
        len(rows) == len(fields) and set(fields) == set(itertools.product(SHAPES, CAPS, METHODS)),
        "Invalid cell coverage",
    )
    for s, k in itertools.product(SHAPES, CAPS):
        sizes = [r for r in menu if r["shape"] == s]
        selected = {e: largest(sizes, k, e) for e in ENCODINGS}
        band = set()
        for method in METHODS:
            key = (s, k, method)
            row = fields[key]
            kind, enc = method.split("_")
            grid = kind in ("plain", "fitted")
            n = selected[enc] if grid else 0
            if grid and not n:
                require(
                    row["status"] == "no-fit"
                    and all(
                        not v
                        for name, v in row.items()
                        if name not in ("shape", "kib", "method", "status")
                    ),
                    f"Incorrect no-fit {key}",
                )
                continue
            require(row["status"] == "ok" and int(row["n"]) == n, f"Wrong resolution {key}")
            size = int(row["bytes"])
            require(
                0 < size <= 1024 * k and int(row["unused"]) == 1024 * k - size,
                f"Cap violation {key}",
            )
            if grid:
                require(
                    size == int(next(r[enc] for r in sizes if int(r["n"]) == n)),
                    f"Size mismatch {key}",
                )
                require(
                    0 <= int(row["unsupported"]) <= 32768 and float(row["jump_max"]) <= 1e-6,
                    f"Continuity control {key}",
                )
            if kind == "fitted":
                plain = fields[s, k, "plain_" + enc]
                require(
                    all(row[f] == plain[f] for f in ("unsupported", "jump_count")),
                    f"Support changed {key}",
                )
                require(
                    0 <= float(row["residual"]) <= 1e-9
                    and 0 <= float(row["sse_after"]) <= float(row["sse_before"])
                    and 0 <= int(row["iterations"]) <= 160
                    and 0 <= int(row["isolated"]) < int(row["active"])
                    and int(row["cubes"]) > 0,
                    f"Fit failure {key}",
                )
            band.add(int(row["band_count"]))
            require(
                int(row["near_count"]) == 32768
                and 0 <= int(row["opposite"]) <= int(row["jump_count"]),
                f"Sample counts {key}",
            )
            require(
                int(row["depth_count"]) + int(row["missed"]) == hits[s]
                and 0 <= int(row["false"]) <= 3456 - hits[s]
                and 0
                <= int(row["exhausted"])
                <= 3456 - hits[s] - int(row["false"]) + int(row["missed"]),
                f"Ray accounting {key}",
            )
            require(
                int(row["missed"]) >= 0
                and min(int(row[f]) for f in ("components", "boundary", "nonmanifold")) >= 0,
                "Invalid counts",
            )
            for label in ("near", "band", "jump", "depth"):
                stats = [row[f"{label}_{suffix}"] for suffix in ("mean", "p99", "max")]
                if label == "band" and not any(selected.values()):
                    require(stats == ["", "", ""], "Band without grids")
                    continue
                mean, p99, high = map(float, stats)
                require(
                    int(row[label + "_count"]) > 0
                    and 0 <= mean <= high
                    and 0 <= p99 <= high
                    and math.isfinite(high),
                    f"Invalid summary {label} {key}",
                )
        require(
            len(band) == 1 and (0 < max(band) <= 32768 if any(selected.values()) else band == {0}),
            f"Inconsistent band {s} {k}",
        )
    return fields


def paired(fields):
    output = []
    for enc, (left, right), metric in itertools.product(ENCODINGS, PAIRS, METRICS):
        a, b = left + "_" + enc, right + "_" + enc
        ratios = {}
        for s, k in itertools.product(SHAPES, HIGH):
            x, y = fields[s, k, a], fields[s, k, b]
            require(x["status"] == y["status"] == "ok", "Incomplete primary pairs")
            ratios[s, k] = float(x[metric]) / float(y[metric])
        for cap in (None, *HIGH):
            ks = (cap,) if cap else HIGH
            values = [ratios[s, k] for s in SHAPES for k in ks]
            wins = sum(median(ratios[s, k] for k in ks) < 1 for s in SHAPES)
            output.append(
                dict(
                    encoding=enc,
                    left=left,
                    right=right,
                    metric=metric,
                    kib=cap or "all",
                    pairs=len(values),
                    median=median(values),
                    wins=sum(v < 1 for v in values),
                    shapes=wins,
                    advantage=int(wins > len(SHAPES) // 2 and median(values) < 1),
                )
            )
    return output


def health(fields):
    rows = []
    for method in METHODS:
        data = [fields[s, k, method] for s, k in itertools.product(SHAPES, HIGH)]

        def total(key):
            return sum(int(row[key]) for row in data)

        def mid(key):
            return median(float(row[key]) for row in data)

        rows.append(
            dict(
                method=method,
                jump_mean=mid("jump_mean"),
                jump_p99=mid("jump_p99"),
                worst_jump=max(float(row["jump_max"]) for row in data),
                opposite=total("opposite"),
                mesh_failures=sum(topology(row) != expected(row["shape"]) for row in data),
                exhausted=total("exhausted"),
                missed=total("missed"),
                false_hits=total("false"),
                matches=total("depth_count"),
                depth_mean=mid("depth_mean"),
                depth_p99=mid("depth_p99"),
                worst_depth=max(float(row["depth_max"]) for row in data),
            )
        )
    return rows


def tables(pairs, checks, fields):
    lookup = {(r["encoding"], r["left"], r["right"], r["metric"], r["kib"]): r for r in pairs}

    def ratio(enc, metric, left="gauss", right="fitted", cap="all"):
        return lookup[enc, left, right, metric, cap]["median"]

    lines = [
        "## Sparse Gauss divided by fitted NanoVDB",
        "",
        "Each entry gives the median ratio, then the number of lower errors in 48",
        "shape-cap pairs and the number of shapes with a lower median ratio over",
        "four caps. The decision rule requires a ratio below one and at least seven shapes.",
        "",
        "| Absolute error | f32 / float | q8 / Fp8 |",
        "| --- | ---: | ---: |",
    ]
    for metric in METRICS:
        cells = []
        for enc in ENCODINGS:
            r = lookup[enc, "gauss", "fitted", metric, "all"]
            cells.append(f"{r['median']:.3f} · {r['wins']}/48 · {r['shapes']}/12")
        label = metric.replace("_", " ").capitalize()
        lines.append(f"| {label} | {' | '.join(cells)} |")
    lines += [
        "",
        "### Median paired ratios by cap",
        "",
        "| KiB | Encoding | Near mean | Near p99 | Near max | Band mean | Band p99 | Band max |",
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cap, enc in itertools.product(HIGH, ENCODINGS):
        values = " | ".join(f"{ratio(enc,m,cap=cap):.3f}" for m in METRICS)
        lines.append(f"| {cap} | {enc} | {values} |")
    lines += [
        "",
        "### How much does the fit change mean error?",
        "",
        "Median of 48 ratios. Vertices and Gauss use the same candidate rule, but",
        "the fitted values can change which cells get refined. Plain and fitted grids",
        "always share resolution and support within an encoding.",
        "",
        "| Numerator / denominator | Near f32 | Near q8 | Band f32 | Band q8 |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for a, b in PAIRS:
        values = " | ".join(
            f"{ratio(e,m,a,b):.3f}" for m in ("near_mean", "band_mean") for e in ENCODINGS
        )
        lines.append(f"| {a} / {b} | {values} |")
    lines += [
        "",
        "### Surface checks at 384–1,024 KiB",
        "",
        "Jump mean, jump p99 and matched depth MAE are medians over fields. Worst",
        "jump is the largest sampled difference. Mesh failures count fields. Ray",
        "counts sum over 48 fields per method with 3,456 rays each.",
        "",
        (
            "| Method | Jump mean | Jump p99 | Worst jump | Mesh failures | Missed | False | Depth"
            " MAE |"
        ),
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in checks:
        lines.append(
            f"| {r['method']} | {r['jump_mean']:.3g} | {r['jump_p99']:.3g} | {r['worst_jump']:.3g}"
            f" | {r['mesh_failures']} | {r['missed']} | {r['false_hits']} | {r['depth_mean']:.3g} |"
        )
    lines += [
        "",
        "### Narrow-band coverage",
        "",
        "Each range spans twelve shapes. Outside gives the percentage of near",
        "queries missing at least one active corner. Shared gives the number",
        "of uniform points with full support in both encodings, out of 32,768.",
        "",
        "| KiB | Float N | Float outside | Fp8 N | Fp8 outside | Shared |",
        "| ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cap in HIGH:
        cells = []
        for enc in ENCODINGS:
            grids = [fields[s, cap, "fitted_" + enc] for s in SHAPES]
            n = [int(r["n"]) for r in grids]
            outside = [100 * int(r["unsupported"]) / 32768 for r in grids]
            cells.extend([f"{min(n)}–{max(n)}", f"{min(outside):.2f}–{max(outside):.2f}%"])
        band = [int(fields[s, cap, "gauss_f32"]["band_count"]) for s in SHAPES]
        lines.append(f"| {cap} | {' | '.join(cells)} | {min(band)}–{max(band)} |")
    return "\n".join(lines)


def rebuild(folder, report, check):
    fields = verify(folder)
    pairs, checks = paired(fields), health(fields)
    for name, rows in (("pairs", pairs), ("health", checks)):
        path = folder / f"{name}.csv"
        if check:
            require(
                read(path) == [{k: str(v) for k, v in r.items()} for r in rows], f"Stale {name}"
            )
        else:
            write(path, rows)
    original = report.read_text()
    require(original.count(BEGIN) == original.count(END) == 1, "Missing report markers")
    text = (
        original.split(BEGIN)[0]
        + BEGIN
        + "\n"
        + tables(pairs, checks, fields)
        + "\n"
        + END
        + original.split(END)[1]
    )
    if check:
        require(original == text, "Stale report")
    else:
        report.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rebuild(EVIDENCE, REPORT, args.check)
