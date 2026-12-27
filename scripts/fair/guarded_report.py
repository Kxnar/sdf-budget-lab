"""Validate the two supports and regenerate stage 2 tables from cell rows."""

import argparse
import math
import sys
from itertools import product
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT
from verification import require

# isort: split
from fair_report import topology
from fair_study import ENCODINGS, largest, read, write
from guarded_study import CAPS, EVIDENCE, METHODS, PANEL

REPORT = ROOT / "docs/guarded.md"
START = "<!-- guarded results -->"
END = "<!-- end results -->"
GRIDS = tuple(m for m in METHODS if m.startswith(("narrow_", "wide_")))
METRICS = tuple(
    f"{points}_{stat}"
    for points, stat in product(("near", "common", "band", "jump", "depth"), ("mean", "p99", "max"))
)


def expected(shape):
    if shape == "skin":
        return 2, 4, 0, 0
    return 1, 0 if shape in ("washer", "sleeve", "ring") else 2, 0, 0


def audit(folder):
    controls = read(folder / "controls.csv")
    require([r["shape"] for r in controls] == list(PANEL), "Missing shape controls")
    hits = {}
    for r in controls:
        s = r["shape"]
        require(
            0 <= float(r["zero"]) < 1e-10
            and 0 <= float(r["gap"]) <= 0.025
            and 4056 <= int(r["good"]) <= 4096
            and r["signs"] == "1",
            f"Bad distance {s}",
        )
        require(
            topology(r) == expected(s) and r["exhausted"] == "0", f"Bad mesh or ray control {s}"
        )
        hits[s] = int(r["hits"])
        require(0 < hits[s] < 3456, "Invalid ray count")
    menu = read(folder / "sizes.csv")
    require(
        [(r["shape"], int(r["n"])) for r in menu] == list(product(PANEL, range(16, 257, 4))),
        "Bad size menu",
    )
    raw = read(folder / "cells.csv")
    data = {(r["shape"], int(r["kib"]), r["method"]): r for r in raw}
    require(
        len(raw) == len(data) and set(data) == set(product(PANEL, CAPS, METHODS)),
        "Wrong cell coverage",
    )
    for shape, cap in product(PANEL, CAPS):
        sizes = [r for r in menu if r["shape"] == shape]
        for enc in ENCODINGS:
            require(
                all(int(s["wide_" + enc]) >= int(s["narrow_" + enc]) > 0 for s in sizes),
                "Invalid wide size",
            )
        supported = set()
        for method in METHODS:
            key = shape, cap, method
            r = data[key]
            grid = method in GRIDS
            n = largest(sizes, cap, method) if grid else 0
            if grid and not n:
                require(r["status"] == "no-fit", "Grid should not fit")
                raise AssertionError(f"No-fit precludes a complete comparison {key}")
            require(
                r["status"] == "ok"
                and int(r["n"]) == n
                and 0 < int(r["bytes"]) <= cap * 1024
                and int(r["bytes"]) + int(r["unused"]) == cap * 1024,
                f"Size or resolution {key}",
            )
            if grid:
                require(
                    int(r["bytes"]) == int(next(s[method] for s in sizes if int(s["n"]) == n)),
                    f"Retained bytes {key}",
                )
                require(
                    0 <= float(r["residual"]) <= 1e-9
                    and 0 <= float(r["sse_after"]) <= float(r["sse_before"])
                    and 0 <= int(r["iterations"]) <= 160
                    and int(r["cubes"]) > 0
                    and 0 <= int(r["isolated"]) < int(r["active"]),
                    f"Bad fit {key}",
                )
                require(float(r["jump_max"]) <= 1e-6, f"Discontinuous control {key}")
                require(
                    0 <= int(r["unsupported"]) <= 32768 - int(r["common_count"]),
                    f"Support count {key}",
                )
                if method.startswith("wide"):
                    require(r["unsupported"] == "0", f"Incomplete wide support {key}")
            supported.add((r["common_count"], r["band_count"]))
            require(
                r["near_count"] == "32768"
                and 0 < int(r["common_count"]) <= 32768
                and 0 < int(r["band_count"]) <= 32768,
                f"Point counts {key}",
            )
            require(
                0 <= int(r["opposite"]) <= int(r["jump_count"])
                and min(
                    int(r[f])
                    for f in ("components", "boundary", "nonmanifold", "missed", "exhausted")
                )
                >= 0,
                "Negative count",
            )
            require(
                int(r["depth_count"]) + int(r["missed"]) == hits[shape]
                and 0 <= int(r["false"]) <= 3456 - hits[shape]
                and int(r["exhausted"]) <= 3456 - int(r["depth_count"]) - int(r["false"]),
                f"Ray counts {key}",
            )
            for label in ("near", "common", "band", "jump", "depth"):
                mean, p99, high = [float(r[label + "_" + stat]) for stat in ("mean", "p99", "max")]
                require(
                    int(r[label + "_count"]) > 0
                    and 0 <= mean <= high
                    and 0 <= p99 <= high
                    and math.isfinite(high),
                    f"Invalid {label} {key}",
                )
        require(len(supported) == 1, f"Unequal subset sizes {shape} {cap}")
        common = int(next(iter(supported))[0])
        require(
            32768 - common <= sum(int(data[shape, cap, m]["unsupported"]) for m in GRIDS),
            "Impossible intersection",
        )
    return data


def comparisons(data):
    rows = []
    for enc, ref, metric in product(ENCODINGS, ("gauss", "vertices", "narrow", "wide"), METRICS):
        if metric.startswith("jump") and ref in ("narrow", "wide"):
            continue
        ratios = {
            (s, k): (
                float(data[s, k, "guarded_" + enc][metric])
                / float(data[s, k, ref + "_" + enc][metric])
            )
            for s, k in product(PANEL, CAPS)
        }
        for cap in (None, *CAPS):
            ks = (cap,) if cap else CAPS
            values = [ratios[s, k] for s, k in product(PANEL, ks)]
            rows.append(
                dict(
                    encoding=enc,
                    reference=ref,
                    metric=metric,
                    kib=cap or "all",
                    median=median(values),
                    worst=max(values),
                    wins=sum(v < 1 for v in values),
                    shapes=sum(median(ratios[s, k] for k in ks) < 1 for s in PANEL),
                    over_1_25=sum(v > 1.25 for v in values),
                )
            )
    return rows


def health(data):
    rows = []
    for name in METHODS:
        fields = [data[s, k, name] for s, k in product(PANEL, CAPS)]

        def total(key):
            return sum(int(r[key]) for r in fields)

        def mid(key):
            return median(float(r[key]) for r in fields)

        rows.append(
            dict(
                method=name,
                mesh=sum(topology(r) != expected(r["shape"]) for r in fields),
                missed=total("missed"),
                false=total("false"),
                exhausted=total("exhausted"),
                depth_mean=mid("depth_mean"),
                depth_p99=mid("depth_p99"),
                depth_max=max(float(r["depth_max"]) for r in fields),
                jump_mean=mid("jump_mean"),
                jump_p99=mid("jump_p99"),
                jump_max=mid("jump_max"),
                worst_jump=max(float(r["jump_max"]) for r in fields),
                opposite=total("opposite"),
            )
        )
    return rows


def tables(data, pairs, checks):
    by_name = {r["method"]: r for r in checks}
    lookup = {(r["encoding"], r["reference"], r["metric"], r["kib"]): r for r in pairs}

    def ratio(enc, ref, metric, cap="all"):
        return lookup[enc, ref, metric, cap]["median"]

    def outcome(value, limit):
        return f"{value} · {'hit' if value<=limit else 'miss'}"

    def target(enc, kind):
        a = by_name["guarded_" + enc]
        if kind == "mesh":
            return outcome(a["mesh"], 0)
        if kind in ("wide", "narrow"):
            b = by_name[kind + "_" + enc]
            return f"{a['false']} vs {b['false']} · " + (
                "hit" if a["false"] <= b["false"] else "miss"
            )
        v = ratio(enc, "gauss", kind)
        return f"{v:.3f}× · " + ("hit" if v <= 1.25 else "miss")

    lines = [
        "## Targets at 384–1,024 KiB",
        "",
        "Each encoding has 48 shape-cap pairs. For false hits the guarded count comes first.",
        "The error target uses the median of paired ratios. Common near points have a",
        "complete active stencil in every grid.",
        "",
        "| Target | f32 / float | q8 / Fp8 |",
        "| --- | ---: | ---: |",
    ]
    for key, label in (
        ("mesh", "Zero mesh failures"),
        ("narrow", "False hits ≤ narrow fit"),
        ("wide", "False hits ≤ wide fit"),
        ("near_mean", "All near MAE ≤ 1.25× Gauss"),
        ("common_mean", "Common near MAE ≤ 1.25× Gauss"),
    ):
        lines.append(f"| {label} | {target('f32',key)} | {target('q8',key)} |")
    lines += [
        "",
        "## Error ratios",
        "",
        "Each entry is guarded MAE divided by the reference MAE, then the number",
        "of shapes with a lower median ratio over four caps. Band uses uniform points",
        "with complete support. The last two columns use all near queries.",
        "",
        "| Encoding | Reference | All near | Common near | Band | Worst near | Above 1.25× |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for e, b in product(ENCODINGS, ("gauss", "vertices", "narrow", "wide")):
        cells = []
        for metric in ("near_mean", "common_mean", "band_mean"):
            p = lookup[e, b, metric, "all"]
            cells.append(f"{p['median']:.3f} · {p['shapes']}/12")
        p = lookup[e, b, "near_mean", "all"]
        lines.append(
            f"| {e} | {b} | {' | '.join(cells)} | {p['worst']:.3f} | {p['over_1_25']}/48 |"
        )
    lines += [
        "",
        "### Near MAE ratios by cap",
        "",
        "Each pair shows all near queries followed by common near queries.",
        "",
        "| KiB | Encoding | Guarded / Gauss | Guarded / narrow | Guarded / wide |",
        "| ---: | --- | ---: | ---: | ---: |",
    ]
    for cap, e in product(CAPS, ENCODINGS):
        cells = [
            f"{ratio(e,b,'near_mean',cap):.3f} / {ratio(e,b,'common_mean',cap):.3f}"
            for b in ("gauss", "narrow", "wide")
        ]
        lines.append(f"| {cap} | {e} | {' | '.join(cells)} |")
    lines += [
        "",
        "## Surface checks",
        "",
        "Counts sum across 48 fields per row. Depth MAE and the three face",
        "statistics are medians across fields, in domain units. Matched rays and",
        "sampled faces can differ between methods.",
        "",
        "| Method | Bad meshes | Missed | False | Depth MAE | Jump mean | Jump p99 | Jump max |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in checks:
        cells = " | ".join(
            f"{r[k]:.3g}" for k in ("depth_mean", "jump_mean", "jump_p99", "jump_max")
        )
        lines.append(f"| {r['method']} | {r['mesh']} | {r['missed']} | {r['false']} | {cells} |")
    lines += [
        "",
        "## Grid coverage",
        "",
        "Ranges span twelve shapes. Outside counts near queries missing at least one",
        "active corner. Each grid saw 32,768 near queries per shape and cap.",
        "",
        "| KiB | Encoding | Narrow N | Wide N | Narrow outside | Wide outside | Common near |",
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cap, e in product(CAPS, ENCODINGS):

        def span(kind, key):
            values = [int(data[s, cap, kind + "_" + e][key]) for s in PANEL]
            return (
                str(min(values)) if min(values) == max(values) else f"{min(values)}–{max(values)}"
            )

        lines.append(
            f"| {cap} | {e} | {span('narrow','n')} | {span('wide','n')} |"
            f" {span('narrow','unsupported')} | {span('wide','unsupported')} |"
            f" {span('wide','common_count')} |"
        )
    return "\n".join(lines)


def rebuild(folder, report, check):
    fields = audit(folder)
    pairs, checks = comparisons(fields), health(fields)
    for stem, rows in (("pairs", pairs), ("health", checks)):
        path = folder / f"{stem}.csv"
        if check:
            require(
                read(path) == [{k: str(v) for k, v in r.items()} for r in rows], f"Stale {stem}"
            )
        else:
            write(path, rows)
    original = report.read_text()
    require(original.count(START) == original.count(END) == 1, "Missing report markers")
    text = (
        original.split(START)[0]
        + START
        + "\n"
        + tables(fields, pairs, checks)
        + "\n"
        + END
        + original.split(END)[1]
    )
    if check:
        require(text == original, "Stale report")
    else:
        report.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    rebuild(EVIDENCE, REPORT, parser.parse_args().check)
