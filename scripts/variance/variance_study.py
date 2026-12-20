"""Generate or replay the uniform-volume q8 sampling experiment."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import script_paths  # noqa: F401

# isort: split
from distortion_analysis import SHIFT, decode, layout, oracle
from hashing import sha
from pareto_study import FEATURES, manifest
from study_run import run_study, write_manifest
from tail_evidence import close, rows, write_csv
from variance_stats import aggregate, choose, compare, se
from verification import require, require_completed

METHODS = ("mc", "grid", "antithetic")
FIELDS = 5


def read_data(path, n, shape, f, fields=()):
    width = 4 + len(fields)
    require(path.stat().st_size == n * width * 8, f"Wrong length {path}")
    data = np.fromfile(path, dtype="<f8").reshape(n, width)
    points = data[:, :3]
    require(np.isfinite(data).all() and (np.abs(points) <= 1).all(), f"Invalid data {path}")
    if shape == "thin_box":
        q = np.abs(points - SHIFT) - [0.6, 0.6, f]
        labels = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
    else:
        labels = oracle(points, shape, f)
    np.testing.assert_allclose(data[:, 3], labels, atol=2e-14, rtol=2e-12)
    for k, field in enumerate(fields):
        pred = decode(field, points)
        np.testing.assert_allclose(data[:, 4 + k], pred, atol=2e-14, rtol=2e-12)
    return data


def check_design(method, points, mc, side):
    """Check every paired transform, including the order of strata and pair members."""
    require(method in METHODS and side > 0 and side % 2 == 0, "Unknown design")
    require(mc.shape == points.shape and mc.shape[1:] == (side**3, 3), "Wrong panel")
    if method == "grid":
        cells = np.indices((side,) * 3).reshape(3, -1)[::-1].T
        expected = (2 * cells + mc + 1) / side - 1
        np.testing.assert_allclose(points, expected, rtol=0, atol=1e-15)
    elif method == "antithetic":
        np.testing.assert_array_equal(points[:, ::2], mc[:, : side**3 // 2])
        np.testing.assert_array_equal(points[:, 1::2], -points[:, ::2])


def check_trace(trace, method, m, base, data, sizes):
    n = m**3
    scores = np.abs(data[:, 4:] - data[:, 3:4]).reshape(-1, n, FIELDS).mean(axis=1)
    winners = choose(scores, sizes)
    for r, (row, score, winner) in enumerate(zip(trace, scores, winners, strict=True)):
        require(
            (row["method"], int(row["n"]), int(row["seed"])) == (method, n, base + 100 * m + r),
            "Wrong trial",
        )
        actual = [float(row[f"mae{k}"]) for k in range(FIELDS)]
        np.testing.assert_allclose(actual, score, rtol=2e-12, atol=2e-14)
        require(int(row["choice"]) == winner, "Wrong validation choice")
    return scores


def verify_case(folder, shape, f, base, smoke):
    depth, cap, fit_n, trials, ref_n = (
        (3, 2048, 250, 4, 1024) if smoke else (5, 32768, 5000, 160, 262144)
    )
    sides = (2, 4) if smoke else (4, 6, 8, 10)
    corners = int((folder / "corner_calls").read_text())
    require(corners == sum(8 ** (d + 1) for d in range(depth + 1)), "Wrong corner count")
    menu = rows(folder / "menu.csv")
    require(len(menu) == FIELDS, "Incomplete menu")
    fields, sizes, unique = [], [], []
    for k, row in enumerate(menu):
        field = (folder / f"field{k}.bin").read_bytes()
        layout(field, "q8", depth)
        size = len(field) + 64
        require(size == int(row["bytes"]) <= cap and int(row["seed"]) == base + k, "Menu mismatch")
        sizes.append(size)
        fields.append(field)
    for k, row in enumerate(menu):
        fit = read_data(folder / f"fit{k}.bin", fit_n, shape, f)
        unique.append(fit[:, :3])
        losses = [np.abs(decode(field, fit[:, :3]) - fit[:, 3]).sum() for field in fields]
        close(losses[k], row["fit_sum"], "Fitting loss")
        close(losses[k], min(losses), "Beaten on own fit")

    trace = rows(folder / "validation.csv")
    require(len(trace) == trials * len(sides) * len(METHODS), "Incomplete validation")
    panels = {}
    offset = 0
    for m in sides:
        for method in METHODS:
            data = read_data(folder / f"{method}{m}.bin", trials * m**3, shape, f, fields)
            points = data[:, :3].reshape(trials, m**3, 3)
            if method == "mc":
                mc = points
            check_design(method, points, mc, m)
            # The first point of each antithetic pair intentionally repeats MC.
            unique.append(data[1::2, :3] if method == "antithetic" else data[:, :3])
            panels[m, method] = check_trace(
                trace[offset : offset + trials], method, m, base, data, sizes
            )
            offset += trials

    ref = read_data(folder / "reference.bin", ref_n, shape, f, fields)
    unique.append(ref[:, :3])
    coordinates = np.vstack(unique)
    require(len(np.unique(coordinates, axis=0)) == len(coordinates), "Unexpected label reuse")
    errors = np.abs(ref[:, 4:] - ref[:, 3:4])
    means = errors.mean(axis=0)
    best = means.argmin()
    candidates = []
    for k in range(FIELDS):
        candidates.append(
            dict(
                field=k,
                bytes=sizes[k],
                mae=means[k],
                mae_se=se(errors[:, k]),
                gap=means[k] - means[best],
                gap_se=se(errors[:, k] - errors[:, best]),
            )
        )
    results = {}
    for (m, method), scores in panels.items():
        for b in ([m, 10] if m == 8 and method == "grid" else [m]):
            results[method, m**3, b**3] = compare(
                scores, panels[b, "mc"], sizes, errors, paired=m == b
            )
    costs = dict(
        corner_calls=corners,
        fit_labels=fit_n * FIELDS,
        validation_labels=trials * len(METHODS) * sum(m**3 for m in sides),
        reference_labels=ref_n,
    )
    return results, candidates, costs


def verify(folder, smoke):
    require_completed(folder)
    source = folder.with_name(folder.name + "-source")
    for path in (folder, source):
        manifest(path)
    config = json.loads((folder / "config.json").read_text())
    require(config["smoke"] is smoke and config["field_object_bytes"] == 64, "Bad config")
    cases = [("torus", 0.060)] if smoke else [(s, f) for s, fs in FEATURES.items() for f in fs]
    require(
        {p.name for p in folder.iterdir() if p.is_dir()} == {f"{s}_{f:.6f}" for s, f in cases},
        "Case matrix",
    )
    groups = {}
    tables = dict(candidates=[], cases=[], summary=[], costs=[])
    for i, (s, f) in enumerate(cases):
        name = f"{s}_{f:.6f}"
        base = 6700000 if smoke else 6710000 + i * 10000
        results, candidates, costs = verify_case(folder / name, s, f, base, smoke)
        tables["candidates"].extend(dict(case=name, **row) for row in candidates)
        tables["costs"].append(dict(case=name, **costs))
        for key, row in results.items():
            groups.setdefault(key, []).append(row)
            tables["cases"].append(dict(case=name, method=key[0], n=key[1], mc_n=key[2], **row))
        print("Checked", name, flush=True)
    for (method, n, baseline), group in groups.items():
        tables["summary"].append(dict(method=method, n=n, mc_n=baseline, **aggregate(group)))
    checks = dict(
        raw_manifest=sha(folder / "SHA256SUMS.json"),
        source_manifest=sha(source / "SHA256SUMS.json"),
        predictions=sum(
            (c["validation_labels"] + c["reference_labels"]) * FIELDS for c in tables["costs"]
        ),
    )
    out = folder.with_name(folder.name + "-verified")
    if out.exists():
        manifest(out)
        for name, table in tables.items():
            expected = [{k: str(v) for k, v in row.items()} for row in table]
            require(rows(out / f"{name}.csv") == expected, f"Changed {name}")
        require(json.loads((out / "checks.json").read_text()) == checks, "Changed checks")
    else:
        out.mkdir()
        for name, table in tables.items():
            write_csv(out / f"{name}.csv", table)
        (out / "checks.json").write_text(json.dumps(checks, indent=2))
        write_manifest(out)
    print(out, checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--smoke", action="store_true")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--exe", type=Path)
    mode.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.exe:
        require(not args.out.with_name(args.out.name + "-verified").exists(), "Use a fresh path")
        code = run_study(
            args.out, args.exe, "variance-protocol.md", ["--smoke"] if args.smoke else []
        )
        if code:
            return code
    verify(args.out, args.smoke)


if __name__ == "__main__":
    raise SystemExit(main())
