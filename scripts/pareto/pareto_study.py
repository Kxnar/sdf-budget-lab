"""Run or independently verify the fixed-cap q8 experiment and derive empirical frontiers."""

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import script_paths  # noqa: F401

# isort: split
from distortion_analysis import SHIFT, decode, layout, oracle
from hashing import sha
from study_run import run_study, write_manifest
from tail_evidence import close, rows, write_csv
from verification import require, require_completed

POLICIES = {
    "mse": None,
    "mean": (1, 0, 0),
    "tail": (0, 1, 0),
    "sign": (0, 0, 1),
    "half": (0.5, 0.5, 0),
    "light": (0.45, 0.45, 0.1),
    "balanced": (1 / 3,) * 3,
    "guard": (0.25, 0.25, 0.5),
}
FEATURES = {"thin_box": (0.02, 0.06), "torus": (0.035, 0.1), "double_sphere": (0.06, 0.1)}
QUALITY = ("near_mae", "near_cvar99", "probe_miss")
METRICS = QUALITY + ("bytes", "uniform_mae", "uniform_cvar99", "median_ns", "iqr_ns")


def frontiers(group):
    """Annotate a single paired case or a complete collection of policy means."""
    require(
        group and len({r["policy"] for r in group}) == len(group), "Missing or duplicate policy"
    )
    for row in group:
        for key in QUALITY + ("bytes",):
            require(math.isfinite(row[key]) and row[key] >= 0, key)
        require(row["probe_miss"] <= 1 and row["bytes"] > 0, "Invalid probe or storage value")
    for name, axes in (("quality_front", QUALITY), ("front", QUALITY + ("bytes",))):
        for row in group:
            row[name] = not any(
                all(peer[k] <= row[k] for k in axes) and any(peer[k] < row[k] for k in axes)
                for peer in group
            )


def manifest(folder):
    path = folder / "SHA256SUMS.json"
    expected = json.loads(path.read_text())
    actual = {
        p.relative_to(folder).as_posix(): sha(p)
        for p in folder.rglob("*")
        if p.is_file() and p != path
    }
    require(expected == actual, f"Manifest mismatch in {folder}")


def probe_points(shape, f):
    if shape == "thin_box":
        grid = np.linspace(-0.5, 0.5, 16)
        points = [(x, y, z) for x in grid for y in grid for z in (0, 1.5 * f, -1.5 * f)]
    elif shape == "torus":
        points = [
            (r * math.cos(a), r * math.sin(a), 0)
            for a in np.arange(256) * (math.pi / 128)
            for r in (0.55, 0.55 + 1.5 * f)
        ]
    else:
        points = [
            (x, 0, 0) for x in (-0.3 - f / 2, 0.3 + f / 2, *np.linspace(-0.4 * f, 0.4 * f, 128))
        ]
    return np.array(points) + SHIFT


def samples(folder, shape, f, smoke):
    result = {}
    probes = probe_points(shape, f)
    count = 1000 if smoke else 50000
    sizes = dict(fit=500 if smoke else 10000, near=count, uniform=count, probes=len(probes))
    for label, n in sizes.items():
        data = np.loadtxt(folder / f"{label}.csv", delimiter=",", skiprows=1)
        require(data.shape == (n, 4) and np.isfinite(data).all(), label)
        p = data[:, :3]
        require((np.abs(p) <= 1).all(), "Out of domain")
        if label == "probes":
            np.testing.assert_allclose(p, probes, atol=1e-14, rtol=0)
        if shape == "thin_box":
            q = np.abs(p - SHIFT) - [0.6, 0.6, f]
            truth = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
        else:
            truth = oracle(p, shape, f)
        np.testing.assert_allclose(data[:, 3], truth, atol=2e-14, rtol=2e-12)
        result[label] = data
    # Reject accidental reuse between fitting and held-out streams.
    coordinates = np.vstack([d[:, :3] for d in result.values()])
    require(len(np.unique(coordinates, axis=0)) == len(coordinates), "Repeated sample")
    return result


def selected_step(trace, policy, grid, size, cap):
    steps = [r for r in trace if r["policy"] == policy]
    w = POLICIES[policy]
    expected = grid if w and w[1] else [0]
    require(len(steps) == len(expected), "Incomplete grid")
    for r, t in zip(steps, expected, strict=True):
        close(float(r["threshold"]), t, "threshold")
        score, used = float(r["objective"]), int(r["bytes"])
        require(math.isfinite(score) and score >= 0 and float(r["threshold"]) >= 0, "Bad score")
        require(84 <= used <= cap and (used - 84) % 144 == 0, "Invalid q8 byte count")
        require(r["selected"] in ("0", "1"), "Invalid selection flag")
    best = min(steps, key=lambda r: (float(r["objective"]), int(r["bytes"]), float(r["threshold"])))
    require([r for r in steps if r["selected"] == "1"] == [best], "Wrong threshold winner")
    require(int(best["bytes"]) == size, "Packed size mismatch")
    return float(best["threshold"]), float(best["objective"])


def fit_score(policy, error, truth, pred, t):
    if policy == "mse":
        return np.mean((error / 2) ** 2)
    a, b, c = POLICIES[policy]
    wrong = (np.abs(truth) > 2e-9) & (pred * truth <= 0)
    tail = t + 100 * np.maximum(error - t, 0).mean()
    return a * error.mean() / 0.01 + b * tail / 0.03 + c * wrong.mean() / 0.10


def timings(records, policy, near_pred):
    times = []
    for r in records:
        if r["policy"] == policy:
            close(float(r["checksum"]), near_pred.sum(), "query checksum")
            ns = float(r["ns_per_query"])
            require(math.isfinite(ns) and ns > 0, "Invalid query time")
            if int(r["round"]):
                times.append(ns)
    require(len(times) == 8, "Missing measured rounds")
    q1, median, q3 = np.percentile(times, [25, 50, 75])
    return float(median), float(q3 - q1)


def verify_case(folder, shape, f, seed, smoke):
    data = samples(folder, shape, f, smoke)
    trace = rows(folder / "search.csv")
    require({r["policy"] for r in trace} == set(POLICIES), "Unexpected policies")
    records = rows(folder / "queries.csv")
    order = list(POLICIES)
    require(
        [(int(r["round"]), r["policy"]) for r in records]
        == [(i, p) for i in range(9) for p in order[i:] + order[:i]],
        "Incomplete or unpaired timing rounds",
    )
    group = []
    for policy in POLICIES:
        raw = (folder / f"{policy}.bin").read_bytes()
        layout(raw, "q8", 3 if smoke else 5)
        size = len(raw) + 64
        row = dict(shape=shape, feature=f, seed=seed, policy=policy, bytes=size)
        for label, points in data.items():
            truth = points[:, 3]
            pred = decode(raw, points[:, :3])
            path = folder / f"{policy}_{label}.bin"
            require(path.stat().st_size == len(points) * 8, "Prediction length mismatch")
            cpp = np.fromfile(path, dtype="<f8")
            require(np.isfinite(pred).all(), "Nonfinite prediction")
            np.testing.assert_allclose(pred, cpp, rtol=2e-12, atol=2e-14)
            if label == "probes":
                for sign, name in ((-1, "inside"), (1, "outside")):
                    row[name] = float(np.mean(pred[truth * sign > 2e-9] * sign > 0))
                recall = min(row["inside"], row["outside"])
                row.update(probe_miss=1 - recall, passed=recall >= 0.95)
                continue
            error = np.abs(pred - truth)
            ordered = np.sort(error)
            mass = len(error) // 100
            cvar = float(ordered[-mass:].mean())
            row[f"{label}_mae"] = float(error.mean())
            row[f"{label}_cvar99"] = cvar
            if label == "fit":
                if policy == "mse":
                    grid = sorted({ordered[-mass - 1], *(cvar * i / 8 for i in range(9))})
                t, value = selected_step(trace, policy, grid, size, 2048 if smoke else 32768)
                close(fit_score(policy, error, truth, pred, t), value, policy)
                row.update(threshold=t, fit_score=value)
            elif label == "near":
                row["median_ns"], row["iqr_ns"] = timings(records, policy, cpp)
        group.append(row)
    frontiers(group)
    return group, sum(map(len, data.values())) * len(group)


def summarise(cases):
    summary = []
    for policy in POLICIES:
        fields = [r for r in cases if r["policy"] == policy]
        means = {k: statistics.mean(r[k] for r in fields) for k in METRICS}
        summary.append(
            dict(
                policy=policy,
                **means,
                passes=sum(r["passed"] for r in fields),
                case_fronts=sum(r["front"] for r in fields),
            )
        )
    frontiers(summary)
    return summary


def decision(cases, summary):
    by_name = {r["policy"]: r for r in summary}
    b, t = by_name["balanced"], by_name["tail"]
    passes = {
        (r["shape"], r["seed"], r["policy"])
        for r in cases
        if r["feature"] == FEATURES[r["shape"]][1] and r["passed"]
    }
    lost = [
        (s, seed)
        for s, seed, p in sorted(passes)
        if p == "tail" and (s, seed, "balanced") not in passes
    ]
    return dict(
        lower_mae=b["near_mae"] < t["near_mae"],
        within_tail_limit=b["near_cvar99"] <= 1.05 * t["near_cvar99"],
        higher_recall=b["probe_miss"] < t["probe_miss"],
        lost_controls=lost,
    )


def verify(folder, smoke):
    require_completed(folder)
    manifest(folder)
    manifest(folder.with_name(folder.name + "-source"))
    cfg = json.loads((folder / "config.json").read_text())
    require(cfg["smoke"] is smoke and cfg["field_object_bytes"] == 64, "Unexpected configuration")
    matrix = (
        [("torus", 0.06, 73000)]
        if smoke
        else [(s, f, seed) for s, fs in FEATURES.items() for f in fs for seed in (73101, 73102)]
    )
    expected = {f"{s}_{f:.6f}_{seed}" for s, f, seed in matrix}
    require({p.name for p in folder.iterdir() if p.is_dir()} == expected, "Wrong case matrix")
    cases = []
    queries = 0
    for s, f, seed in matrix:
        group, count = verify_case(folder / f"{s}_{f:.6f}_{seed}", s, f, seed, smoke)
        cases.extend(group)
        queries += count
    summary = summarise(cases)
    out = folder.with_name(folder.name + "-verified")
    checks = dict(
        fields=len(cases), predictions=queries, raw_manifest=sha(folder / "SHA256SUMS.json")
    )
    if not smoke:
        checks.update(decision(cases, summary))
    if out.exists():
        manifest(out)
        for name, table in (("cases", cases), ("summary", summary)):
            expected_rows = [{k: str(v) for k, v in r.items()} for r in table]
            require(rows(out / f"{name}.csv") == expected_rows, f"{name} changed")
        require(json.loads((out / "checks.json").read_text()) == checks, "Checks changed")
    else:
        out.mkdir()
        write_csv(out / "cases.csv", cases)
        write_csv(out / "summary.csv", summary)
        (out / "checks.json").write_text(json.dumps(checks, indent=2))
        write_manifest(out)
    print(out, checks)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--smoke", action="store_true")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--exe", type=Path)
    mode.add_argument("--verify-only", action="store_true")
    args = p.parse_args()
    if args.exe:
        require(not args.out.with_name(args.out.name + "-verified").exists(), "Use a fresh path")
        code = run_study(
            args.out, args.exe, "pareto-protocol.md", ["--smoke"] if args.smoke else []
        )
        if code:
            return code
    verify(args.out, args.smoke)


if __name__ == "__main__":
    raise SystemExit(main())
