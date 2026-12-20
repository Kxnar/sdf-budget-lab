"""Run and independently verify q8 allocation under uncertain query mixtures."""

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
from pareto_study import FEATURES, manifest, probe_points
from study_run import run_study, write_manifest
from tail_evidence import close, rows, write_csv
from verification import require, require_completed

POLICIES = ("low", "nominal", "high", "robust")
METRICS = (
    "regret",
    "narrow",
    "pure",
    "worst_mae",
    "midpoint",
    "uniform",
    "near",
    "uniform_cvar99",
    "near_cvar99",
    "inside",
    "outside",
    "recall",
    "bytes",
    "ns",
)


def risks(losses, lower=0.1, upper=0.9):
    """Rows are candidates. Compute regret independently via all pairwise differences."""
    a = np.asarray(losses, dtype=float)
    require(a.ndim == 2 and a.shape[1] == 2 and len(a) > 0, "Invalid loss matrix")
    require(np.isfinite(a).all() and (a >= 0).all(), "Invalid MAE")
    require(0 <= lower <= upper <= 1, "Invalid interval")
    weights = np.array([lower, (lower + upper) / 2, upper])
    values = a[:, :1] * (1 - weights) + a[:, 1:] * weights
    regret = (values[:, None, :] - values[None, :, :]).max(axis=(1, 2))
    return values, regret


def choices(losses, sizes):
    values, regret = risks(losses)
    require(len(sizes) == len(values) and all(s > 0 for s in sizes), "Invalid sizes")
    return {
        policy: min(range(len(sizes)), key=lambda i: (scores[i], sizes[i], i)) + 1
        for policy, scores in zip(POLICIES, [*values.T, regret], strict=True)
    }


def samples(folder, shape, f, smoke):
    count = 1000 if smoke else 50000
    n = 250 if smoke else 5000
    probes = probe_points(shape, f)
    sizes = dict(
        fit_u=n, fit_n=n, valid_u=n, valid_n=n, uniform=count, near=count, probes=len(probes)
    )
    result = {}
    for label, size in sizes.items():
        data = np.loadtxt(folder / f"{label}.csv", delimiter=",", skiprows=1)
        require(data.shape == (size, 4) and np.isfinite(data).all(), label)
        points = data[:, :3]
        require((np.abs(points) <= 1).all(), "Out of domain")
        if label == "probes":
            np.testing.assert_allclose(points, probes, atol=1e-14, rtol=0)
        if shape == "thin_box":
            q = np.abs(points - SHIFT) - [0.6, 0.6, f]
            truth = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
        else:
            truth = oracle(points, shape, f)
        np.testing.assert_allclose(data[:, 3], truth, atol=2e-14, rtol=2e-12)
        result[label] = data
    coordinates = np.vstack([d[:, :3] for d in result.values()])
    require(len(np.unique(coordinates, axis=0)) == len(coordinates), "Repeated sample")
    for u, n in (("fit_u", "fit_n"), ("valid_u", "valid_n"), ("uniform", "near")):
        require(np.abs(result[u][:, 3]).mean() > np.abs(result[n][:, 3]).mean(), "Regime order")
    return result


def positive(value):
    x = float(value)
    require(math.isfinite(x) and x > 0, "Invalid time")
    return x


def field_metrics(folder, data, record, smoke):
    k = int(record["candidate"])
    raw = (folder / f"{k}.bin").read_bytes()
    size = len(raw) + 64
    require(size == int(record["bytes"]) and size <= (2048 if smoke else 32768), "Field size")
    require((size - 84) % 144 == 0, "Invalid q8 length")
    layout(raw, "q8", 3 if smoke else 5)
    result = dict(candidate=k, bytes=size, ns=positive(record["ns"]))
    for label, points in data.items():
        truth = points[:, 3]
        pred = decode(raw, points[:, :3])
        path = folder / f"{k}_{label}.bin"
        require(path.stat().st_size == len(pred) * 8, "Prediction length mismatch")
        cpp = np.fromfile(path, dtype="<f8")
        require(np.isfinite(pred).all(), "Nonfinite prediction")
        np.testing.assert_allclose(pred, cpp, rtol=2e-12, atol=2e-14)
        if label == "probes":
            for sign, side in ((-1, "inside"), (1, "outside")):
                result[side] = float(np.mean(pred[truth * sign > 2e-9] * sign > 0))
            result["recall"] = min(result["inside"], result["outside"])
            result["passed"] = result["recall"] >= 0.95
            continue
        error = np.abs(pred - truth)
        result[label] = float(error.mean())
        if label in ("uniform", "near"):
            result[label + "_cvar99"] = float(np.sort(error)[-(len(error) // 100) :].mean())
        if label == "near":
            close(float(record["checksum"]), cpp.sum(), "Warm checksum")
    for key in ("valid_u", "valid_n"):
        close(float(record[key]), result[key], key)
    return result


def verify_decision(menu, trace, selected):
    valid = [[r["valid_u"], r["valid_n"]] for r in menu]
    winners = choices(valid, [r["bytes"] for r in menu])
    require({k: int(selected[k]) for k in POLICIES} == winners, "Wrong validation choice")
    _, regret = risks(valid)
    for i, (r, record) in enumerate(zip(menu, trace, strict=True)):
        p = r["candidate"] / 10
        fitted = [(1 - p) * x["fit_u"] + p * x["fit_n"] for x in menu]
        close(fitted[i], float(record["fit_loss"]), "Fitting score")
        close(fitted[i], min(fitted), "Beaten by another candidate on fitting loss")
        close(float(record["regret"]), regret[i], "Validation regret")
        r.update(fit_loss=fitted[i], valid_regret=float(regret[i]))
    return winners


def verify_case(folder, shape, f, seed, smoke):
    data = samples(folder, shape, f, smoke)
    trace = rows(folder / "menu.csv")
    require([int(r["candidate"]) for r in trace] == list(range(1, 10)), "Wrong candidate set")
    (selection,) = rows(folder / "selection.csv")
    info = dict(shape=shape, feature=f, seed=seed)
    menu = [info | field_metrics(folder, data, r, smoke) for r in trace]
    winners = verify_decision(menu, trace, selection)
    losses = [[r["uniform"], r["near"]] for r in menu]
    values, regret = risks(losses)
    _, narrow = risks(losses, 0.25, 0.75)
    _, pure = risks(losses, 0, 1)
    for i, row in enumerate(menu):
        row.update(
            regret=float(regret[i]),
            narrow=float(narrow[i]),
            pure=float(pure[i]),
            worst_mae=float(values[i].max()),
            midpoint=float(values[i, 1]),
            low_mae=float(values[i, 0]),
            high_mae=float(values[i, 2]),
        )
    cases = [dict(policy=policy, **menu[k - 1]) for policy, k in winners.items()]
    timing = dict(build_s=positive(selection["build_s"]), select_s=positive(selection["select_s"]))
    return menu, cases, info | timing, len(menu) * sum(map(len, data.values()))


def summarise(cases):
    summary = []
    for policy in POLICIES:
        group = [r for r in cases if r["policy"] == policy]
        means = {k: statistics.mean(r[k] for r in group) for k in METRICS}
        summary.append(dict(policy=policy, **means, passes=sum(r["passed"] for r in group)))
    return summary


def decision(cases, summary):
    means = {r["policy"]: r for r in summary}
    robust, nominal = means["robust"], means["nominal"]
    passed = {
        (r["shape"], r["seed"], r["policy"])
        for r in cases
        if r["feature"] == FEATURES[r["shape"]][1] and r["passed"]
    }
    return dict(
        lower_regret=robust["regret"] < nominal["regret"],
        near_limit=robust["near"] <= 1.05 * nominal["near"],
        recall_limit=robust["recall"] >= nominal["recall"] - 0.02,
        lost_controls=[
            [s, seed]
            for s, seed, p in sorted(passed)
            if p == "nominal" and (s, seed, "robust") not in passed
        ],
    )


def verify(folder, smoke):
    require_completed(folder)
    manifest(folder)
    source = folder.with_name(folder.name + "-source")
    manifest(source)
    cfg = json.loads((folder / "config.json").read_text())
    require(cfg["smoke"] is smoke and cfg["field_object_bytes"] == 64, "Wrong configuration")
    matrix = (
        [("torus", 0.06, 184300)]
        if smoke
        else [(s, f, seed) for s, fs in FEATURES.items() for f in fs for seed in (184301, 184302)]
    )
    expected = {f"{s}_{f:.6f}_{seed}" for s, f, seed in matrix}
    require({p.name for p in folder.iterdir() if p.is_dir()} == expected, "Wrong case matrix")
    candidates, cases, costs = [], [], []
    queries = 0
    for s, f, seed in matrix:
        menu, group, timing, count = verify_case(folder / f"{s}_{f:.6f}_{seed}", s, f, seed, smoke)
        candidates.extend(menu)
        cases.extend(group)
        costs.append(timing)
        queries += count
    summary = summarise(cases)
    checks = dict(
        fields=len(candidates),
        predictions=queries,
        raw_manifest=sha(folder / "SHA256SUMS.json"),
        source_manifest=sha(source / "SHA256SUMS.json"),
    )
    if not smoke:
        checks.update(decision(cases, summary))
    tables = dict(candidates=candidates, cases=cases, summary=summary, costs=costs)
    out = folder.with_name(folder.name + "-verified")
    if out.exists():
        manifest(out)
        for name, table in tables.items():
            expected_rows = [{k: str(v) for k, v in r.items()} for r in table]
            require(rows(out / f"{name}.csv") == expected_rows, f"{name} changed")
        require(json.loads((out / "checks.json").read_text()) == checks, "Checks changed")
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
            args.out, args.exe, "robust-protocol.md", ["--smoke"] if args.smoke else []
        )
        if code:
            return code
    verify(args.out, args.smoke)


if __name__ == "__main__":
    raise SystemExit(main())
