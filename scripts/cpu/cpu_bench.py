"""Run and replay local CPU timings for one binary or an alternating pair."""

import argparse
import csv
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from statistics import median, quantiles

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

METHODS = ("grid", "adaptive", "packed_f32", "packed_q8")
SHAPES = ("torus", "thin_box", "double_sphere", "sphere")
SHAPE_LABELS = {
    "torus": "Torus",
    "thin_box": "Thin box",
    "double_sphere": "Double sphere",
    "sphere": "Sphere",
}
INPUTS = ("fit.bin", "queries.bin")
METRICS = ("build_ms", "query_ns")
FIT_COUNT, QUERY_COUNT = 4096, 32768
DEFAULT_SHAPE = "torus"
DEFAULT_FEATURE = 0.04


def default_build():
    build = ROOT / "build-cpu"
    subprocess.run(
        ["cmake", "-S", ROOT, "-B", build, "-DCMAKE_BUILD_TYPE=Release", "-DSDF_WITH_CGAL=OFF"],
        check=True,
    )
    subprocess.run(
        ["cmake", "--build", build, "--config", "Release", "--target", "sdf_cpu_bench", "-j2"],
        check=True,
    )
    name = "sdf_cpu_bench.exe" if os.name == "nt" else "sdf_cpu_bench"
    return build / "Release" / name if (build / "Release" / name).exists() else build / name


def machine():
    model = platform.processor()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text().splitlines():
            if line.startswith("model name"):
                model = line.partition(":")[2].strip()
                break
    return dict(
        platform=platform.platform(),
        architecture=platform.machine(),
        cpu=model,
        logical_cpus=os.cpu_count(),
        affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        python=platform.python_version(),
    )


def checkout():
    # This describes the driver checkout, not necessarily the source of either executable.
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT, stderr=subprocess.DEVNULL)

    try:
        return dict(
            head=git("rev-parse", "HEAD").decode().strip(), dirty=bool(git("status", "--porcelain"))
        )
    except (OSError, subprocess.CalledProcessError):
        return None


def identify(exe):
    digest = sha(exe)
    info = json.loads(subprocess.check_output([exe, "--info"]))
    require(info["protocol"] == "cpu-v1", f"Incompatible worker: {exe}")
    require(info["configuration"] == "Release", f"Expected a Release build: {exe}")
    require(
        (info["fit_count"], info["query_count"]) == (FIT_COUNT, QUERY_COUNT),
        "Unexpected sample counts",
    )
    # Cache flags are contextual only. A copied binary may have no accompanying build tree.
    cache = exe.parent / "CMakeCache.txt"
    if exe.parent.name == "Release":
        cache = exe.parent.parent / "CMakeCache.txt"
    if cache.is_file():
        info["adjacent_cache"] = [
            line
            for line in cache.read_text().splitlines()
            if line.startswith(("CMAKE_CXX_FLAGS:", "CMAKE_CXX_FLAGS_RELEASE:"))
        ]
    return dict(path=str(exe), sha256=digest, **info)


def validate_config(rounds, budget, shape=DEFAULT_SHAPE, feature=DEFAULT_FEATURE):
    require(512 <= budget <= 131072, "Use a byte cap between 512 and 131072")
    require(4 <= rounds <= 1000 and rounds % 4 == 0, "Use a multiple of four rounds (4-1000)")
    require(shape in SHAPES, f"Unknown shape: {shape}")
    require(
        math.isfinite(feature) and 0.005 <= feature <= 0.25,
        "Use a feature size between 0.005 and 0.25",
    )


def shape_args(shape, feature):
    if shape == DEFAULT_SHAPE and feature == DEFAULT_FEATURE:
        return []
    return [shape, f"{feature:g}"]


def schedule(rounds, paired):
    sides = ("baseline", "candidate") if paired else ("candidate",)
    for index in range(rounds):
        rotation = index % len(METHODS)
        for side in sides if index % 2 == 0 else reversed(sides):
            yield index, side, METHODS[rotation:] + METHODS[:rotation]


def collect(folder, executables, rounds, budget, shape=DEFAULT_SHAPE, feature=DEFAULT_FEATURE):
    inputs = folder / "inputs"
    extra = shape_args(shape, feature)
    generator = executables.get("baseline", executables["candidate"])
    subprocess.run([generator, "--prepare", inputs, *extra], check=True)
    hashes = {name: sha(inputs / name) for name in INPUTS}
    with (folder / "observations.jsonl").open("x", encoding="utf-8") as raw:
        for index, side, methods in schedule(rounds, "baseline" in executables):
            with tempfile.TemporaryDirectory(dir=folder) as scratch:
                command = [
                    executables[side],
                    "--measure",
                    inputs,
                    str(budget),
                    str(index % len(METHODS)),
                    *extra,
                ]
                load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else None
                lines = subprocess.check_output(command, cwd=scratch).splitlines()
                for method, line in zip(methods, lines, strict=True):
                    row = json.loads(line)
                    require(row["method"] == method, f"Unexpected method order in {side}")
                    path = Path(scratch) / "predictions" / f"{method}.bin"
                    require(
                        path.stat().st_size == QUERY_COUNT * 8,
                        f"Incomplete predictions for {method}",
                    )
                    row.update(round=index, side=side, load1=load1, predictions_sha256=sha(path))
                    print(json.dumps(row, allow_nan=False), file=raw)
                raw.flush()
    return hashes


def distribution(values):
    low, _, high = quantiles(values, method="inclusive")
    return f"{median(values):.3f} [{low:.3f}, {high:.3f}]"


def stats(values):
    low, _, high = quantiles(values, method="inclusive")
    return median(values), low, high


def aggregate(rows, rounds, budget, paired, shape=DEFAULT_SHAPE, feature=DEFAULT_FEATURE):
    validate_config(rounds, budget, shape, feature)
    groups = {}
    signatures = {}
    expected = (
        (index, side, method)
        for index, side, methods in schedule(rounds, paired)
        for method in methods
    )
    for key, row in zip(expected, rows, strict=True):
        require(key == (row["round"], row["side"], row["method"]), f"Expected {key}")
        _, side, method = key
        require(row["budget"] == budget and 0 < row["bytes"] <= budget, f"Invalid storage: {key}")
        for metric in METRICS:
            require(math.isfinite(row[metric]) and row[metric] > 0, f"Invalid {metric}: {key}")
        require(math.isfinite(row["checksum"]), f"Invalid checksum: {key}")
        require(math.isfinite(row["mae"]) and row["mae"] >= 0, f"Invalid MAE: {key}")
        signature = (row["bytes"], row["checksum"], row["mae"], row["predictions_sha256"])
        require(signatures.setdefault(method, signature) == signature, f"Output mismatch: {key}")
        groups.setdefault((method, side), []).append(row)
    return groups


def summary(rows, rounds, budget, paired, shape=DEFAULT_SHAPE, feature=DEFAULT_FEATURE):
    groups = aggregate(rows, rounds, budget, paired, shape, feature)
    label = SHAPE_LABELS[shape]
    if shape != DEFAULT_SHAPE or feature != DEFAULT_FEATURE:
        label = f"{label} (f={feature:g})"
    lines = [
        f"{label} | {budget} byte cap | {rounds} rounds | median [Q1, Q3]",
        f"{'Method':<13} {'Bytes':>6}  {'Series':<11} {'Build (ms)':>26} {'Batch (ns/query)':>27}",
    ]
    for method in METHODS:
        candidate = groups[method, "candidate"]
        series = {"candidate": candidate}
        if paired:
            baseline = groups[method, "baseline"]
            changes = [
                {metric: 100 * (b[metric] / a[metric] - 1) for metric in METRICS}
                for a, b in zip(baseline, candidate, strict=True)
            ]
            series = {"baseline": baseline, **series, "paired %": changes}
        for label_name, entries in series.items():
            build, query = (distribution([r[m] for r in entries]) for m in METRICS)
            lines.append(
                f"{method:<13} {candidate[0]['bytes']:6}  {label_name:<11} {build:>26} {query:>27}"
            )
    if paired:
        lines.append("Paired % = 100 * (candidate / baseline - 1) per round. Positive is slower.")
    return "\n".join(lines) + "\n"


def report(folder):
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    raw = folder / "observations.jsonl"
    require(sha(raw) == manifest["observations_sha256"], "Observations changed")
    for name in INPUTS:
        require(sha(folder / "inputs" / name) == manifest["inputs"][name], f"Changed {name}")
    rows = [json.loads(line) for line in raw.read_bytes().splitlines()]
    binaries = manifest["binaries"]
    require(set(binaries) in ({"candidate"}, {"candidate", "baseline"}), "Invalid binaries")
    workload = manifest.get("workload", {})
    shape = workload.get("shape", DEFAULT_SHAPE)
    feature = float(workload.get("feature", DEFAULT_FEATURE))
    text = f"{manifest['machine']['cpu']} | {QUERY_COUNT} queries per batch\n"
    for side, info in binaries.items():
        require(info["protocol"] == "cpu-v1", "Incompatible benchmark")
        text += f"{side}: {info['compiler']} {info['configuration']} {info['sha256'][:12]}\n"
    text += summary(
        rows,
        manifest["rounds"],
        manifest["budget"],
        "baseline" in binaries,
        shape=shape,
        feature=feature,
    )
    (folder / "summary.txt").write_text(text, encoding="utf-8")
    print(text, end="")


def run(folder, exe, baseline, rounds, budget, shape=DEFAULT_SHAPE, feature=DEFAULT_FEATURE):
    require(not folder.exists(), "Choose a fresh output directory")
    validate_config(rounds, budget, shape, feature)
    require(not baseline or exe, "Specify both --baseline and --exe for a comparison")
    executables = {"candidate": (exe or default_build()).resolve()}
    if baseline:
        executables["baseline"] = baseline.resolve()
    binaries = {side: identify(path) for side, path in executables.items()}
    if shape_args(shape, feature):
        for side, info in binaries.items():
            require(
                shape in info.get("shapes", []),
                f"{side} worker does not support custom shape/feature ({shape}, {feature:g})",
            )
    if baseline and binaries["baseline"]["sha256"] == binaries["candidate"]["sha256"]:
        print("Identical binaries. This comparison measures repeatability.", file=sys.stderr)
    folder.mkdir(parents=True)
    manifest = dict(
        started_utc=datetime.now(timezone.utc).isoformat(),
        machine=machine(),
        checkout=checkout(),
        driver_sha256=sha(__file__),
        workload=dict(
            shape=shape,
            feature=feature,
            fit_seed=0,
            query_seed=10000,
            surface_fraction=0.5,
            noise_sigma=feature / 2,
            packed_depth=4,
        ),
        binaries=binaries,
        rounds=rounds,
        budget=budget,
    )
    manifest["inputs"] = collect(folder, executables, rounds, budget, shape=shape, feature=feature)
    for side, path in executables.items():
        require(sha(path) == binaries[side]["sha256"], f"Binary changed during run: {path}")
    manifest["observations_sha256"] = sha(folder / "observations.jsonl")
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    report(folder)


def matrix_rows(folder):
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    raw = [json.loads(line) for line in (folder / "observations.jsonl").read_bytes().splitlines()]
    paired = "baseline" in manifest["binaries"]
    workload = manifest["workload"]
    shape = workload["shape"]
    feature = float(workload["feature"])
    budget = manifest["budget"]
    rounds = manifest["rounds"]
    groups = aggregate(raw, rounds, budget, paired, shape, feature)
    grid_cand_med = median(r["query_ns"] for r in groups["grid", "candidate"])
    records = []
    for method in METHODS:
        cand = groups[method, "candidate"]
        cand_b_med, cand_b_q1, cand_b_q3 = stats([r["build_ms"] for r in cand])
        cand_q_med, cand_q_q1, cand_q_q3 = stats([r["query_ns"] for r in cand])
        rec = dict(
            shape=shape,
            feature=feature,
            budget=budget,
            rounds=rounds,
            method=method,
            bytes=cand[0]["bytes"],
            mae=cand[0]["mae"],
            predictions_sha256=cand[0]["predictions_sha256"],
            candidate_build_ms=cand_b_med,
            candidate_build_q1=cand_b_q1,
            candidate_build_q3=cand_b_q3,
            candidate_query_ns=cand_q_med,
            candidate_query_q1=cand_q_q1,
            candidate_query_q3=cand_q_q3,
            candidate_vs_grid=cand_q_med / grid_cand_med,
        )
        if paired:
            base = groups[method, "baseline"]
            base_b_med, base_b_q1, base_b_q3 = stats([r["build_ms"] for r in base])
            base_q_med, base_q_q1, base_q_q3 = stats([r["query_ns"] for r in base])
            pair_b = [
                100 * (c["build_ms"] / b["build_ms"] - 1) for b, c in zip(base, cand, strict=True)
            ]
            pair_q = [
                100 * (c["query_ns"] / b["query_ns"] - 1) for b, c in zip(base, cand, strict=True)
            ]
            pb_med, pb_q1, pb_q3 = stats(pair_b)
            pq_med, pq_q1, pq_q3 = stats(pair_q)
            rec.update(
                baseline_build_ms=base_b_med,
                baseline_build_q1=base_b_q1,
                baseline_build_q3=base_b_q3,
                baseline_query_ns=base_q_med,
                baseline_query_q1=base_q_q1,
                baseline_query_q3=base_q_q3,
                paired_build_pct=pb_med,
                paired_build_q1=pb_q1,
                paired_build_q3=pb_q3,
                paired_query_pct=pq_med,
                paired_query_q1=pq_q1,
                paired_query_q3=pq_q3,
            )
        records.append(rec)
    return records


def run_matrix(folder, exe, baseline, rounds, shapes, budgets, feature):
    require(not folder.exists(), "Choose a fresh output directory")
    require(shapes and budgets, "Provide at least one shape and budget")
    folder.mkdir(parents=True)
    all_rows = []
    for shape in shapes:
        for budget in budgets:
            sub = folder / f"{shape}_{budget}"
            run(sub, exe, baseline, rounds, budget, shape=shape, feature=feature)
            all_rows.extend(matrix_rows(sub))
    csv_path = folder / "matrix_summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(all_rows[0]))
        writer.writeheader()
        writer.writerows(all_rows)
    return all_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    measure = commands.add_parser("run", help="measure in a fresh directory")
    measure.add_argument("folder", type=Path)
    measure.add_argument("--exe", type=Path, help="candidate (default builds Release in build-cpu)")
    measure.add_argument("--baseline", type=Path, help="pair this executable with --exe")
    measure.add_argument("--rounds", type=int, default=12, help="multiple of four (default 12)")
    measure.add_argument("--budget", type=int, default=16384, help="byte cap (default 16384)")
    measure.add_argument(
        "--shape", choices=SHAPES, default=DEFAULT_SHAPE, help="analytic shape (default torus)"
    )
    measure.add_argument(
        "--feature", type=float, default=DEFAULT_FEATURE, help="feature size (default 0.04)"
    )
    matrix = commands.add_parser("matrix", help="run a shape x budget comparison matrix")
    matrix.add_argument("folder", type=Path)
    matrix.add_argument("--exe", type=Path, help="candidate (default builds Release in build-cpu)")
    matrix.add_argument("--baseline", type=Path, help="pair this executable with --exe")
    matrix.add_argument("--rounds", type=int, default=12, help="multiple of four (default 12)")
    matrix.add_argument(
        "--shapes",
        default=",".join(SHAPES),
        help="comma-separated shapes (default all four)",
    )
    matrix.add_argument(
        "--budgets",
        default="8192,16384,32768,65536",
        help="comma-separated byte caps (default 8192,16384,32768,65536)",
    )
    matrix.add_argument(
        "--feature", type=float, default=DEFAULT_FEATURE, help="feature size (default 0.04)"
    )
    replay = commands.add_parser("report", help="validate and regenerate a summary")
    replay.add_argument("folder", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "report":
            report(args.folder)
        elif args.action == "matrix":
            shapes = [s.strip() for s in args.shapes.split(",") if s.strip()]
            budgets = [int(b.strip()) for b in args.budgets.split(",") if b.strip()]
            run_matrix(
                args.folder.resolve(),
                args.exe,
                args.baseline,
                args.rounds,
                shapes,
                budgets,
                args.feature,
            )
        else:
            run(
                args.folder.resolve(),
                args.exe,
                args.baseline,
                args.rounds,
                args.budget,
                shape=args.shape,
                feature=args.feature,
            )
    except (
        AssertionError,
        ValueError,
        OSError,
        KeyError,
        TypeError,
        subprocess.CalledProcessError,
    ) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
