r"""Run the predeclared NanoVDB study in resumable, load-gated cells on Linux.

From the repository root with GCC, Boost headers, Python and NumPy:

    git clone --depth 1 --branch v13.0.0 --filter=blob:none --sparse \
        https://github.com/AcademySoftwareFoundation/openvdb.git build-openvdb
    git -C build-openvdb sparse-checkout set nanovdb/nanovdb
    cmake -S . -B build-nano -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF \
        -DCMAKE_CXX_COMPILER=g++ -DCMAKE_CXX_FLAGS=-march=x86-64-v3 \
        -DSDF_NANOVDB_INCLUDE="$PWD/build-openvdb/nanovdb"
    cmake --build build-nano --target sdf_nanovdb_bench -j2
    python scripts/cpu/nanovdb_study.py runs/nano --exe build-nano/sdf_nanovdb_bench \
        --cpu 2 --lock "$LOCK"

Use the same shared flock file for all timing jobs. Rerunning the command skips
completed cells and verifies the report against the saved native predictions.
"""

import argparse
import csv
import itertools
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from statistics import median

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

# isort: split
from cpu_bench import SHAPES

CAPS = (8, 16, 32, 64, 384, 512, 768, 1024)
METHODS = ("packed_f32", "packed_q8", "nano_float", "nano_fp8")
SPARSE = ("sparse_f32", "sparse_q8")
SETS = ("volume", "near", "band")
MENU = tuple(range(16, 257, 4))


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def select(sizes, cap):
    """Node boundaries can make a finer grid smaller, so search every resolution."""
    require([int(r["n"]) for r in sizes] == list(MENU), "Incomplete size sweep")
    result = {}
    for key in ("float", "fp8"):
        require(all(int(r[key]) > 0 for r in sizes), "Invalid grid size")
        choices = [(int(r["n"]), int(r[key])) for r in sizes if int(r[key]) <= cap * 1024]
        result["nano_" + key] = max(choices, default=(0, 0))
    return result


def collect(exe, folder, lock, cpu, study):
    import fcntl

    os.sched_setaffinity(0, {cpu})
    folder.mkdir(parents=True, exist_ok=True)
    config = {"worker": sha(exe), "cpu": cpu, "plan": sha(ROOT / "docs/nanovdb-plan.md")}
    if study != "cell":
        config.update(study=study, sparse_plan=sha(ROOT / "docs/sparse-precision-plan.md"))
    manifest = folder / "config.json"
    if manifest.exists():
        require(json.loads(manifest.read_text()) == config, "Changed worker, CPU or protocol")
    else:
        require(not any(folder.iterdir()), "Start in an empty folder")
        manifest.write_text(json.dumps(config, indent=2) + "\n")
    subprocess.run([exe, "--check"], check=True)
    for shape in SHAPES:
        path = folder / f"{shape}.csv"
        if not path.exists():
            if study == "cell":
                path.write_bytes(subprocess.check_output([exe, "--scan", shape]))
            else:
                # Use the original frozen menu. The worker checks actual sizes again.
                scans = read(ROOT / "docs/nanovdb/sizes.csv")
                write(
                    path,
                    [
                        {k: r[k] for k in ("n", "float", "fp8")}
                        for r in scans
                        if r["shape"] == shape
                    ],
                )
        sizes = read(path)
        for cap in CAPS:
            if study == "develop" and cap < 384:
                continue
            chosen = select(sizes, cap)
            dest = folder / f"{shape}-{cap}"
            if dest.exists():
                continue
            args = [
                exe,
                "--" + study,
                shape,
                str(cap * 1024),
                *(str(n) for n, _ in chosen.values()),
            ]
            if study != "cell":
                args = ["prlimit", "--as=1073741824", "--", *args]
            print("Queued", dest.name, flush=True)
            if study == "develop":
                # Accuracy only. The native worker skips all timed passes.
                with tempfile.TemporaryDirectory(dir=folder) as temp:
                    subprocess.run(
                        [*args, temp],
                        timeout=60,
                        check=True,
                        env=dict(os.environ, MALLOC_ARENA_MAX="2"),
                    )
                    Path(temp).rename(dest)
                continue
            while not dest.exists():
                if os.getloadavg()[0] >= 2.5:
                    time.sleep(5)
                    continue
                with lock.open("a") as stream, tempfile.TemporaryDirectory(dir=folder) as temp:
                    fcntl.flock(stream, fcntl.LOCK_EX)
                    if os.getloadavg()[0] >= 2.5:
                        continue
                    job = subprocess.run(
                        [*args, temp], timeout=60, env=dict(os.environ, MALLOC_ARENA_MAX="2")
                    )
                    if job.returncode == 75:
                        continue
                    job.check_returncode()
                    Path(temp).rename(dest)
            print("Saved", dest.name, flush=True)


def distance(xyz, shape):
    x, y, z = xyz.T
    if shape == "torus":
        truth = np.hypot(np.hypot(x, y) - 0.55, z) - 0.04
    elif shape == "sphere":
        truth = np.sqrt(x * x + y * y + z * z) - 0.55
    elif shape == "double_sphere":
        truth = np.sqrt((np.abs(x) - 0.32) ** 2 + y * y + z * z) - 0.3
    elif shape == "thin_box":
        q = np.abs(xyz) - [0.6, 0.6, 0.04]
        truth = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
    else:
        raise ValueError(shape)
    return truth


def verify_band(volume, points, chosen, shape):
    """Independently reconstruct the common interpolation support from the analytic SDF."""
    mask = np.isin(volume.view("V32").ravel(), points.view("V32").ravel())
    require(np.array_equal(volume[mask], points), "Band is not an ordered volume subset")
    xyz = volume[:, :3]
    interior = np.ones(len(volume), dtype=bool)
    for n, _ in chosen.values():
        if not n:
            continue
        h = 2.0 / n
        low = np.floor((xyz + 1.0) / h)
        # Allow roundoff only on the activation threshold.
        peak = np.zeros(len(volume))
        for corner in itertools.product((0, 1), repeat=3):
            d = distance((low + corner) * h - 1.0, shape)
            peak = np.maximum(peak, np.abs(d))
        require(np.all(peak[mask] <= 3 * h + 1e-14), "Inactive corner in band")
        interior &= peak < 3 * h - 1e-14
    require(np.all(mask[interior]), "Omitted in-band points")


def verify_points(path, shape):
    data = np.fromfile(path, dtype=np.float64).reshape(-1, 4)
    d = data[:, 3]
    truth = distance(data[:, :3], shape)
    require(len(d) > 0 and np.all(np.abs(data[:, :3]) <= 1), "Invalid points")
    require(np.allclose(d, truth, rtol=0, atol=1e-14), "Wrong analytic reference")
    return data


def verify_order(rows, methods):
    require(len(rows) == 12 * len(methods), "Incomplete timings")
    for i, row in enumerate(rows):
        r, j = divmod(i, len(methods))
        index = (r // 2 + (-1 - j if r % 2 else j)) % len(methods)
        require(
            (int(row["round"]), int(row["position"]), row["method"]) == (r, j, methods[index]),
            "Invalid order",
        )
        require(0 < float(row["ns"]) < float("inf"), "Invalid time")
        for key in ("load_before", "load_after"):
            require(0 <= float(row[key]) < 2.5, "Busy timing")


def development(folder, out):
    rows = []
    for shape in SHAPES:
        for cap in CAPS:
            if cap >= 384:
                dest = folder / f"{shape}-{cap}"
                for r in read(dest / "stats.csv"):
                    if r["method"].startswith("nano"):
                        continue
                    points = verify_points(dest / (r["dataset"] + ".bin"), shape)
                    values = np.fromfile(dest / (r["dataset"] + "-" + r["method"] + ".bin"))
                    require(
                        len(points) == len(values) == int(r["count"]),
                        "Wrong development sample count",
                    )
                    err = np.abs(points[:, 3] - values)
                    require(
                        np.isclose(err.mean(), float(r["mae"]), rtol=1e-12, atol=1e-15),
                        "Development MAE mismatch",
                    )
                    rows.append(dict(shape=shape, kib=cap, **r))
    out.mkdir(parents=True, exist_ok=True)
    write(out / "development.csv", rows)


def summarize(folder, out, sparse=False):
    results, scans, timings, builds = [], [], [], []
    menu = METHODS + SPARSE if sparse else METHODS
    hashes = {}
    for shape in SHAPES:
        sizes = read(folder / f"{shape}.csv")
        scans.extend(dict(shape=shape, **r) for r in sizes)
        for cap in CAPS:
            dest = folder / f"{shape}-{cap}"
            chosen = select(sizes, cap)
            methods = [m for m in menu if m not in chosen or chosen[m][0]]
            if sparse:
                build_rows = read(dest / "builds.csv")
                require([r["method"] for r in build_rows] == methods, "Missing field builds")
                for r in build_rows:
                    require(0 < float(r["seconds"]) < 60, "Invalid build duration")
                    for key in ("load_before", "load_after"):
                        require(0 <= float(r[key]) < 2.5, "Busy build")
                    if r["method"] in SPARSE:
                        require(37449 <= int(r["candidates"]) <= 135753, "Invalid tree size")
                    builds.append(dict(shape=shape, kib=cap, **r))
            stats = read(dest / "stats.csv")
            times = read(dest / "times.csv")
            datasets = SETS if any(n for n, _ in chosen.values()) else SETS[:2]
            require(
                [(r["dataset"], r["method"]) for r in stats]
                == [(s, m) for s in datasets for m in methods],
                "Incomplete metrics",
            )
            require(len(times) == 12 * len(stats), "Incomplete timing log")
            timings.extend(dict(shape=shape, kib=cap, **r) for r in times)
            for dataset in SETS:
                subset = [r for r in times if r["dataset"] == dataset]
                if dataset in datasets:
                    verify_order(subset, methods)
                    path = dest / f"{dataset}.bin"
                    points = verify_points(path, shape)
                    digest = sha(path)
                    if dataset != "band":
                        require(
                            len(points) == 32768
                            and hashes.setdefault((shape, dataset), digest) == digest,
                            "Changed queries",
                        )
                    if dataset == "volume":
                        volume = points
                    if dataset == "band":
                        verify_band(volume, points, chosen, shape)
                for m in menu:
                    n, size = chosen.get(m, (0, 0))
                    row = dict(
                        shape=shape,
                        kib=cap,
                        dataset=dataset,
                        method=m,
                        status="ok",
                        n=n or "",
                        voxel_size=2 / n if n else "",
                        bytes="",
                        count="",
                        mae="",
                        max_abs="",
                        median_ns="",
                        forward_ns="",
                        reverse_ns="",
                        min_load="",
                        max_load="",
                        queries_sha256="",
                        predictions_sha256="",
                    )
                    results.append(row)
                    if m not in methods or dataset not in datasets:
                        row["status"] = "no_fit" if m not in methods else "no_band"
                        continue
                    s = next(r for r in stats if r["dataset"] == dataset and r["method"] == m)
                    actual = int(s["bytes"])
                    require(0 < actual <= cap * 1024 and (not n or size == actual), "Byte mismatch")
                    pred = dest / f"{dataset}-{m}.bin"
                    values = np.fromfile(pred, dtype=np.float64)
                    require(int(s["count"]) == len(values) == len(points), "Wrong count")
                    if n and dataset == "volume":
                        # Beyond five voxels every corner is outside the three-voxel band.
                        truth = points[:, 3]
                        far = np.abs(truth) > 5 * row["voxel_size"]
                        background = np.sign(truth[far]) * 3 * row["voxel_size"]
                        require(
                            np.allclose(values[far], background, rtol=0, atol=1e-6),
                            "Wrong signed background",
                        )
                    err = np.abs(values - points[:, 3])
                    require(
                        np.all(np.isfinite(err))
                        and np.allclose(
                            [err.mean(), err.max()],
                            [float(s["mae"]), float(s["max_abs"])],
                            rtol=1e-12,
                            atol=1e-15,
                        ),
                        "Error mismatch",
                    )
                    records = [r for r in subset if r["method"] == m]
                    ns = [float(r["ns"]) for r in records]
                    loads = [float(r[k]) for r in records for k in ("load_before", "load_after")]
                    row.update(
                        bytes=actual,
                        count=len(values),
                        mae=s["mae"],
                        max_abs=s["max_abs"],
                        median_ns=median(ns),
                        forward_ns=median(ns[::2]),
                        reverse_ns=median(ns[1::2]),
                        min_load=min(loads),
                        max_load=max(loads),
                        queries_sha256=digest,
                        predictions_sha256=sha(pred),
                    )
    out.mkdir(exist_ok=True, parents=True)
    if sparse:
        baseline = [r for r in results if r["method"] in METHODS]
        original = read(ROOT / "docs/nanovdb/cells.csv")
        require(len(baseline) == len(original), "Incomplete baseline")
        for old, new in zip(original, baseline):
            for k in (
                "shape",
                "kib",
                "dataset",
                "method",
                "status",
                "bytes",
                "n",
                "count",
                "queries_sha256",
                "predictions_sha256",
            ):
                require(str(new[k]) == old[k], f"Original {k} changed")
        write(out / "builds.csv", builds)
    else:
        write(out / "sizes.csv", scans)
    write(out / "cells.csv", results)
    write(out / "rounds.csv", timings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--cpu", type=int, default=2)
    parser.add_argument("--lock", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--study", choices=("cell", "develop", "sparse"), default="cell")
    args = parser.parse_args()
    collect(args.exe.resolve(), args.folder, args.lock, args.cpu, args.study)
    out = args.out or args.folder / "report"
    if args.study == "develop":
        development(args.folder, out)
    else:
        summarize(args.folder, out, args.study == "sparse")


if __name__ == "__main__":
    main()
