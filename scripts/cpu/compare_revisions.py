"""Build two Git snapshots in isolation and run the paired CPU matrix."""

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from contextlib import contextmanager
from pathlib import Path
from statistics import median
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT

# isort: split
from cpu_bench import SHAPES, run_matrix, validate_config
from hashing import sha

BASE = "abc5b1d2fba7974f326252da5f21ef22a59e0696"
CANDIDATE = "8d195673fafb600f200488207997881ed9a2969a"
DRIVER = "68ecdedf50b5253a1ad0e912a3acaeb039bc1745"
APP = "src/apps/cpu_benchmark.cpp"


@contextmanager
def timing_lock(path):
    """Cooperate with other timing jobs. Never remove another process's lock."""
    if path is None:
        yield
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    if os.name == "posix" and path.is_file():
        import fcntl

        with path.open("a") as stream:
            fcntl.flock(stream, fcntl.LOCK_EX)
            yield
        return
    while True:
        try:
            path.mkdir()
            break
        except FileExistsError:
            if not path.is_dir():
                raise
            time.sleep(2)
    try:
        yield
    finally:
        path.rmdir()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def build_snapshot(folder, ref, boost, native):
    commit = git("rev-parse", "--verify", "--end-of-options", f"{ref}^{{commit}}").decode().strip()
    src = folder / "src"
    build = folder / "build"
    folder.mkdir()
    archive = folder / "source.zip"
    git("archive", "--format=zip", "-o", archive, commit, "CMakeLists.txt", "include", "src")
    with ZipFile(archive) as files:
        files.extractall(src)
    archive.unlink()
    if not native:
        driver = git("show", f"{DRIVER}:{APP}")
        if commit == BASE:
            # abc5b1d predates CornerEvaluation. Preserve its original constructor.
            driver = driver.replace(b", Box{}, CornerEvaluation::deduplicated", b"")
        (src / APP).write_bytes(driver)
    flags = ["-DCMAKE_BUILD_TYPE=Release", "-DSDF_WITH_CGAL=OFF", "-DBUILD_TESTING=OFF"]
    if boost:
        flags.append(f"-DSDF_BOOST_HEADERS={boost.resolve().as_posix()}")
    subprocess.run(["cmake", "-S", src, "-B", build, *flags], check=True)
    subprocess.run(
        ["cmake", "--build", build, "--config", "Release", "--target", "sdf_cpu_bench", "-j2"],
        check=True,
    )
    name = "sdf_cpu_bench.exe" if os.name == "nt" else "sdf_cpu_bench"
    exe = build / "Release" / name if (build / "Release" / name).exists() else build / name
    return exe, dict(commit=commit, app_sha256=sha(src / APP), binary_sha256=sha(exe))


def export_rounds(folder):
    """Keep individual paired timings available without publishing native binary inputs."""
    columns = (
        "budget",
        "round",
        "side",
        "method",
        "load1",
        "build_ms",
        "query_ns",
        "predictions_sha256",
    )
    with (folder / "rounds.csv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["shape", *columns])
        for raw in sorted(folder.glob("*/observations.jsonl")):
            manifest = json.loads(raw.with_name("manifest.json").read_text(encoding="utf-8"))
            if sha(raw) != manifest["observations_sha256"]:
                raise ValueError(f"Changed observations in {raw.parent}")
            for line in raw.read_bytes().splitlines():
                row = json.loads(line)
                writer.writerow([manifest["workload"]["shape"], *(row[k] for k in columns)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--baseline", default=BASE)
    parser.add_argument("--candidate", default=CANDIDATE)
    parser.add_argument("--native", action="store_true", help="original torus-only executables")
    parser.add_argument("--boost", type=Path, help="include directory containing boost/")
    parser.add_argument(
        "--lock", type=Path, help="shared lock directory or existing POSIX flock file"
    )
    parser.add_argument("--rounds", type=int, default=12)
    args = parser.parse_args()
    budgets = (8192, 16384, 32768, 65536)
    validate_config(args.rounds, budgets[0])
    folder = args.folder.resolve()
    folder.mkdir(parents=True)
    exes, sources = {}, {}
    for side in ("baseline", "candidate"):
        exes[side], sources[side] = build_snapshot(
            folder / side, getattr(args, side), args.boost, args.native
        )
    (folder / "sources.json").write_text(json.dumps(sources, indent=2) + "\n", encoding="utf-8")
    with timing_lock(args.lock):
        rows = run_matrix(
            folder / "results",
            exes["candidate"],
            exes["baseline"],
            args.rounds,
            ("torus",) if args.native else SHAPES,
            budgets,
            0.04,
        )
    export_rounds(folder / "results")
    changes = [r["paired_query_pct"] for r in rows if r["method"] == "packed_q8"]
    print(f"packed_q8 paired change, median of {len(changes)} cells: {median(changes):.3f}%")
    print(f"Range: {min(changes):.3f}% to {max(changes):.3f}%")


if __name__ == "__main__":
    main()
