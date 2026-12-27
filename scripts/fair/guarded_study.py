"""Run the guarded fit panel with at most two workers and atomic shape checkpoints."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

# isort: split
from fair_study import ENCODINGS, SHAPES, largest, read, write

PANEL = (
    "triangle",
    "square_plate",
    "pentagon",
    "octagon_plate",
    "taper",
    "washer",
    "sleeve",
    "drum",
    "ring",
    "pill",
    "skin",
    "soft_drum",
)
DEVELOPMENT = (
    [("old", i, "old_" + SHAPES[i]) for i in range(4)]
    + [("seen", i, "seen_" + SHAPES[i]) for i in (2, 7, 9)]
    + [("dev", i, PANEL[i]) for i in (0, 1, 5, 6)]
)
FINAL = [("final", i, s) for i, s in enumerate(PANEL)]
EVIDENCE = ROOT / "docs" / "guarded"
CAPS = (384, 512, 768, 1024)
KINDS = ("gauss", "guarded", "vertices", "narrow", "wide")
METHODS = tuple(f"{kind}_{enc}" for kind in KINDS for enc in ENCODINGS)


def run(args, jobs):
    binary = sha(args.exe)
    os.environ["MALLOC_ARENA_MAX"] = "2"

    def worker(cpu, group):
        for mode, index, name in group:
            dest = args.folder / name
            config = dict(mode=mode, index=index, binary=binary)
            if dest.exists():
                require(json.loads((dest / "job.json").read_text()) == config, "Changed checkpoint")
                continue
            with tempfile.TemporaryDirectory(dir=args.folder) as tmp:
                subprocess.run(
                    [
                        "taskset",
                        "-c",
                        str(cpu),
                        "prlimit",
                        "--as=1258291200",
                        args.exe,
                        mode,
                        str(index),
                        tmp,
                    ],
                    check=True,
                )
                (Path(tmp) / "job.json").write_text(json.dumps(config))
                Path(tmp).rename(dest)

    args.folder.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=len(args.cpus)) as pool:
        futures = [
            pool.submit(worker, cpu, jobs[i :: len(args.cpus)]) for i, cpu in enumerate(args.cpus)
        ]
        for f in futures:
            f.result()


def collect(folder, dest, dev):
    menu, controls, rows = [], [], []
    binaries = set()
    for mode, index, name in DEVELOPMENT if dev else FINAL:
        base = folder / name
        job = json.loads((base / "job.json").read_text())
        binaries.add(job["binary"])
        require(job["mode"] == mode and job["index"] == index and len(binaries) == 1, "Mixed run")
        controls.extend(dict(shape=name, **row) for row in read(base / "controls.csv"))
        sizes = read(base / "sizes.csv") if not dev or name == "square_plate" else []
        menu.extend(dict(shape=name, **row) for row in sizes)
        for cap in (384, 1024) if dev else CAPS:
            raw = read(base / f"{cap}.csv")
            by_name = {r["method"]: r for r in raw}
            require(len(raw) == len(by_name) and by_name.keys() <= set(METHODS), "Bad methods")
            for method in METHODS:
                if dev and not method.startswith(("gauss_", "guarded_")):
                    continue
                row = by_name.get(method)
                if row:
                    rows.append(
                        dict(
                            shape=name,
                            kib=cap,
                            status="ok",
                            unused=cap * 1024 - int(row["bytes"]),
                            **row,
                        )
                    )
                else:
                    require(
                        method.startswith(("wide", "narrow")) and not largest(sizes, cap, method),
                        "Missing field",
                    )
                    rows.append(dict(shape=name, kib=cap, status="no-fit", method=method))
    dest.mkdir(parents=True, exist_ok=True)
    if dev:
        write(
            dest / "development.csv",
            [
                {
                    k: r[k]
                    for k in (
                        "shape",
                        "kib",
                        "method",
                        "bytes",
                        "near_mean",
                        "jump_mean",
                        "jump_p99",
                        "jump_max",
                        "components",
                        "chi",
                        "boundary",
                        "nonmanifold",
                        "missed",
                        "false",
                    )
                }
                for r in rows
            ],
        )
    else:
        write(dest / "sizes.csv", menu)
        write(dest / "controls.csv", controls)
        write(dest / "cells.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=("dev", "final"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--cpus", nargs="+", type=int, default=[2])
    parser.add_argument("--output", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    require(1 <= len(args.cpus) <= 2, "Use one or two CPUs")
    if args.exe:
        run(args, DEVELOPMENT if args.dataset == "dev" else FINAL)
    collect(args.folder, args.output, args.dataset == "dev")
