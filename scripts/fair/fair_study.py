"""Stage-one Linux runner. Keep private builds and any later timing outside the evidence."""

import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

SHAPES = (
    "sphere",
    "torus",
    "thin_box",
    "double_sphere",
    "capsule",
    "rounded_box",
    "cylinder",
    "hex_prism",
    "link",
    "frustum",
    "shell",
    "rounded_cylinder",
)
CAPS = (8, 16, 32, 64, 384, 512, 768, 1024)
ENCODINGS = ("f32", "q8")
METHODS = tuple(
    f"{kind}_{enc}"
    for enc in ENCODINGS
    for kind in ("packed", "vertices", "gauss", "plain", "fitted")
)
EVIDENCE = ROOT / "docs" / "fair-fit"


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def largest(sizes, cap, enc):
    return max((int(s["n"]) for s in sizes if int(s[enc]) <= 1024 * cap), default=0)


def worker(args, cpu, indices):
    for index in indices:
        shape = SHAPES[index]
        folder = args.folder / shape
        folder.mkdir(exist_ok=True)

        def job(action, target, *params):
            cmd = [str(args.exe), args.dataset, action, str(index), *map(str, params)]
            config = {"binary": args.digest, "args": cmd[1:], "cpu": cpu}
            if target.exists():
                require(json.loads((target / "job.json").read_text()) == config, "Changed job")
                return
            while True:
                with tempfile.TemporaryDirectory(dir=folder) as tmp:
                    command = ["taskset", "-c", str(cpu), "prlimit", "--as=1258291200", *cmd, tmp]
                    if action == "time":
                        import fcntl

                        if os.getloadavg()[0] >= 2.5:
                            time.sleep(15)
                            continue
                        with args.lock.open("a") as lock:
                            fcntl.flock(lock, fcntl.LOCK_EX)
                            result = subprocess.run(command)
                        if result.returncode == 75:
                            time.sleep(15)
                            continue
                        result.check_returncode()
                    else:
                        subprocess.run(command, check=True)
                    (Path(tmp) / "job.json").write_text(json.dumps(config))
                    Path(tmp).rename(target)
                    print(shape, target.name, flush=True)
                    return

        if args.timing:
            sizes = [r for r in read(EVIDENCE / "sizes.csv") if r["shape"] == shape]
            require(len(sizes) == 61, "Missing published sizes")
        else:
            job("scan", folder / "scan")
            sizes = read(folder / "scan" / "sizes.csv")
        for cap in CAPS if args.dataset == "final" else (8, 384, 1024):
            job(
                "time" if args.timing else "cell",
                folder / str(cap),
                cap,
                *(largest(sizes, cap, e) for e in ENCODINGS),
            )


def collect(folder, dest):
    """Combine worker rows, inserting explicit no-fits. Exclude all timing."""
    controls, menu, rows = [], [], []
    binary = json.loads((folder / SHAPES[0] / "scan" / "job.json").read_text())["binary"]

    def check_job(path, action, index, *params):
        job = json.loads((path / "job.json").read_text())
        require(
            job["binary"] == binary
            and job["args"] == ["final", action, str(index), *map(str, params)],
            "Mixed run or changed job",
        )

    for index, shape in enumerate(SHAPES):
        base = folder / shape
        check_job(base / "scan", "scan", index)
        sizes = read(base / "scan" / "sizes.csv")
        menu.extend({"shape": shape, **s} for s in sizes)
        controls.extend({"shape": shape, **c} for c in read(base / "scan" / "controls.csv"))
        for cap in CAPS:
            check_job(
                base / str(cap),
                "cell",
                index,
                cap,
                *(largest(sizes, cap, enc) for enc in ENCODINGS),
            )
            raw = read(base / str(cap) / "rows.csv")
            methods = {r["method"]: r for r in raw}
            require(len(raw) == len(methods) and methods.keys() <= set(METHODS), "Invalid methods")
            for name in METHODS:
                row = methods.get(name)
                if row:
                    rows.append(
                        dict(
                            shape=shape,
                            kib=cap,
                            status="ok",
                            unused=1024 * cap - int(row["bytes"]),
                            **row,
                        )
                    )
                else:
                    require(
                        name.startswith(("plain_", "fitted_"))
                        and not largest(sizes, cap, name.split("_")[1]),
                        "Missing field",
                    )
                    rows.append(dict(shape=shape, kib=cap, status="no-fit", method=name))
    dest.mkdir(parents=True, exist_ok=True)
    for filename, data in (("controls", controls), ("sizes", menu), ("cells", rows)):
        write(dest / f"{filename}.csv", data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=("dev", "final", "collect"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--output", type=Path, default=EVIDENCE)
    parser.add_argument("--cpus", type=int, nargs="+", default=[2])
    parser.add_argument("--timing", action="store_true")
    parser.add_argument("--lock", type=Path)
    args = parser.parse_args()
    if args.dataset == "collect":
        collect(args.folder, args.output)
        return
    require(args.exe and args.exe.is_file(), "Supply --exe")
    require(1 <= len(args.cpus) <= 2, "Use one or two CPUs")
    if args.timing:
        require(
            args.lock and args.dataset == "final" and len(args.cpus) == 1,
            "Timing requires a lock and one CPU",
        )
    os.environ["MALLOC_ARENA_MAX"] = "2"
    args.exe = args.exe.resolve()
    args.digest = sha(args.exe)
    args.folder.mkdir(parents=True, exist_ok=True)
    indices = range(12 if args.dataset == "final" else 4)
    with ThreadPoolExecutor(max_workers=len(args.cpus)) as pool:
        jobs = [
            pool.submit(worker, args, cpu, indices[i :: len(args.cpus)])
            for i, cpu in enumerate(args.cpus)
        ]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
