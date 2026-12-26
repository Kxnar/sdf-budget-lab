"""Interleave warm serial and batched workers on an existing CPU matrix."""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

# isort: split
from cpu_bench import QUERY_COUNT, SHAPES

CAPS = (8192, 16384, 32768, 65536)


def torus_obj(folder):
    lines = (ROOT / "fixtures/torus.off").read_text().splitlines()
    vertices, faces, _ = map(int, lines[1].split())
    require(lines[0] == "OFF" and len(lines) == 2 + vertices + faces)
    with (folder / "torus.obj").open("x") as stream:
        for vertex in lines[2 : 2 + vertices]:
            print("v", vertex, file=stream)
        for face in lines[2 + vertices :]:
            count, a, b, c = map(int, face.split())
            require(count == 3)
            print("f", a + 1, b + 1, c + 1, file=stream)


def compare(timings):
    """Pair each call with a serial loop reading the same input layout."""
    rows = []
    for name, values in timings.items():
        if name.startswith("baseline"):
            continue
        suffix = "_samples" if name.endswith("samples") else ""
        controls = ["baseline" + suffix]
        if name in ("samples", "batch"):
            controls.append("serial" + suffix)
        for control in controls:
            base = timings[control]
            delta = [100 * (x / y - 1) for x, y in zip(values, base, strict=True)]
            rows.append(
                dict(
                    mode=name,
                    control=control,
                    control_ns=median(base),
                    query_ns=median(values),
                    paired_pct=median(delta),
                    forward_pct=median(delta[::2]),
                    reverse_pct=median(delta[1::2]),
                    wins=sum(d < 0 for d in delta),
                    rounds=len(delta),
                )
            )
    return rows


def cell(args, writer, shape, method, cap):
    compact = method == "compact"
    inputs = args.inputs / f"{shape}_{8192 if compact else cap}" / "inputs"
    manifest = json.loads((inputs.parent / "manifest.json").read_text(encoding="utf-8"))
    for name, digest in manifest["inputs"].items():
        require(sha(inputs / name) == digest, f"Changed input: {name}")
    modes = ["baseline", "serial"]
    if not compact and not args.serial_only:
        modes += ["batch", "baseline_samples", "serial_samples", "samples"]
    with ExitStack() as stack:
        workers = {}
        for key, exe in (("baseline", args.baseline), ("candidate", args.candidate)):
            out = args.folder / f"{key}.bin"
            worker = stack.enter_context(
                subprocess.Popen(
                    [exe, inputs, shape, method, str(cap), out],
                    stdin=subprocess.PIPE,
                    stdout=subprocess.PIPE,
                    text=True,
                )
            )
            workers[key] = worker, out
        expected = None
        loads = []
        timings = {key: [] for key in modes}
        for index in range(-1, args.rounds):
            for mode in reversed(modes) if index % 2 else modes:
                baseline = mode.startswith("baseline")
                worker, out = workers["baseline" if baseline else "candidate"]
                load = os.getloadavg()[0] if hasattr(os, "getloadavg") else None
                print(mode.replace("baseline", "serial"), file=worker.stdin, flush=True)
                elapsed = float(worker.stdout.readline())
                require(math.isfinite(elapsed) and elapsed > 0)
                require(out.stat().st_size == 8 * QUERY_COUNT)
                digest = sha(out)
                if expected is None:
                    expected = digest
                require(digest == expected, f"Changed bits: {shape} {cap} {method} {mode}")
                if index >= 0:
                    writer.writerow([shape, method, cap, index, mode, load, elapsed, digest])
                    timings[mode].append(elapsed)
                    if load is not None:
                        loads.append(load)
        for worker, out in workers.values():
            worker.stdin.close()
            require(worker.wait() == 0)
            out.unlink()
    rows = compare(timings)
    print(shape, cap, method, [round(row["paired_pct"], 2) for row in rows], flush=True)
    return [
        dict(
            shape=shape,
            method=method,
            cap_or_codec=cap,
            load1=median(loads) if loads else None,
            **row,
        )
        for row in rows
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "inputs", "baseline", "candidate"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--serial-only", action="store_true")
    parser.add_argument("--rounds", type=int, default=12)
    parser.add_argument("--study", choices=("compact", "fields", "all"), default="all")
    args = parser.parse_args()
    require(args.rounds >= 4 and args.rounds % 2 == 0)
    args.folder.mkdir(parents=True)
    rows = []
    with (args.folder / "rounds.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "shape",
                "method",
                "cap_or_codec",
                "round",
                "mode",
                "load1",
                "query_ns",
                "predictions_sha256",
            ]
        )
        if args.study != "fields":
            torus_obj(args.folder)
            for codec in range(1, 6):
                rows.extend(cell(args, writer, "torus", "compact", codec))
                stream.flush()
        if args.study != "compact":
            for shape in SHAPES:
                for cap in CAPS:
                    for method in ("grid", "q8", "f32"):
                        rows.extend(cell(args, writer, shape, method, cap))
                        stream.flush()
    with (args.folder / "summary.csv").open("x", newline="") as stream:
        summary = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        summary.writeheader()
        summary.writerows(rows)


if __name__ == "__main__":
    main()
