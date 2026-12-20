"""Snapshot and execute a new, immutable fidelity experiment."""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from study_run import run_study
from verification import require


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--exe", type=Path, default=Path("build-core/Release/sdf_fidelity_bench.exe"))
    p.add_argument("--k", type=int, default=32)
    p.add_argument("--penalty", type=float, default=0)
    p.add_argument("--seed", type=int, default=40)
    p.add_argument("--quick", action="store_true")
    p.add_argument("--quadrature", type=int, default=0)
    p.add_argument("--frozen", type=Path)
    a = p.parse_args()
    if a.seed != 40:
        require(a.frozen, "Fresh evaluation requires frozen selection")
    if a.frozen:
        frozen = json.loads(a.frozen.read_text())
        require((a.k, a.penalty) == (frozen["k"], frozen["lambda"]))
        require(a.quadrature == frozen.get("quadrature", 0))
        for file, expected in frozen.get("source_sha256", {}).items():
            require(sha(ROOT / file) == expected, f"Frozen source changed: {file}")
    arguments = [
        "--k",
        str(a.k),
        "--lambda",
        str(a.penalty),
        "--seed-start",
        str(a.seed),
    ]
    arguments += ["--quadrature", str(a.quadrature)]
    if a.quick:
        arguments += ["--quick"]
    inputs = {"frozen.json": a.frozen} if a.frozen else None
    return run_study(a.out, a.exe, "fidelity-log.md", arguments, inputs=inputs, fixtures=True)


if __name__ == "__main__":
    raise SystemExit(main())
