"""Freeze source/executable before a fresh refinement experiment; retain failures."""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from study_run import run_study
from verification import require


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--development", action="store_true")
    p.add_argument("--selection", type=Path)
    a = p.parse_args()
    if not a.development and not a.selection:
        raise ValueError("Final execution requires frozen development selection")
    inputs = {}
    arguments = []
    if a.development:
        arguments += ["--development"]
    else:
        frozen = json.loads(a.selection.read_text())
        require(sha(Path(frozen["development_csv"])) == frozen["development_sha256"])
        arguments += ["--k", str(frozen["k"])]
        inputs["selection.json"] = a.selection
    if a.smoke:
        arguments += ["--smoke"]
    return run_study(a.out, a.exe, "refinement-protocol.md", arguments, inputs=inputs)


if __name__ == "__main__":
    raise SystemExit(main())
