"""Freeze source/executable before a fresh distortion diagnostic; retain failures."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from study_run import run_study


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--smoke", action="store_true")
    a = p.parse_args()
    arguments = []
    if a.smoke:
        arguments += ["--smoke"]
    return run_study(a.out, a.exe, "distortion-protocol.md", arguments)


if __name__ == "__main__":
    raise SystemExit(main())
