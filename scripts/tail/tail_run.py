"""Run one frozen stage in a new directory, retaining partial failures and hashes."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from study_run import run_study


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--stage", choices=["resolution", "development", "evaluation"], required=True)
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--grid", type=int)
    a = p.parse_args()
    arguments = ["--stage", a.stage]
    if a.smoke:
        arguments.append("--smoke")
    if a.grid is not None:
        arguments += ["--grid", str(a.grid)]
    return run_study(a.out, a.exe, "tail-protocol.md", arguments)


if __name__ == "__main__":
    raise SystemExit(main())
