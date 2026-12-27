"""Verify three deliberate regressions using isolated headers and the Release core."""

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT
from verification import require

MUTATIONS = (
    ("fair_probes.hpp", "b = field(p + d)", "b = field(p - d)", "Missed step across leaf faces"),
    ("fair_probes.hpp", "--result.chi;", "++result.chi;", "Bad closed sphere"),
    (
        "fair_fit.hpp",
        "acc.setValue(coords[i], float(x[i]));",
        "(void)x[i];",
        "Stored fit differs from objective",
    ),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("nanovdb", type=Path)
    args = parser.parse_args()
    subprocess.run([args.build / "sdf_fair_tests"], check=True)
    for header, before, after, expected in MUTATIONS:
        with tempfile.TemporaryDirectory(dir=args.build) as name:
            folder = Path(name)
            source = (ROOT / "src/apps" / header).read_text()
            require(source.count(before) == 1, "Mutation site changed")
            (folder / header).write_text(source.replace(before, after))
            exe = folder / "broken"
            subprocess.run(
                [
                    "g++",
                    "-std=c++17",
                    "-ffp-contract=off",
                    "-pthread",
                    "-I",
                    folder,
                    "-I",
                    ROOT / "src/apps",
                    "-I",
                    ROOT / "include",
                    "-isystem",
                    args.nanovdb,
                    ROOT / "tests/test_fair.cpp",
                    args.build / "libsdf_core.a",
                    "-o",
                    exe,
                ],
                check=True,
            )
            result = subprocess.run([exe], capture_output=True, text=True)
            require(result.returncode == 1 and result.stderr.strip() == expected, result.stderr)
            print("Caught", expected, flush=True)


if __name__ == "__main__":
    main()
