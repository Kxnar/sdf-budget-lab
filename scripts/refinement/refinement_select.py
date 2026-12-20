"""Apply the predeclared fitting-only development selection rule."""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import script_paths  # noqa: F401

# isort: split
from hashing import sha
from tail_evidence import hashes, rows, write_csv
from verification import require, require_completed


def main():
    p = argparse.ArgumentParser()
    p.add_argument("development", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    if a.out.exists():
        raise ValueError("Use new selection directory")
    hashes(a.development)
    hashes(a.development.with_name(a.development.name + "-source"))
    require_completed(a.development)
    data = rows(a.development / "development.csv")
    require(len(data) == 56)
    keys = {(r["shape"], r["feature"], r["seed"]) for r in data}
    require(len(keys) == 8)
    comparisons = []
    for k in (32, 64, 128, 256, 512, 1024):
        excess = []
        for key in keys:
            case = [r for r in data if (r["shape"], r["feature"], r["seed"]) == key]
            case.sort(key=lambda r: int(r["k"]))
            require([int(r["k"]) for r in case] == [0, 32, 64, 128, 256, 512, 1024])
            require(
                all(
                    float(b["fit_sse"]) <= float(c["fit_sse"]) + 1e-12
                    for c, b in zip(case, case[1:])
                )
            )
            chosen = next(r for r in case if int(r["k"]) == k)
            reference = float(case[-1]["fit_sse"])
            excess.append(float(chosen["fit_sse"]) / reference - 1 if reference else 0.0)
        comparisons.append(
            dict(
                k=k,
                mean_excess=sum(excess) / len(excess),
                max_excess=max(excess),
                qualifies=int(sum(excess) / len(excess) <= 0.01 and max(excess) <= 0.05),
            )
        )
    k = next(r["k"] for r in comparisons if r["qualifies"])
    a.out.mkdir(parents=True)
    write_csv(a.out / "comparison.csv", comparisons)
    frozen = dict(
        k=k,
        development_csv=str((a.development / "development.csv").resolve()),
        development_sha256=sha(a.development / "development.csv"),
        rule="smallest K with mean SSE excess <=1% and every case <=5% versus K=1024",
    )
    (a.out / "selection.json").write_text(json.dumps(frozen, indent=2))
    print(json.dumps(dict(selection=frozen, comparisons=comparisons), indent=2))


if __name__ == "__main__":
    main()
