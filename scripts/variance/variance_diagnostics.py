"""Post-evaluation checks of field differences and reflected errors. No reselection."""

import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import script_paths  # noqa: F401

# isort: split
from hashing import sha
from pareto_study import manifest
from tail_evidence import rows
from variance_study import FIELDS, METHODS
from verification import require


def diagnostics(raw):
    verified = raw.with_name(raw.name + "-verified")
    manifest(raw)
    manifest(verified)
    checks = json.loads((verified / "checks.json").read_text())
    require(sha(raw / "SHA256SUMS.json") == checks["raw_manifest"], "Different raw evidence")
    paths = [raw / row["case"] for row in rows(verified / "costs.csv")]
    traces = [rows(path / "validation.csv") for path in paths]
    for n in sorted({int(r["n"]) for r in traces[0]}):
        for method in METHODS:
            variances = []
            for trace in traces:
                scores = np.array(
                    [
                        [float(r[f"mae{k}"]) for k in range(FIELDS)]
                        for r in trace
                        if int(r["n"]) == n and r["method"] == method
                    ]
                )
                for a, b in combinations(scores.T, 2):
                    variances.append((a - b).var(ddof=1))
            print(f"{n} {method} mean variance of MAE differences {np.mean(variances):.6g}")
        correlations = []
        side = round(n ** (1 / 3))
        for path in paths:
            data = np.fromfile(path / f"antithetic{side}.bin", dtype="<f8").reshape(-1, 4 + FIELDS)
            errors = np.abs(data[:, 4:] - data[:, 3:4])
            for x in errors.T:
                correlations.append(np.corrcoef(x[::2], x[1::2])[0, 1])
        print(
            f"{n} reflected error correlation, min / mean / max",
            *(f"{stat(correlations):.3f}" for stat in (min, np.mean, max)),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    diagnostics(parser.parse_args().raw)
