# Mixed allocation under a 32 KiB cap

The balanced loss cut near-surface mean absolute error (MAE) by **17.7%** versus pure
tail allocation. Near-surface CVaR99 rose **1.9%** and weaker-side probe recall rose
from **76.04% to 79.23%**. That meets the [predeclared comparison](pareto-protocol.md),
including the 5% tail tolerance and all larger controls. **No policy passed the small
features.** The clearest improvement was partial preservation of the sphere gap.

## What traded off?

Each row averages 12 paired cases on the same depth-five q8 candidate trees. The two
distance columns use near-surface queries, in thousandths of a scene unit. CVaR99
averages each case's 500 largest absolute errors out of 50,000. Recall averages the
lower of the inside and outside sign recalls in each case. Bytes include the 64-byte
query object and the whole packed buffer. Lower is better except for recall.

| Policy | MAE | CVaR99 | Recall | Mean bytes | On mean frontier | Case frontiers / 12 |
|---|---:|---:|---:|---:|:---:|---:|
| mse | 7.735 | 23.771 | 79.98% | 32,628 | Yes | 8 |
| mean | 7.069 | 24.158 | 80.24% | 32,628 | Yes | 10 |
| tail | 9.116 | 23.444 | 76.04% | 32,628 | No | 3 |
| sign | 6.347 | 37.699 | 88.44% | 29,100 | Yes | 12 |
| half | 8.211 | 23.446 | 76.04% | 32,628 | No | 1 |
| light | 8.032 | 23.409 | 76.04% | 32,628 | Yes | 5 |
| balanced | 7.505 | 23.881 | 79.23% | 32,628 | Yes | 8 |
| guard | 7.223 | 25.193 | 80.53% | 32,628 | Yes | 3 |

**Light dominates tail and half on the means.** It matches their recall and storage
and reduces both errors. Its CVaR99 advantage over tail is only 0.15%, with wins in
7/12 cases. The other six policies remain on the frontier even when bytes are omitted.
Pure sign uses 21,252–32,628 bytes because ties favour smaller fields. Its low MAE
comes with a 61% higher near-surface tail than pure tail allocation.

Balanced reduces MAE in 12/12 cases, but exceeds the 5% tail tolerance in three
individual cases. Its largest CVaR99 regression is 12.8% on the .060 gap. Even pure
mean beats balanced on MAE and recall overall, at a slightly higher CVaR99.
Percentages compare equal-case means unless a case is specified.

## Where did the geometry change?

| Smaller feature | Weaker side | Tail, seeds 73101 / 73102 | Balanced, same seeds |
|---|---|---:|---:|
| Wall half-thickness .020 | Inside | 12.11% / 12.11% | 12.11% / 17.58% |
| Torus tube radius .035 | Inside | 80.08% / 80.08% | 80.08% / 80.08% |
| Sphere gap .060 | Outside | 68.75% / 68.75% | 85.16% / 85.16% |

Every policy passed both 95% recall checks on all six larger controls and failed at
least one check on each smaller case. These probes measure sign retention only.
The [fidelity experiment](fidelity-study.md) also added local labels and deeper
candidates. Here only the loss changed. These results establish neither topology
nor dimensional accuracy.

## Risk away from the surface and cost per query

Uniform MAE and CVaR99 rose **7.0% and 8.7%** for balanced versus tail. Both worsened
in every case. Uniform errors use 50,000 separate points per case and the same units
as above. Timing columns average per-field medians and interquartile ranges (IQRs)
over eight warm, rotating-order near-query batches.

| Policy | Uniform MAE | Uniform CVaR99 | ns/query | IQR, ns |
|---|---:|---:|---:|---:|
| mse | 8.875 | 28.590 | 36.47 | 0.45 |
| mean | 9.336 | 30.954 | 37.27 | 0.35 |
| tail | 8.498 | 25.691 | 34.67 | 0.45 |
| sign | 27.677 | 92.943 | 36.76 | 0.44 |
| half | 8.659 | 26.590 | 35.98 | 0.42 |
| light | 8.750 | 26.820 | 36.24 | 0.38 |
| balanced | 9.095 | 27.937 | 37.04 | 0.43 |
| guard | 9.351 | 28.984 | 37.33 | 0.46 |

Timing includes scalar queries and checksum accumulation on one Ryzen 7 5700U,
GCC 16.2.1 Release, Linux x86-64. Machine load and frequency can change. Timing
does not enter dominance.

## Method and limits

The [allocator](../src/core/tail.cpp) combines fitting MAE, a threshold bound on
CVaR99 and the wrong-sign fraction, scaled by .01, .03 and .10 respectively.
Balanced gives each term one third of the weight. Each case shares 10,000 fitting
points and separate, paired evaluation streams across policies. At each threshold
the additive objective permits exact tree knapsack. Selection is exact over the finite
grid up to floating-point arithmetic. The grid need not contain the continuous optimum.

An empirical frontier retains every tested choice that no other choice matches or
beats on every axis while strictly improving one. The table compares means and
counts membership on separately computed case frontiers. Two seeds and three familiar
translated shapes give descriptive results only. Other weights or prunings can give
other trade-offs.

## Reproduce

Use a 64-bit little-endian build with Boost headers, Python 3.11+ and NumPy.
Use new output paths. The first Python command is a small smoke run.

```sh
cmake -S . -B build -DSDF_WITH_CGAL=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --target sdf_pareto_bench sdf_tail_tests --parallel 2
ctest --test-dir build -R sdf_tail_correctness --output-on-failure
python scripts/pareto/pareto_study.py runs/mix-smoke --exe build/sdf_pareto_bench --smoke
python scripts/pareto/pareto_study.py runs/mix --exe build/sdf_pareto_bench
python -O scripts/pareto/pareto_study.py runs/mix --verify-only
python scripts/pareto/pareto_plot.py runs/mix-verified runs/mix-frontier.html
```

Open the offline HTML plot to compare all four axes. The driver saves raw data,
a sibling `-source` snapshot and a `-verified` directory with `cases.csv`, `summary.csv`
and `checks.json`. Random distributions may vary across standard libraries.

The [verifier](../scripts/pareto/pareto_study.py) checked all **96 fields and 10,605,120
predictions** against the independent NumPy decoder. It checked sample labels, probes,
packed coverage, caps, selected fitting scores, grid and trace winners, and timing
checksums. A second verification matched the saved summaries. Full-run verification
does not re-solve every DP. The [small-tree tests](../tests/test_tail.cpp) independently
enumerate all 257 prunings before applying the cap. The measured raw manifest has
SHA-256 `aa127ba1ee331cb1fd3d4255a9145a7330663552353e25d7a4bf70e6a77b757c`.
