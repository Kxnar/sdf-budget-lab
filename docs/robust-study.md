# One 32 KiB field for an uncertain workload

**The robust selector failed the [predeclared test](robust-protocol.md).** It cut
mean worst-case MAE regret by **16.6%** versus a selector expecting equal traffic.
But near-surface MAE rose **7.1%**, beyond the 5% limit. In every case where the
two chose different fields, uniform accuracy improved and near-surface accuracy
fell. The price of protection depended strongly on how far the query mix could drift.

## What did protection buy?

Suppose 10–90% of calls are near the surface, with the rest uniform in the volume.
Regret is the extra mean absolute error (MAE) relative to choosing the best of nine
fields with hindsight at that mix. Each entry below averages 12 paired cases, in
**thousandths of a scene unit**. Take maxima within each case before averaging.
The worst MAE and worst regret can occur at different mixes.

| Validation selector | Worst regret | Worst MAE | 50/50 MAE | Uniform MAE | Near MAE | Uniform CVaR99 | Near CVaR99 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 10% near | 4.173 | 11.136 | 9.660 | 7.956 | 11.365 | 28.926 | 35.863 |
| Nominal (50%) | 0.997 | 9.501 | 8.202 | 9.563 | 6.841 | 31.571 | 25.074 |
| 90% near | 1.535 | 9.850 | 8.340 | 10.201 | 6.479 | 34.565 | 25.140 |
| Robust | **0.832** | **9.341** | 8.269 | 9.210 | 7.327 | 30.654 | 25.305 |

Robust lowered absolute worst MAE **1.7%** on average (8 wins, 1 tie, 3 losses).
Its worst increase was 5.1% on the .020 wall, seed 184301. The largest near MAE
penalty was **28.2%** on the .060 gap, same seed. Uniform MAE fell 3.7% overall.
CVaR99 averages the 500 largest errors of 50,000 **separately** in each regime.
Uniform CVaR99 fell 2.9% and near CVaR99 rose 0.9%. The largest near CVaR99
increase was 11.3% on the .060 wall, seed 184301.

### Stress the chosen fields without reselecting

| Possible near share | Nominal worst regret | Robust worst regret | Change | Robust wins / ties / losses |
|---|---:|---:|---:|---:|
| 25–75% | 0.357 | 0.439 | +23.1% | 5 / 1 / 6 |
| 10–90% | 0.997 | 0.832 | −16.6% | 10 / 1 / 1 |
| 0–100% | 1.637 | 1.313 | −19.8% | 11 / 1 / 0 |

The primary interval's only regret loss was the .060 wall, seed 184302 (+5.5%).
For a workload closer to the midpoint, nominal had the edge. Even the direct
50/50 **fit**, skipping validation selection, had worst regret 0.846 on the primary
interval. That descriptive check puts the robust advantage over a simpler baseline
at just 1.7%. The protocol's nominal comparator had equal search and validation
resources and chose weights from .5 to .8. Robust chose .4 five times and .5 seven times.

## Which signs survived?

| Selector | Inside recall | Outside recall | Mean weaker side | Small passes | Larger passes |
|---|---:|---:|---:|---:|---:|
| 10% near | 79.39% | 94.01% | 73.40% | 0/6 | 6/6 |
| Nominal | 88.35% | 94.01% | 82.36% | 0/6 | 6/6 |
| 90% near | 94.04% | 94.01% | 88.05% | 0/6 | 6/6 |
| Robust | 86.46% | 94.01% | 80.47% | 0/6 | 6/6 |

Both sides must reach 95%. Robust met the two-point mean recall tolerance and lost
no passing larger control. **One wall accounts for the entire 1.89-point loss.**
Inside recall at half-thickness .020 fell from 63.67% to 41.02% on seed 184301.
Both got 36.33% on the other seed. For both seeds and selectors, small torus inside
recall was 80.08% and small gap outside recall was 68.75%. These probes cannot
establish width or topology.

## Scope and cost

The [benchmark](../src/apps/robust_benchmark.cpp) uses two fresh seeds on six familiar
translated geometries. Within a case the nine q8 fields share one depth-five tree
and 5,000 fitting points per regime. Exact tree knapsack minimises additive fitting
MAE for each near weight .1 through .9 in steps of .1. Each selector uses the same
5,000 **other** points per regime. Final queries and sign probes come after selection.
The final hindsight reference is for scoring only.

For a fixed field, expected MAE is affine in near share. Subtracting the lowest
candidate MAE at each share cancels common baseline error and gives a maximum of
affine differences. Its worst value is attained at an endpoint. The
[selector](../src/core/robust.cpp) therefore solves the continuous validation interval
over these nine options up to floating point. Other prunings could improve regret.
Sampling noise, shared seeds across shapes and a small case set limit inference.

All fields used **32,628 bytes** including a 64-byte object. Only one is retained
for deployment. Mean per-case time was **192.7 ms** to build the tree and nine fields,
then **3.31 ms** to score 90,000 validation queries and select all four winners.
These exclude sample generation and file I/O. Warm near queries averaged 38.81 ns
for robust and 38.80 ns for nominal on a Ryzen 7 5700U, GCC 16.2.1 Release, Linux
x86-64. One timed batch per candidate including checksum gives no speed ranking.

## Reproduce

Use a little-endian 64-bit build, Boost headers, Python 3.11+ and NumPy. Use fresh
output paths. Standard libraries can generate different samples from the same seeds.

```sh
cmake -S . -B build -DSDF_WITH_CGAL=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --target sdf_robust_bench sdf_robust_tests --parallel 2
ctest --test-dir build -R sdf_robust_correctness --output-on-failure
python scripts/robust/robust_study.py runs/mix-check --exe build/sdf_robust_bench --smoke
python scripts/robust/robust_study.py runs/mix-risk --exe build/sdf_robust_bench
python -O scripts/robust/robust_study.py runs/mix-risk --verify-only
```

The [driver](../scripts/robust/robust_study.py) saves raw evidence, a sibling
`-source` snapshot and `-verified` tables for candidates, selected cases, costs and
means plus decision checks. Candidate IDs are ten times the fitting near share.
The independent NumPy pass checked **108 fields and 13,010,760 predictions**,
including analytic labels, distinct points within each case, probe coordinates,
packed layouts, fitting scores, validation choices and query checksums. A second
pass reproduced the saved tables. It checks fitting optimality against the other
eight fields. Only the [small-tree test](../tests/test_robust.cpp) enumerates all
feasible prunings. The raw manifest SHA-256 was
`dc66de3ab58ce2a91f67c8391ab08a8b3d6c7f1419f8902d9a3399e0b32e87fb`.
