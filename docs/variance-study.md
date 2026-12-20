# Choosing a field with fewer distance labels

**512 stratified queries beat 1,000 ordinary Monte Carlo queries** on all six
fixed menus. Averaged across cases, variance of the mean absolute error (MAE)
estimate fell **24.9%** and selection regret fell **21.1%**. Regret measures
the extra MAE of the chosen field over the lowest MAE in its menu, both scored
on a separate reference sample. The saving was 488 validation labels per decision.

The [predeclared](variance-protocol.md) primary comparison used **1,000 labels
for both methods**. A jittered grid cut variance **39.2%** and regret **11.2%**.
Variance fell in every case. Regret rose slightly on the .020 wall and .100 torus.
Reflected pairs raised variance **35.9%** with little change in regret.

## What improved as the budget grew?

MC draws independent uniform points. Grid draws one uniform point per equal cube.
Antithetic pairs each uniform draw with its reflection through the origin. All
estimate the same uniform-volume MAE on [-1,1]³, with weight 1/n per point.
Each number averages six cases equally. Variance averages sample variances over
the five fields. RMSE pools squared deviations from the reference before taking
the square root. Bias is the signed mean deviation and can hide cancellations.

| Labels | Method | Variance ×10⁹ | RMSE ×10⁶ | Bias ×10⁶ | Regret ×10⁶ |
|---:|---|---:|---:|---:|---:|
| 64 | MC | 487.03 | 699.8 | +9.1 | 52.61 |
| | Grid | 417.16 | 645.2 | −7.8 | 53.69 |
| | Antithetic | 649.30 | 808.8 | +1.4 | 51.09 |
| 216 | MC | 152.74 | 391.1 | −21.7 | 50.45 |
| | Grid | 115.86 | 341.5 | −9.5 | 49.52 |
| | Antithetic | 201.30 | 448.3 | −13.9 | 50.26 |
| 512 | MC | 64.22 | 253.2 | −1.3 | 44.27 |
| | Grid | 23.46 | 153.4 | −9.5 | 31.56 |
| | Antithetic | 83.96 | 289.3 | +5.9 | 44.41 |
| 1,000 | MC | 31.23 | 177.3 | −14.5 | 40.01 |
| | Grid | 18.98 | 138.6 | −10.9 | 35.53 |
| | Antithetic | 42.45 | 206.1 | −10.6 | 39.58 |

**A more precise MAE estimate can still give a worse ranking.** Grid regret
rose from 512 to 1,000 despite a fall in per-field variance. A [follow-up
calculation](../scripts/variance/variance_diagnostics.py) found that variance
of estimated MAE *differences* rose from 9.46 to 17.73 ×10⁻⁹, averaging all
ten field pairs per case. The 8³ grid aligns with depth-three octree cells and
the 10³ grid crosses their boundaries. Alignment could matter here. These
budgets cannot isolate its effect or identify an optimal sample size.

The same diagnostic found positive correlation between absolute errors at x
and −x in every field at 1,000 labels (range .186–.510, mean .355). For
independent pairs with equal marginal variance, the ratio to MC variance is
1 + correlation. Reflection reinforced the sampling noise.

## How uncertain are the differences?

Each contrast subtracts ordinary MC at 1,000 labels. Parentheses give one
standard error (SE) from 160 randomisations per case. Equal budgets share
random draws across methods. The 512 comparison uses independent streams.
The variance SE uses a delete-one trial jackknife, keeping fields together.
The last column estimates the separate effect of reference noise on regret
differences with selection frequencies held fixed. The common minimum cancels.

| Method | Variance change ×10⁹ (SE) | Regret change ×10⁶ (SE) | Reference SE ×10⁶ |
|---|---:|---:|---:|
| Grid 1,000 | −12.26 (1.14) | −4.48 (1.71) | 0.32 |
| Grid 512 | −7.78 (1.31) | −8.45 (1.67) | 0.40 |
| Antithetic 1,000 | +11.22 (1.38) | −0.43 (1.50) | 0.24 |

The independent 262,144-point uniform reference per case gave field MAE SEs
of 10.0–12.2 millionths of a scene unit. On the .100 sphere gap the closest
two fields differed by just 7.0 millionths (paired SE 12.0). The reference
winner could change, and taking a noisy minimum can inflate absolute regret.
RMSE includes reference noise. These SEs describe simulation uncertainty for
six frozen menus. They exclude variation from refitting or changing workloads.

## Cost and scope

The [benchmark](../src/apps/variance_benchmark.cpp) uses two sizes each of
translated walls, tori and sphere gaps. One depth-five tree per case took
299,592 corner calls including repeats. Five separate q8 fits used another
25,000 uniform labels in total. Each field occupied 32,628 bytes. There was
no pilot. Each decision used n new labels shared by five fields, hence 5n
packed queries. The experiment paid for overlapping MC and antithetic points
in both methods. All validation trials together used 860,160 labels per case,
separate from fitting and reference scoring.

Including construction and fitting, replacing 1,000 MC labels with 512 grid
labels saves just **0.15%** of calls for one decision. Caching repeated corner
distances is worth testing separately. Labels count oracle calls. These analytic
scenes establish no wall-time saving or result for meshes or near-surface queries.

## Reproduce

Use fresh paths, a 64-bit little-endian Release build, Boost headers and the
Python dependencies in [requirements-analysis.txt](../requirements-analysis.txt).
The first Python command is a smoke test. The last draws the two convergence curves.

```sh
cmake -S . -B build -DSDF_WITH_CGAL=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --target sdf_variance_bench --parallel 2
python scripts/variance/variance_study.py runs/variance-smoke --exe build/sdf_variance_bench --smoke
python scripts/variance/variance_study.py runs/variance --exe build/sdf_variance_bench
python -O scripts/variance/variance_study.py runs/variance --verify-only
python scripts/variance/variance_diagnostics.py runs/variance
python scripts/variance/variance_plot.py runs/variance-verified runs/variance.png
```

The [driver](../scripts/variance/variance_study.py) records raw evidence,
a sibling source snapshot and verified candidate, case, summary and cost tables.
The NumPy replay checked packed layouts, fitting sums against the menu, point
reuse and transforms, analytic labels, **33,669,120 validation and reference
predictions**, and all 11,520 validation choices. It does not re-solve the tree
knapsack. A second pass reproduced the tables. The GCC Release raw manifest
SHA-256 was `48d12e8444272d44c4db13607fdad405ec41d684afce3d2375c9ddc50e904777`.
