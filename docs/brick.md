# Why not just use a plain 8-bit grid?

**Under the same byte limit, brick leaves had lower near-surface error than a q8 grid given
the same least-squares fit in all 96 cases, by a median of 79%.** The cases are sixteen new
shapes at six limits from 4 to 128 KiB. All five targets of the [plan](brick-plan.md),
committed before any test shape was drawn, were met.

Against the plain q8 grid, which stores the distance at each vertex, the bricks had lower
volume and near-surface error in all 96 cases, with median ratios of 0.46 and 0.11. They
kept 99.2% of the points inside thin parts and the plain grid kept 37.2%. That measure
counts known points inside the thin parts whose decoded value is still negative. It does not
show that a part is whole: in 13 of the 48 thin cases the bricks kept every point and still
failed the mesh check. The bricks also beat the earlier Gauss q8 tree on both errors in all
96 cases.

**Fitting explains most of the volume gain.** Giving the grid the bricks' fit closes 89% of the
gap in mean volume error, from 0.00219 to 0.00126 against the bricks' 0.00115. That fitted
grid beat the bricks on volume error in 31 of 96 cases, and on the mean at 4 and 8 KiB. It
kept 72.8% of the points inside thin parts.

**The grid still wins on three things.**

- **Speed.** A scalar query took four to six times as long as on the plain grid, and three to
  four times as long as on the Gauss tree.
- **False hits.** The bricks had 886 false ray hits and the plain grid had 32. The grid's own
  failure is the opposite one: it missed 12,734 rays and the bricks missed 445.
- **Clean meshes of thick shapes.** The grid passed the mesh check on every thick shape.
  The bricks failed 8 of 48. They won overall, 27 failures to 44, because of the thin shapes.

So use a fitted q8 grid when query time comes first, or when a thick shape needs a clean mesh
more than the lowest error. Use bricks when thin parts have to survive a small budget.

A [later comparison](brick-continuous.md#all-shapes) with a cubic grid, over more shapes, is closer
at 4 to 16 KiB.

## What changed

The old leaf paid 20.57 bytes for one interpolation cell. A grid pays about 1.1, because
neighbouring cells share samples, so at 32 KiB the grid had 17 times as many cells.

A brick leaf is a small grid of its own: k³ cells sharing (k+1)³ samples, stored at two to
eight bits as residuals from a plane. An 8³ brick at four bits costs 371 bytes, or 0.72 per
cell. Children no longer carry a descriptor each. A branch stores eight one-byte kinds and
one offset, and the kinds give the sizes.

The solver chooses the splits, the brick sides and the bit depths together. It first prices
bytes to get a lower bound and a feasible field. It then runs an exact tree knapsack that
drops only states the bound rules out. The result is the lowest fitting loss of any
combination of the candidate cells and layouts, up to floating-point rounding. Tests compare
it with full enumeration and with an unpruned knapsack. The candidates themselves are
chosen by a heuristic, and the loss is squared error on fitting points, so the optimum is
over that search space only.

<!-- brick results -->
## Results

All 16 shapes at all 6 budgets, 96 cases. Errors are means over cases with equal weight. Rays count wrong answers out of 51,936 true hits and 279,840 true misses.

| Method | Volume error | Near error | Points inside thin parts kept | Missed rays | False rays | Bad meshes |
| :-- | --: | --: | --: | --: | --: | --: |
| Bricks | 0.00115 | 0.00129 | 99.16% | 445 | 886 | 27/96 |
| Plain q8 grid | 0.00219 | 0.01053 | 37.17% | 12,734 | 32 | 44/96 |
| Gauss q8 | 0.00463 | 0.00531 | 84.89% | 1,196 | 3,542 | 60/96 |
| Fitted q8 grid | 0.00126 | 0.00529 | 72.79% | 4,546 | 1,314 | 30/96 |
| Fitted grid, best bits | 0.00162 | 0.00478 | 76.47% | 3,141 | 1,684 | 30/96 |
| Gauss q8, same fit points | 0.00461 | 0.00530 | 84.92% | 1,221 | 3,540 | 59/96 |

### Targets

| Target | Against plain q8 grid | Against Gauss q8 |
| :-- | --: | --: |
| Lower volume error in ≥90%, median ratio ≤0.85 | 96/96, 0.46 · hit | 96/96, 0.24 · hit |
| Lower near error in ≥90%, median ratio ≤0.60 | 96/96, 0.11 · hit | 96/96, 0.23 · hit |
| No fewer points inside thin parts kept, in total and at 4–8 KiB | 99.16% vs 37.17%; 97.47% vs 6.34% · hit | 99.16% vs 84.89%; 97.47% vs 62.66% · hit |
| No more wrong rays | 1,331 vs 12,766 · hit | 1,331 vs 4,738 · hit |
| No more bad meshes | 27 vs 44 · hit | 27 vs 60 · hit |

### Case by case

Wins/ties/losses for the bricks, then the median paired error ratio and the worst one. Below 1 favours the bricks.

| Against | Shapes | Volume | Median | Worst | Near | Median | Worst |
| :-- | :-- | --: | --: | --: | --: | --: | --: |
| Plain q8 grid | thin | 48/0/0 | 0.62 | 0.84 | 48/0/0 | 0.10 | 0.22 |
| Plain q8 grid | thick | 48/0/0 | 0.32 | 0.58 | 48/0/0 | 0.13 | 0.24 |
| Gauss q8 | thin | 48/0/0 | 0.25 | 0.35 | 48/0/0 | 0.24 | 0.34 |
| Gauss q8 | thick | 48/0/0 | 0.21 | 0.30 | 48/0/0 | 0.22 | 0.40 |
| Fitted q8 grid | thin | 25/0/23 | 0.97 | 1.82 | 48/0/0 | 0.22 | 0.45 |
| Fitted q8 grid | thick | 40/0/8 | 0.54 | 1.12 | 48/0/0 | 0.21 | 0.66 |
| Fitted grid, best bits | thin | 38/0/10 | 0.67 | 1.37 | 48/0/0 | 0.22 | 0.51 |
| Fitted grid, best bits | thick | 47/0/1 | 0.54 | 1.08 | 48/0/0 | 0.21 | 0.66 |
| Gauss q8, same fit points | thin | 48/0/0 | 0.26 | 0.35 | 48/0/0 | 0.24 | 0.37 |
| Gauss q8, same fit points | thick | 48/0/0 | 0.21 | 0.30 | 48/0/0 | 0.23 | 0.42 |

The same count for surfaces, where ties are common.

| Against | Shapes | Missed rays | False rays | Bad meshes |
| :-- | :-- | --: | --: | --: |
| Plain q8 grid | thin | 48/0/0 | 0/4/44 | 26/21/1 |
| Plain q8 grid | thick | 44/4/0 | 2/21/25 | 0/40/8 |
| Gauss q8 | thin | 32/11/5 | 47/1/0 | 23/25/0 |
| Gauss q8 | thick | 20/24/4 | 46/2/0 | 12/34/2 |
| Fitted q8 grid | thin | 45/2/1 | 34/0/14 | 15/29/4 |
| Fitted q8 grid | thick | 29/17/2 | 19/17/12 | 0/40/8 |
| Fitted grid, best bits | thin | 44/3/1 | 41/0/7 | 15/29/4 |
| Fitted grid, best bits | thick | 29/17/2 | 18/18/12 | 0/40/8 |

### By budget

| KiB | Method | Volume error | Near error | Points inside thin parts kept | Missed | False | Bad meshes |
| --: | :-- | --: | --: | --: | --: | --: | --: |
| 4 | Bricks | 0.00278 | 0.00347 | 95.19% | 329 | 284 | 10 |
| 4 | Plain q8 grid | 0.00492 | 0.02401 | 4.28% | 3462 | 20 | 8 |
| 4 | Gauss q8 | 0.00997 | 0.01355 | 54.08% | 596 | 1227 | 14 |
| 4 | Fitted q8 grid | 0.00223 | 0.01198 | 31.49% | 1556 | 400 | 8 |
| 8 | Bricks | 0.00171 | 0.00197 | 99.76% | 25 | 251 | 5 |
| 8 | Plain q8 grid | 0.00286 | 0.01498 | 8.41% | 2980 | 2 | 8 |
| 8 | Gauss q8 | 0.00761 | 0.00818 | 71.23% | 305 | 880 | 13 |
| 8 | Fitted q8 grid | 0.00147 | 0.00730 | 48.59% | 956 | 310 | 8 |
| 16 | Bricks | 0.00106 | 0.00108 | 100.00% | 26 | 179 | 3 |
| 16 | Plain q8 grid | 0.00194 | 0.01022 | 15.84% | 3236 | 0 | 8 |
| 16 | Gauss q8 | 0.00424 | 0.00510 | 86.01% | 178 | 569 | 10 |
| 16 | Fitted q8 grid | 0.00117 | 0.00495 | 68.66% | 1574 | 58 | 8 |
| 32 | Bricks | 0.00066 | 0.00063 | 100.00% | 26 | 89 | 1 |
| 32 | Plain q8 grid | 0.00143 | 0.00688 | 32.07% | 1716 | 2 | 8 |
| 32 | Gauss q8 | 0.00284 | 0.00259 | 98.01% | 65 | 388 | 10 |
| 32 | Fitted q8 grid | 0.00099 | 0.00348 | 88.14% | 244 | 246 | 6 |
| 64 | Bricks | 0.00042 | 0.00037 | 100.00% | 23 | 53 | 5 |
| 64 | Plain q8 grid | 0.00108 | 0.00425 | 67.83% | 828 | 4 | 7 |
| 64 | Gauss q8 | 0.00200 | 0.00153 | 100.00% | 34 | 279 | 6 |
| 64 | Fitted q8 grid | 0.00088 | 0.00232 | 99.85% | 122 | 184 | 0 |
| 128 | Bricks | 0.00028 | 0.00021 | 100.00% | 16 | 30 | 3 |
| 128 | Plain q8 grid | 0.00094 | 0.00287 | 94.61% | 512 | 4 | 5 |
| 128 | Gauss q8 | 0.00114 | 0.00088 | 100.00% | 18 | 199 | 7 |
| 128 | Fitted q8 grid | 0.00084 | 0.00168 | 100.00% | 94 | 116 | 0 |

### Every shape and budget

Each entry is bricks / plain q8 grid / Gauss q8. Errors are multiplied by 1,000. Wrong rays add misses and false hits.

| Shape | KiB | Volume error | Near error | Points inside thin parts kept | Wrong rays | Bad mesh |
| :-- | --: | --: | --: | --: | --: | --: |
| hoop | 4 | 3.03 / 4.52 / 11.16 | 2.75 / 46.02 / 14.96 | 100.0% / 0.0% / 52.0% | 26 / 124 / 91 | no / yes / yes |
| hoop | 8 | 1.44 / 2.55 / 8.97 | 1.49 / 30.57 / 8.24 | 100.0% / 0.0% / 85.2% | 13 / 124 / 43 | no / yes / yes |
| hoop | 16 | 0.94 / 1.74 / 4.31 | 0.85 / 21.37 / 4.43 | 100.0% / 2.7% / 100.0% | 8 / 124 / 31 | no / yes / yes |
| hoop | 32 | 0.55 / 1.29 / 2.88 | 0.45 / 13.92 / 2.12 | 100.0% / 16.0% / 100.0% | 2 / 108 / 19 | no / yes / yes |
| hoop | 64 | 0.33 / 1.03 / 1.95 | 0.26 / 8.56 / 1.32 | 100.0% / 44.5% / 100.0% | 4 / 68 / 6 | no / yes / no |
| hoop | 128 | 0.21 / 0.91 / 0.96 | 0.16 / 5.50 / 0.83 | 100.0% / 94.9% / 100.0% | 2 / 54 / 6 | no / yes / no |
| coil | 4 | 4.51 / 6.46 / 12.72 | 6.13 / 40.34 / 25.80 | 99.2% / 5.1% / 39.8% | 72 / 424 / 311 | yes / yes / yes |
| coil | 8 | 2.88 / 3.95 / 10.13 | 3.86 / 26.51 / 15.11 | 100.0% / 7.8% / 73.8% | 48 / 388 / 187 | yes / yes / yes |
| coil | 16 | 2.00 / 2.71 / 6.27 | 1.98 / 17.59 / 10.72 | 100.0% / 17.6% / 86.3% | 34 / 436 / 114 | yes / yes / yes |
| coil | 32 | 1.20 / 1.88 / 4.34 | 1.17 / 11.56 / 5.71 | 100.0% / 46.5% / 100.0% | 18 / 230 / 70 | no / yes / yes |
| coil | 64 | 0.81 / 1.30 / 3.31 | 0.73 / 6.93 / 3.01 | 100.0% / 94.1% / 100.0% | 9 / 84 / 47 | no / yes / yes |
| coil | 128 | 0.54 / 1.01 / 2.15 | 0.40 / 4.42 / 1.92 | 100.0% / 100.0% / 100.0% | 6 / 56 / 35 | no / no / yes |
| sheet | 4 | 2.58 / 3.88 / 8.46 | 3.99 / 30.46 / 14.07 | 100.0% / 12.1% / 80.5% | 31 / 462 / 65 | yes / yes / yes |
| sheet | 8 | 1.47 / 2.34 / 5.89 | 2.31 / 18.58 / 9.44 | 100.0% / 23.8% / 69.9% | 12 / 338 / 77 | no / yes / yes |
| sheet | 16 | 0.89 / 1.60 / 3.91 | 1.20 / 12.37 / 4.76 | 100.0% / 32.4% / 98.0% | 14 / 362 / 28 | yes / yes / yes |
| sheet | 32 | 0.61 / 1.28 / 2.27 | 0.68 / 8.01 / 2.43 | 100.0% / 50.8% / 100.0% | 10 / 204 / 19 | no / yes / yes |
| sheet | 64 | 0.33 / 0.94 / 1.77 | 0.34 / 4.69 / 1.18 | 100.0% / 91.8% / 100.0% | 8 / 52 / 15 | yes / yes / yes |
| sheet | 128 | 0.22 / 0.90 / 0.82 | 0.21 / 3.05 / 0.61 | 100.0% / 100.0% / 100.0% | 4 / 32 / 13 | yes / no / yes |
| bubble | 4 | 2.93 / 5.33 / 9.59 | 6.56 / 30.29 / 20.32 | 82.4% / 3.9% / 50.0% | 117 / 804 / 158 | yes / yes / yes |
| bubble | 8 | 2.10 / 2.99 / 7.87 | 4.15 / 18.93 / 13.30 | 98.0% / 10.5% / 64.8% | 8 / 638 / 70 | yes / yes / yes |
| bubble | 16 | 1.20 / 1.94 / 4.97 | 2.41 / 13.19 / 9.15 | 100.0% / 18.8% / 64.5% | 10 / 776 / 47 | no / yes / yes |
| bubble | 32 | 0.74 / 1.36 / 2.61 | 1.48 / 8.92 / 5.88 | 100.0% / 34.0% / 85.5% | 4 / 218 / 22 | no / yes / yes |
| bubble | 64 | 0.55 / 1.01 / 2.14 | 0.95 / 5.47 / 2.78 | 100.0% / 71.5% / 100.0% | 2 / 92 / 7 | no / yes / no |
| bubble | 128 | 0.30 / 0.83 / 1.74 | 0.55 / 3.60 / 1.76 | 100.0% / 100.0% / 100.0% | 4 / 16 / 4 | no / yes / no |
| frame | 4 | 5.01 / 6.97 / 15.28 | 7.01 / 45.98 / 24.98 | 88.6% / 0.4% / 43.9% | 117 / 320 / 339 | yes / yes / yes |
| frame | 8 | 3.31 / 3.96 / 12.76 | 3.82 / 28.70 / 15.69 | 100.0% / 4.9% / 58.0% | 67 / 298 / 226 | yes / yes / yes |
| frame | 16 | 1.94 / 2.64 / 7.80 | 2.04 / 20.75 / 10.48 | 100.0% / 6.4% / 77.3% | 49 / 326 / 158 | no / yes / yes |
| frame | 32 | 1.29 / 1.79 / 4.70 | 1.24 / 14.18 / 5.24 | 100.0% / 15.9% / 100.0% | 27 / 264 / 109 | no / yes / yes |
| frame | 64 | 0.75 / 1.21 / 3.55 | 0.68 / 8.71 / 3.17 | 100.0% / 41.3% / 100.0% | 8 / 200 / 68 | no / yes / yes |
| frame | 128 | 0.54 / 0.93 / 2.06 | 0.40 / 5.57 / 1.89 | 100.0% / 81.4% / 100.0% | 10 / 116 / 45 | no / yes / yes |
| thin_knot | 4 | 4.80 / 7.47 / 14.14 | 5.64 / 41.27 / 24.42 | 100.0% / 2.7% / 53.9% | 77 / 394 / 251 | yes / yes / yes |
| thin_knot | 8 | 3.09 / 4.34 / 12.24 | 3.27 / 24.88 / 13.90 | 100.0% / 12.1% / 77.7% | 37 / 358 / 185 | yes / yes / yes |
| thin_knot | 16 | 1.95 / 2.95 / 7.31 | 1.68 / 16.50 / 9.74 | 100.0% / 22.7% / 89.8% | 35 / 402 / 146 | no / yes / yes |
| thin_knot | 32 | 1.20 / 2.08 / 4.53 | 0.99 / 10.87 / 4.19 | 100.0% / 59.0% / 100.0% | 21 / 174 / 80 | no / yes / yes |
| thin_knot | 64 | 0.80 / 1.44 / 3.33 | 0.63 / 6.32 / 2.63 | 100.0% / 100.0% / 100.0% | 22 / 66 / 63 | no / no / yes |
| thin_knot | 128 | 0.56 / 1.14 / 1.94 | 0.33 / 3.97 / 1.73 | 100.0% / 100.0% / 100.0% | 8 / 46 / 54 | no / no / yes |
| pipe | 4 | 3.33 / 4.83 / 10.61 | 5.71 / 29.78 / 16.98 | 93.4% / 9.4% / 66.0% | 32 / 418 / 90 | yes / yes / yes |
| pipe | 8 | 2.07 / 2.76 / 8.76 | 3.42 / 20.41 / 11.14 | 100.0% / 6.2% / 64.5% | 17 / 454 / 46 | yes / yes / yes |
| pipe | 16 | 1.22 / 1.84 / 5.09 | 1.94 / 13.82 / 8.75 | 100.0% / 21.1% / 72.3% | 7 / 450 / 38 | no / yes / yes |
| pipe | 32 | 0.81 / 1.31 / 3.17 | 1.24 / 9.29 / 4.12 | 100.0% / 27.3% / 98.4% | 4 / 250 / 18 | yes / yes / yes |
| pipe | 64 | 0.50 / 0.98 / 2.38 | 0.68 / 5.64 / 2.49 | 100.0% / 66.4% / 100.0% | 4 / 76 / 12 | yes / yes / yes |
| pipe | 128 | 0.30 / 0.81 / 1.54 | 0.41 / 3.70 / 1.24 | 100.0% / 99.2% / 100.0% | 0 / 30 / 9 | yes / yes / yes |
| chain | 4 | 3.79 / 5.43 / 11.17 | 3.73 / 46.21 / 18.57 | 98.1% / 0.8% / 46.9% | 33 / 122 / 103 | yes / yes / yes |
| chain | 8 | 2.06 / 3.25 / 9.50 | 2.02 / 30.22 / 9.99 | 100.0% / 1.9% / 76.4% | 18 / 120 / 66 | no / yes / yes |
| chain | 16 | 1.34 / 2.16 / 5.43 | 1.22 / 20.90 / 5.65 | 100.0% / 5.4% / 100.0% | 10 / 122 / 42 | no / yes / yes |
| chain | 32 | 0.84 / 1.54 / 3.51 | 0.66 / 14.64 / 2.98 | 100.0% / 7.8% / 100.0% | 4 / 96 / 23 | no / yes / yes |
| chain | 64 | 0.51 / 1.14 / 2.55 | 0.38 / 8.92 / 1.72 | 100.0% / 34.1% / 100.0% | 2 / 68 / 14 | no / yes / no |
| chain | 128 | 0.37 / 0.96 / 1.30 | 0.22 / 5.84 / 1.13 | 100.0% / 81.8% / 100.0% | 2 / 54 / 10 | no / yes / no |
| ball | 4 | 1.10 / 4.03 / 7.56 | 1.16 / 5.99 / 5.62 | — | 4 / 16 / 48 | no / no / no |
| ball | 8 | 0.72 / 2.34 / 4.31 | 0.61 / 3.30 / 4.46 | — | 0 / 12 / 22 | no / no / no |
| ball | 16 | 0.46 / 1.58 / 2.56 | 0.33 / 2.12 / 2.13 | — | 0 / 6 / 16 | no / no / no |
| ball | 32 | 0.28 / 1.20 / 1.87 | 0.20 / 1.47 / 1.08 | — | 0 / 4 / 2 | no / no / no |
| ball | 64 | 0.17 / 1.00 / 1.09 | 0.12 / 1.08 / 1.07 | — | 2 / 2 / 2 | no / no / no |
| ball | 128 | 0.12 / 0.94 / 0.63 | 0.07 / 0.98 / 0.33 | — | 2 / 6 / 0 | no / no / no |
| block | 4 | 1.83 / 4.15 / 8.38 | 1.56 / 8.56 / 6.21 | — | 4 / 32 / 48 | no / no / yes |
| block | 8 | 1.10 / 2.46 / 5.51 | 0.79 / 4.70 / 3.75 | — | 4 / 18 / 40 | no / no / yes |
| block | 16 | 0.67 / 1.71 / 2.71 | 0.38 / 3.17 / 1.91 | — | 0 / 8 / 13 | no / no / yes |
| block | 32 | 0.38 / 1.29 / 2.19 | 0.22 / 2.22 / 0.81 | — | 0 / 6 / 7 | no / no / yes |
| block | 64 | 0.24 / 1.03 / 1.29 | 0.13 / 1.52 / 0.57 | — | 0 / 2 / 7 | no / no / no |
| block | 128 | 0.17 / 0.96 / 0.70 | 0.06 / 1.29 / 0.36 | — | 0 / 0 / 3 | no / no / no |
| star | 4 | 2.34 / 4.39 / 8.72 | 2.43 / 10.09 / 8.53 | — | 33 / 114 / 79 | yes / no / yes |
| star | 8 | 1.49 / 2.56 / 6.71 | 1.19 / 5.52 / 3.93 | — | 15 / 70 / 48 | no / no / yes |
| star | 16 | 0.91 / 1.74 / 3.08 | 0.67 / 3.82 / 2.38 | — | 9 / 66 / 22 | yes / no / yes |
| star | 32 | 0.54 / 1.36 / 2.42 | 0.36 / 2.75 / 0.90 | — | 15 / 50 / 25 | no / no / yes |
| star | 64 | 0.35 / 1.10 / 1.43 | 0.19 / 1.99 / 0.65 | — | 7 / 36 / 24 | yes / no / yes |
| star | 128 | 0.24 / 0.90 / 0.79 | 0.11 / 1.40 / 0.29 | — | 4 / 32 / 12 | no / no / yes |
| cone | 4 | 1.78 / 3.89 / 7.94 | 1.76 / 10.07 / 6.43 | — | 17 / 82 / 51 | no / no / yes |
| cone | 8 | 1.05 / 2.26 / 4.86 | 0.82 / 5.61 / 4.06 | — | 11 / 62 / 45 | no / no / yes |
| cone | 16 | 0.64 / 1.61 / 2.72 | 0.43 / 3.90 / 1.74 | — | 10 / 60 / 22 | no / no / no |
| cone | 32 | 0.38 / 1.21 / 1.95 | 0.25 / 2.58 / 0.94 | — | 4 / 42 / 13 | no / no / no |
| cone | 64 | 0.23 / 1.00 / 1.23 | 0.13 / 1.68 / 0.71 | — | 2 / 42 / 12 | no / no / no |
| cone | 128 | 0.14 / 0.96 / 0.66 | 0.09 / 1.37 / 0.32 | — | 2 / 30 / 6 | no / no / no |
| capsule | 4 | 1.33 / 3.97 / 7.69 | 1.06 / 9.64 / 6.34 | — | 0 / 8 / 17 | no / no / no |
| capsule | 8 | 0.79 / 2.27 / 5.42 | 0.56 / 5.41 / 3.57 | — | 2 / 4 / 13 | no / no / no |
| capsule | 16 | 0.50 / 1.56 / 2.45 | 0.33 / 3.26 / 1.88 | — | 2 / 2 / 2 | no / no / no |
| capsule | 32 | 0.29 / 1.21 / 2.03 | 0.19 / 2.17 / 1.09 | — | 0 / 2 / 2 | no / no / no |
| capsule | 64 | 0.18 / 1.02 / 1.32 | 0.12 / 1.52 / 0.60 | — | 0 / 0 / 2 | no / no / no |
| capsule | 128 | 0.13 / 0.94 / 0.63 | 0.07 / 1.17 / 0.42 | — | 0 / 0 / 2 | no / no / no |
| drum | 4 | 1.83 / 3.98 / 7.94 | 1.74 / 9.17 / 5.86 | — | 16 / 66 / 58 | yes / no / yes |
| drum | 8 | 1.13 / 2.26 / 5.17 | 0.83 / 4.85 / 3.49 | — | 11 / 46 / 28 | no / no / no |
| drum | 16 | 0.66 / 1.65 / 2.69 | 0.48 / 3.43 / 2.19 | — | 0 / 50 / 18 | no / no / no |
| drum | 32 | 0.40 / 1.28 / 1.98 | 0.26 / 2.55 / 0.94 | — | 0 / 34 / 12 | no / no / no |
| drum | 64 | 0.24 / 1.04 / 1.26 | 0.13 / 1.66 / 0.67 | — | 0 / 22 / 8 | yes / no / no |
| drum | 128 | 0.16 / 0.90 / 0.65 | 0.08 / 1.23 / 0.30 | — | 0 / 26 / 5 | no / no / no |
| tyre | 4 | 1.75 / 4.56 / 8.89 | 1.83 / 9.37 / 8.60 | — | 16 / 26 / 60 | no / no / yes |
| tyre | 8 | 1.05 / 2.55 / 6.62 | 0.99 / 5.10 / 6.21 | — | 2 / 10 / 46 | no / no / yes |
| tyre | 16 | 0.65 / 1.71 / 3.16 | 0.56 / 3.23 / 2.99 | — | 2 / 8 / 26 | no / no / no |
| tyre | 32 | 0.41 / 1.29 / 2.29 | 0.31 / 2.08 / 1.95 | — | 0 / 4 / 12 | no / no / no |
| tyre | 64 | 0.26 / 1.01 / 1.72 | 0.18 / 1.40 / 1.17 | — | 0 / 6 / 10 | no / no / no |
| tyre | 128 | 0.17 / 0.90 / 0.80 | 0.13 / 1.07 / 0.57 | — | 0 / 2 / 4 | no / no / no |
| ell | 4 | 2.57 / 4.83 / 9.19 | 2.54 / 10.85 / 9.14 | — | 18 / 70 / 54 | yes / no / yes |
| ell | 8 | 1.62 / 2.84 / 6.96 | 1.31 / 6.37 / 4.67 | — | 11 / 42 / 43 | no / no / yes |
| ell | 16 | 0.99 / 1.95 / 3.44 | 0.71 / 4.13 / 2.76 | — | 15 / 38 / 24 | no / no / no |
| ell | 32 | 0.63 / 1.44 / 2.64 | 0.40 / 2.86 / 1.09 | — | 6 / 32 / 20 | no / no / no |
| ell | 64 | 0.40 / 1.07 / 1.63 | 0.20 / 1.89 / 0.72 | — | 6 / 16 / 16 | yes / no / no |
| ell | 128 | 0.26 / 1.04 / 0.90 | 0.11 / 1.73 / 0.35 | — | 2 / 16 / 9 | yes / no / yes |

### Decode speed

Nanoseconds per scalar query, median over shapes. The ratio is the median over shapes of the paired median, with its range. Above 1 means the bricks are slower.

| KiB | Points | Against | Bricks | Rival | Ratio | Range |
| --: | :-- | :-- | --: | --: | --: | --: |
| 4 | volume | Plain q8 grid | 53 | 13 | 4.11 | 3.96–4.30 |
| 4 | volume | Gauss q8 | 52 | 14 | 3.63 | 3.16–3.95 |
| 4 | near | Plain q8 grid | 54 | 13 | 4.24 | 3.62–4.67 |
| 4 | near | Gauss q8 | 55 | 16 | 3.33 | 2.85–4.04 |
| 16 | volume | Plain q8 grid | 55 | 13 | 4.43 | 4.06–4.57 |
| 16 | volume | Gauss q8 | 55 | 16 | 3.46 | 2.83–3.77 |
| 16 | near | Plain q8 grid | 63 | 13 | 5.02 | 3.82–5.71 |
| 16 | near | Gauss q8 | 65 | 18 | 3.49 | 2.67–4.20 |
| 64 | volume | Plain q8 grid | 60 | 13 | 4.54 | 4.17–4.87 |
| 64 | volume | Gauss q8 | 60 | 20 | 3.07 | 2.66–3.45 |
| 64 | near | Plain q8 grid | 71 | 12 | 5.89 | 4.68–6.37 |
| 64 | near | Gauss q8 | 71 | 21 | 3.44 | 3.01–4.09 |
<!-- end results -->
## Limits

- The families were picked by hand. The thin ones are 0.035 to 0.09 across in a domain two
  units wide, thinner than most development shapes. The grid's 37% depends on that choice.
- The byte limit is the same, not the size. The grid is the largest cube of samples that fits
  and used 83 to 98% of the limit. The bricks used all of it.
- The grid was not unlucky in its position. Shifted by 19 fractions of a cell, it kept 36.8 to
  37.8% of the points inside thin parts. This is a separate check that is not in the repository.
- The star was made blunter after the plan and before the final run, as the plan records. A
  separate rerun with the original star, also not in the repository, still met every target.
  Both 96 of 96 results held, and the bricks failed 28 meshes instead of 27.
- Below depth four the brick sides on offer are 1, 2 and 4. The plan says "k up to 4", which
  wrongly suggests 3 as well.
- At 4 KiB the bricks kept 95.2% of the points inside thin parts. The worst was the bubble at 82.4%, then
  the frame at 88.6% and the pipe at 93.4%.
- Leaves are fitted separately, so the field can jump between them. The mesh and ray checks
  see some of those jumps. They do not certify a surface.
- Building is slow. Candidates took 7 to 62 seconds per shape with four shapes building at
  once, against under one second for the Gauss tree. Solving all six budgets took another
  three to seven.
- `BrickTree` leaves exact ties to the library's sort, so a different C++ library can give
  different bytes with the same loss.
- Timing used scalar queries on a shared laptop. The bricks have no batch or SIMD path.
  Payload sizes leave out the in-memory object for every method.
- One draw per family supports a description of these sixteen shapes, not a claim about all
  shapes. The six budgets of one shape are not independent.

[All cells](brick/cells.csv) · [Shape controls and build times](brick/controls.csv) ·
[Timing pairs](brick/timing.csv) · [Development rows](brick/development/cells.csv)

## Replay

Build with CMake in Release mode, then run

```sh
sdf_brick_bench final "$WORK/final"
cmp "$WORK/final/cells.csv" docs/brick/cells.csv
python scripts/brick/brick_report.py --check
```

The first command takes about three minutes on four threads. Cells repeat exactly with the
same compiler and flags. Times do not.
