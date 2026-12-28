# Bricks without steps between leaves

**Near the surface, the bricks had a lower error than the strongest 8-bit grid tested in 238 of 252
cases, by a median of 61%.** The cases are all 42 shapes this project has for the method, at six
limits from 4 to 128 KiB. The grid has the same limit, is fitted to the same points as the bricks
and is read with cubic interpolation. In the worst case, the orbits at 4 KiB, the bricks had twice
its error.

The bricks won all 120 cases on the twenty shapes of the final test, 94 of 96 on the sixteen of
version one's test, and only 24 of 36 on the six development shapes. All 14 losses are at 32 KiB or
less, and most are on shapes that fill much of the box. [When to use which](#when-to-use-which)

The rest of this summary is about the twenty shapes of the final test. Against the same grid the
error fell there by a median of 66%, and by only 3.5% in the closest case, the colander at 4 KiB.

Loose pieces and bad meshes say less, because they depend on how the grid is read and on where the
mesh points fall. The bricks left 23 loose pieces and 17 bad meshes. The four fitted grids left 47
to 235 and 12 to 34. The two cubic ones had fewer bad meshes than the bricks at this resolution, but
not at a [coarser or a finer one](#after-the-final-test).

The grid chosen in the [plan](brick-continuous-plan.md) was the fitted one with trilinear reading.
Against that one all four targets were met. The other three [came later](#after-the-final-test), at
a reviewer's request.

Compared with [version one](brick.md) near error rose by a median of 3%, loose pieces fell from 62
to 23 and bad meshes from 52 to 17. That comes from the blended reading alone. The format is the
same and no payload is larger, but a query takes longer.

![Gear, cube and orbits at 32 KiB](brick-continuous/development-32KiB.png)

These three are development shapes, shown because version one looked torn on them.

## What it loses

- **Query time.** A single query near the surface took 3.5 to 3.9 times as long as in version one,
  and 16 to 23 times as long as on a trilinear grid. For uniform points it was 2.5 and 10 to 11
  times. The [cubic grid](#after-the-final-test) is slower too, which narrows the gap to 4.5 to 6.6
  times.
- **Meshes at 64 and 128 KiB.** The fitted grid failed 1 of 40 there and the continuous bricks 11.
  From 4 to 32 KiB it was the other way round, 33 of 80 against 6. The small limits give the same
  picture at other mesh resolutions, but the large ones do not. At 64 and 128 KiB the bricks failed
  1 against 1 on a 97³ grid and 0 against 2 on a 161³ grid. So neither is shown to be better there.
- **Volume error.** The fitted grid was better in 45 of 120 cases, and on the mean at 4 and 8 KiB.
- **Missed rays.** 753, up from 681 in version one. The fitted grid missed 4,378. False rays
  fell from 1,162 to 858. The plain grid had only 42.
- **Accuracy against version one.** Near error rose in 99 of 120 cases, by 19% at worst, on the
  cup at 128 KiB.
- **Looks.** Steps are gone, but sharp edges are still uneven. On the gear at 32 KiB the fitted grid
  has the smoother surface and the clean mesh, at 2.2 times the near-surface error.

- **Small limits on shapes that fill the box.** The refitted cubic grid had the lower near error in
  12 of 36 development cases and 2 of 96 from version one's test. [Why](#why-the-grid-sometimes-wins)

### When to use which

- **Bricks** had the lower near error for most of the 42 shapes at every limit tested: 35 at 4 KiB,
  38 at 8, 40 at 16, 41 at 32, and all of them from 64 KiB. Use them when that error matters most
  and for thin or perforated parts.
- **The refitted cubic grid** is worth trying at 4 and 8 KiB when the shape fills much of the box.
  On the six development shapes it won 5 and 4 times there. At 16 KiB the bricks won 4 of the 6.
  It is also 4.5 to 6.6 times as fast to read near the surface.
- **A trilinear grid** is the choice when queries must be as fast as possible.

At 4 to 32 KiB, build both if you can and compare them on the points they were fitted to. Nothing
below 4 KiB was tested.

## What was wrong and what changed

Version one fits each leaf alone. Near its own faces a leaf overshoots, and its neighbour
disagrees with it, so the surface steps or breaks off a sliver there. At 32 KiB every small loose
piece on the gear and the cube touched a leaf face. Without quantization the gear had 18 pieces
instead of 16, so more bits would not have helped.

`BrickField::query_blended` averages the leaves around a point. A leaf's weight is one inside, a
half on its faces, and zero a quarter of its own cell beyond them. The weights are continuous, so
the field is too. This needs no extra payload bytes, and `query()` still reads the same format as
version one.

The builder also has a new option, `ordered_ties`. Version one's `BrickTree` left exact ties to the
library's sort. In a rebuild with another C++ library, the ring and the gear got different bytes in
5 of 12 cases. With the option on, `BrickTree` gave the same bytes in all 12. `BrickSolver` gave the
same bytes in all 132 development cases, given the same fitting points. The points themselves
come from the library's normal distribution and shuffle, so they do differ. In cells without
fitting points the tie now goes to the plane.

So the two versions do not always store the same bytes. In the final test 61 of 120 payloads differ.
The ties are not what improved the meshes. Reading version one's own payloads with blending gave the
same loose pieces, the same bad meshes and the same points inside thin parts [in every
case](#after-the-final-test). The improvement comes from the continuous reading.

## What is left

The 23 loose pieces are of two kinds. At 4 KiB there are too few samples for the thinnest
shapes, and parts come apart. That is 19 of them, 15 on the twin helix, which also drops one at
8 KiB. The other three are single mesh points at a sample point of a leaf, where the fit
overshoots a sharp edge by 0.002 to 0.015. Blending between leaves does not address that. It is
a likely reason for the bad meshes at 64 and 128 KiB too. Most of those are one tunnel off, but
the tunnels were not traced. On a 161³ grid none of the eleven were left.

The three new shapes it does worst on, by the rule in the plan, at 4 and at 32 KiB:

![Twin helix, burr and flute at 4 KiB](brick-continuous/worst-4KiB.png)

![Twin helix, burr and flute at 32 KiB](brick-continuous/worst-32KiB.png)

<!-- continuous results -->
## Results

All 20 shapes at all 6 limits, 120 cases. Errors are means over cases with equal weight.

| Method | Volume error | Near error | Points inside thin parts kept | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| Continuous bricks | 0.00130 | 0.00151 | 99.63% | 23 | 17/120 | 753 | 858 |
| Bricks, version one | 0.00129 | 0.00149 | 99.56% | 62 | 52/120 | 681 | 1,162 |
| Fitted q8 grid | 0.00138 | 0.00545 | 83.68% | 235 | 34/120 | 4,378 | 1,321 |
| Plain q8 grid | 0.00233 | 0.00983 | 54.17% | 729 | 48/120 | 15,232 | 42 |

### Targets

| Target | Result | |
| :-- | --: | :-- |
| No more loose pieces than the fitted grid | 23 vs 235 | hit |
| No more bad meshes than the fitted grid | 17 vs 34 | hit |
| Lower near error than the fitted grid in at least 90% of cases | 120 of 120 | hit |
| Median near error at most 10% above version one | +3.0% | hit |

### Sharp shapes

| Method | Volume error | Near error | Points inside thin parts kept | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| Continuous bricks | 0.00127 | 0.00157 | 99.99% | 4 | 13/78 | 602 | 406 |
| Bricks, version one | 0.00125 | 0.00153 | 99.98% | 37 | 43/78 | 521 | 643 |
| Fitted q8 grid | 0.00135 | 0.00549 | 87.30% | 45 | 19/78 | 2,822 | 606 |
| Plain q8 grid | 0.00224 | 0.00895 | 62.87% | 310 | 29/78 | 10,122 | 28 |

### Smooth shapes

| Method | Volume error | Near error | Points inside thin parts kept | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| Continuous bricks | 0.00137 | 0.00141 | 99.09% | 19 | 4/42 | 151 | 452 |
| Bricks, version one | 0.00136 | 0.00139 | 98.94% | 25 | 9/42 | 160 | 519 |
| Fitted q8 grid | 0.00144 | 0.00536 | 78.24% | 190 | 15/42 | 1,556 | 715 |
| Plain q8 grid | 0.00249 | 0.01146 | 41.11% | 419 | 19/42 | 5,110 | 14 |

### Case by case

Wins/ties/losses for the continuous bricks. For errors, also the median paired ratio and the worst one. Below 1 favours them.

| Against | Shapes | Volume | Median | Worst | Near | Median | Worst | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| Bricks, version one | sharp | 15/0/63 | 1.01 | 1.05 | 14/0/64 | 1.03 | 1.19 | 27/50/1 | 31/46/1 | 7/39/32 | 64/8/6 |
| Bricks, version one | smooth | 12/0/30 | 1.01 | 1.05 | 7/0/35 | 1.03 | 1.19 | 6/36/0 | 6/35/1 | 9/29/4 | 14/24/4 |
| Fitted q8 grid | sharp | 50/0/28 | 0.85 | 1.58 | 78/0/0 | 0.23 | 0.49 | 12/64/2 | 16/52/10 | 72/6/0 | 36/17/25 |
| Fitted q8 grid | smooth | 25/0/17 | 0.86 | 1.45 | 42/0/0 | 0.24 | 0.42 | 14/28/0 | 12/29/1 | 24/13/5 | 30/4/8 |
| Plain q8 grid | sharp | 78/0/0 | 0.54 | 0.76 | 78/0/0 | 0.15 | 0.30 | 26/50/2 | 24/46/8 | 77/1/0 | 0/12/66 |
| Plain q8 grid | smooth | 42/0/0 | 0.49 | 0.75 | 42/0/0 | 0.12 | 0.23 | 18/23/1 | 15/27/0 | 37/5/0 | 2/8/32 |

### Steps at leaf faces

Where the surface passes within 0.02 of a leaf face. The jump is the difference between the two sides. The step is the error in how the field changes over 0.004 across the face. Medians over cases of each case's median and 95th percentile, then the largest anywhere.

| Method | Jump | 95th | Largest | Step | 95th | Largest |
| :-- | --: | --: | --: | --: | --: | --: |
| Continuous bricks | 0.00000 | 0.00000 | 0.00000 | 0.00015 | 0.00104 | 0.00758 |
| Bricks, version one | 0.00107 | 0.00592 | 0.08505 | 0.00095 | 0.00483 | 0.08086 |

### By limit

| KiB | Method | Volume error | Near error | Points inside thin parts kept | Loose pieces | Bad meshes | Missed rays | False rays |
| --: | :-- | --: | --: | --: | --: | --: | --: | --: |
| 4 | Continuous bricks | 0.00309 | 0.00393 | 97.97% | 19 | 4/20 | 353 | 218 |
| 4 | Bricks, version one | 0.00305 | 0.00390 | 97.58% | 29 | 14/20 | 327 | 263 |
| 4 | Fitted q8 grid | 0.00252 | 0.01218 | 48.40% | 73 | 12/20 | 1,684 | 472 |
| 4 | Plain q8 grid | 0.00519 | 0.02326 | 8.95% | 131 | 12/20 | 5,012 | 14 |
| 8 | Continuous bricks | 0.00193 | 0.00230 | 99.80% | 2 | 2/20 | 142 | 230 |
| 8 | Bricks, version one | 0.00191 | 0.00226 | 99.80% | 8 | 9/20 | 124 | 328 |
| 8 | Fitted q8 grid | 0.00166 | 0.00751 | 70.08% | 77 | 11/20 | 910 | 337 |
| 8 | Plain q8 grid | 0.00305 | 0.01403 | 21.64% | 171 | 11/20 | 3,562 | 10 |
| 16 | Continuous bricks | 0.00121 | 0.00132 | 100.00% | 0 | 0/20 | 88 | 176 |
| 16 | Bricks, version one | 0.00119 | 0.00128 | 100.00% | 6 | 6/20 | 73 | 238 |
| 16 | Fitted q8 grid | 0.00127 | 0.00519 | 87.07% | 52 | 7/20 | 1,064 | 74 |
| 16 | Plain q8 grid | 0.00208 | 0.00922 | 42.34% | 166 | 11/20 | 3,594 | 6 |
| 32 | Continuous bricks | 0.00077 | 0.00079 | 100.00% | 0 | 0/20 | 66 | 124 |
| 32 | Bricks, version one | 0.00076 | 0.00077 | 100.00% | 5 | 7/20 | 65 | 172 |
| 32 | Fitted q8 grid | 0.00106 | 0.00364 | 96.88% | 29 | 3/20 | 296 | 216 |
| 32 | Plain q8 grid | 0.00152 | 0.00612 | 65.43% | 95 | 9/20 | 1,484 | 4 |
| 64 | Continuous bricks | 0.00050 | 0.00046 | 100.00% | 1 | 7/20 | 62 | 68 |
| 64 | Bricks, version one | 0.00049 | 0.00044 | 100.00% | 6 | 8/20 | 58 | 97 |
| 64 | Fitted q8 grid | 0.00092 | 0.00242 | 99.65% | 4 | 1/20 | 220 | 156 |
| 64 | Plain q8 grid | 0.00115 | 0.00380 | 89.77% | 102 | 4/20 | 924 | 4 |
| 128 | Continuous bricks | 0.00033 | 0.00027 | 100.00% | 1 | 4/20 | 42 | 42 |
| 128 | Bricks, version one | 0.00033 | 0.00026 | 100.00% | 8 | 8/20 | 34 | 64 |
| 128 | Fitted q8 grid | 0.00086 | 0.00174 | 100.00% | 0 | 0/20 | 204 | 66 |
| 128 | Plain q8 grid | 0.00098 | 0.00256 | 96.88% | 64 | 1/20 | 656 | 4 |

### Every shape and limit

Each entry is continuous bricks / version one / fitted grid / plain grid. Errors are multiplied by 1,000. Wrong rays add misses and false hits. Percentages are rounded to whole numbers, so 255 of 256 points shows as 100%.

| Shape | KiB | Volume error | Near error | Points inside thin parts kept | Loose pieces | Wrong rays | Bad mesh |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| plate | 4 | 2.51 / 2.47 / 2.00 / 4.14 | 4.22 / 4.08 / 12.62 / 26.39 | 100% / 100% / 74% / 23% | 0 / 2 / 2 / 10 | 28 / 34 / 170 / 434 | no / yes / yes / yes |
| plate | 8 | 1.54 / 1.54 / 1.54 / 2.43 | 2.35 / 2.23 / 8.77 / 15.73 | 100% / 100% / 98% / 57% | 0 / 1 / 0 / 14 | 18 / 29 / 84 / 280 | no / yes / yes / yes |
| plate | 16 | 0.95 / 0.94 / 1.10 / 1.69 | 1.45 / 1.38 / 6.61 / 10.16 | 100% / 100% / 100% / 98% | 0 / 0 / 0 / 1 | 14 / 16 / 52 / 218 | no / no / no / yes |
| plate | 32 | 0.62 / 0.61 / 0.94 / 1.27 | 0.92 / 0.87 / 4.73 / 6.84 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 1 | 6 / 15 / 16 / 100 | no / yes / no / yes |
| plate | 64 | 0.38 / 0.38 / 0.97 / 1.13 | 0.51 / 0.49 / 3.23 / 4.27 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 2 / 5 / 22 / 50 | yes / yes / no / no |
| plate | 128 | 0.24 / 0.24 / 0.85 / 0.92 | 0.33 / 0.31 / 2.28 / 2.86 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 0 / 3 / 16 / 38 | no / no / no / no |
| colander | 4 | 3.21 / 3.07 / 2.51 / 5.44 | 5.49 / 4.99 / 11.13 / 20.34 | 100% / 100% / 84% / 28% | 0 / 0 / 3 / 28 | 14 / 12 / 46 / 484 | no / yes / yes / yes |
| colander | 8 | 2.26 / 2.15 / 1.60 / 3.07 | 3.14 / 2.93 / 7.34 / 11.16 | 100% / 100% / 100% / 58% | 0 / 1 / 0 / 7 | 6 / 7 / 28 / 194 | no / yes / yes / yes |
| colander | 16 | 1.23 / 1.22 / 1.21 / 2.04 | 1.78 / 1.73 / 5.18 / 6.56 | 100% / 100% / 100% / 98% | 0 / 0 / 0 / 1 | 4 / 2 / 2 / 122 | no / no / no / yes |
| colander | 32 | 0.78 / 0.74 / 0.96 / 1.42 | 0.88 / 0.88 / 3.45 / 3.66 | 100% / 100% / 100% / 100% | 0 / 1 / 0 / 0 | 2 / 2 / 14 / 8 | no / yes / no / no |
| colander | 64 | 0.52 / 0.50 / 0.81 / 1.03 | 0.57 / 0.54 / 2.22 / 2.04 | 100% / 100% / 100% / 100% | 0 / 1 / 0 / 0 | 2 / 3 / 6 / 6 | no / yes / no / no |
| colander | 128 | 0.31 / 0.30 / 0.73 / 0.84 | 0.32 / 0.30 / 1.50 / 1.28 | 100% / 100% / 100% / 100% | 0 / 2 / 0 / 0 | 2 / 0 / 2 / 0 | yes / yes / no / no |
| spur | 4 | 3.23 / 3.34 / 3.05 / 5.04 | 3.75 / 3.88 / 10.46 / 13.49 | — | 0 / 1 / 1 / 0 | 30 / 27 / 62 / 132 | no / yes / yes / no |
| spur | 8 | 1.89 / 1.96 / 1.91 / 3.14 | 2.34 / 2.36 / 6.40 / 8.70 | — | 0 / 1 / 0 / 0 | 22 / 18 / 22 / 82 | no / yes / no / no |
| spur | 16 | 1.31 / 1.34 / 1.46 / 2.28 | 1.23 / 1.25 / 4.43 / 6.34 | — | 0 / 0 / 0 / 0 | 12 / 14 / 38 / 100 | no / no / no / no |
| spur | 32 | 0.78 / 0.80 / 1.12 / 1.64 | 0.77 / 0.76 / 3.01 / 4.22 | — | 0 / 0 / 0 / 0 | 8 / 8 / 20 / 50 | no / no / no / no |
| spur | 64 | 0.55 / 0.56 / 0.93 / 1.21 | 0.44 / 0.43 / 2.06 / 2.74 | — | 0 / 1 / 0 / 0 | 8 / 10 / 12 / 30 | yes / yes / no / no |
| spur | 128 | 0.38 / 0.39 / 0.95 / 1.12 | 0.26 / 0.24 / 1.59 / 2.18 | — | 0 / 0 / 0 / 0 | 12 / 7 / 14 / 30 | yes / yes / no / no |
| bracket | 4 | 2.79 / 2.75 / 2.36 / 5.10 | 3.31 / 3.35 / 10.88 / 20.63 | — | 0 / 1 / 0 / 2 | 28 / 33 / 44 / 210 | no / yes / no / yes |
| bracket | 8 | 1.88 / 1.86 / 1.54 / 2.89 | 1.80 / 1.82 / 7.71 / 11.77 | — | 0 / 0 / 0 / 0 | 20 / 28 / 32 / 136 | no / yes / no / no |
| bracket | 16 | 1.16 / 1.13 / 1.23 / 2.03 | 1.06 / 1.05 / 5.33 / 6.92 | — | 0 / 1 / 0 / 0 | 18 / 25 / 22 / 90 | no / yes / no / no |
| bracket | 32 | 0.74 / 0.73 / 1.03 / 1.47 | 0.61 / 0.59 / 3.65 / 4.42 | — | 0 / 1 / 0 / 0 | 6 / 11 / 30 / 54 | no / yes / no / no |
| bracket | 64 | 0.47 / 0.46 / 0.96 / 1.16 | 0.32 / 0.31 / 2.31 / 2.93 | — | 0 / 2 / 0 / 0 | 14 / 11 / 26 / 52 | no / yes / no / no |
| bracket | 128 | 0.29 / 0.31 / 0.96 / 1.08 | 0.19 / 0.19 / 1.70 / 2.37 | — | 1 / 2 / 0 / 0 | 2 / 0 / 22 / 40 | yes / yes / no / no |
| grille | 4 | 2.57 / 2.50 / 1.78 / 3.99 | 4.60 / 4.68 / 12.64 / 26.28 | 100% / 100% / 34% / 5% | 0 / 1 / 1 / 14 | 46 / 44 / 234 / 442 | no / yes / yes / yes |
| grille | 8 | 1.61 / 1.60 / 1.38 / 2.36 | 2.76 / 2.76 / 9.75 / 17.24 | 100% / 100% / 46% / 11% | 0 / 0 / 5 / 34 | 32 / 41 / 130 / 376 | no / no / yes / yes |
| grille | 16 | 0.96 / 0.95 / 1.14 / 1.69 | 1.69 / 1.66 / 7.62 / 12.75 | 100% / 100% / 82% / 32% | 0 / 0 / 4 / 37 | 22 / 26 / 134 / 462 | no / no / yes / yes |
| grille | 32 | 0.71 / 0.70 / 1.00 / 1.35 | 1.17 / 1.13 / 5.52 / 8.74 | 100% / 100% / 100% / 73% | 0 / 0 / 0 / 6 | 22 / 24 / 44 / 136 | no / no / no / yes |
| grille | 64 | 0.48 / 0.48 / 0.90 / 1.06 | 0.71 / 0.68 / 3.74 / 5.70 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 12 / 14 / 38 / 80 | no / no / no / no |
| grille | 128 | 0.31 / 0.31 / 0.86 / 0.95 | 0.44 / 0.41 / 2.62 / 3.82 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 10 / 14 / 32 / 58 | no / no / no / no |
| stairs | 4 | 2.70 / 2.69 / 2.27 / 4.58 | 2.65 / 2.62 / 8.78 / 13.29 | — | 0 / 0 / 0 / 0 | 16 / 20 / 32 / 94 | no / yes / no / no |
| stairs | 8 | 1.60 / 1.59 / 1.51 / 2.77 | 1.50 / 1.42 / 5.38 / 7.79 | — | 0 / 0 / 0 / 0 | 14 / 19 / 28 / 72 | no / no / no / no |
| stairs | 16 | 1.00 / 0.99 / 1.17 / 1.91 | 0.86 / 0.81 / 3.66 / 5.49 | — | 0 / 0 / 0 / 0 | 12 / 14 / 28 / 68 | no / yes / no / no |
| stairs | 32 | 0.64 / 0.63 / 1.02 / 1.43 | 0.48 / 0.46 / 2.57 / 3.72 | — | 0 / 0 / 0 / 0 | 6 / 10 / 26 / 44 | no / no / no / no |
| stairs | 64 | 0.43 / 0.42 / 0.89 / 1.11 | 0.25 / 0.25 / 1.74 / 2.43 | — | 0 / 0 / 0 / 0 | 4 / 3 / 10 / 26 | yes / yes / no / no |
| stairs | 128 | 0.27 / 0.28 / 0.85 / 0.95 | 0.15 / 0.15 / 1.34 / 1.73 | — | 0 / 1 / 0 / 0 | 4 / 3 / 18 / 28 | no / yes / no / no |
| nut | 4 | 2.39 / 2.36 / 1.96 / 4.41 | 2.81 / 2.80 / 10.99 / 15.34 | — | 0 / 2 / 0 / 0 | 20 / 20 / 40 / 114 | no / yes / no / no |
| nut | 8 | 1.51 / 1.48 / 1.33 / 2.55 | 1.45 / 1.42 / 6.16 / 8.06 | — | 0 / 0 / 0 / 0 | 4 / 11 / 30 / 70 | no / no / no / no |
| nut | 16 | 0.91 / 0.88 / 1.06 / 1.73 | 0.80 / 0.75 / 4.07 / 5.23 | — | 0 / 0 / 0 / 0 | 4 / 7 / 30 / 58 | no / no / no / no |
| nut | 32 | 0.56 / 0.55 / 1.01 / 1.34 | 0.45 / 0.43 / 2.83 / 3.79 | — | 0 / 0 / 0 / 0 | 4 / 4 / 14 / 44 | no / no / no / no |
| nut | 64 | 0.33 / 0.33 / 0.97 / 1.12 | 0.23 / 0.23 / 1.93 / 2.51 | — | 0 / 0 / 0 / 0 | 4 / 5 / 10 / 38 | no / no / no / no |
| nut | 128 | 0.21 / 0.21 / 0.92 / 0.99 | 0.14 / 0.14 / 1.49 / 1.84 | — | 0 / 0 / 0 / 0 | 0 / 1 / 20 / 34 | no / no / no / no |
| lattice | 4 | 3.05 / 3.03 / 3.05 / 5.40 | 5.54 / 5.49 / 12.33 / 18.93 | — | 0 / 1 / 0 / 13 | 34 / 33 / 120 / 378 | no / yes / yes / yes |
| lattice | 8 | 1.92 / 1.94 / 2.02 / 3.32 | 3.55 / 3.54 / 7.99 / 11.67 | — | 0 / 1 / 0 / 5 | 42 / 42 / 56 / 184 | no / yes / yes / yes |
| lattice | 16 | 1.32 / 1.32 / 1.45 / 2.28 | 2.20 / 2.19 / 5.52 / 7.45 | — | 0 / 2 / 0 / 0 | 24 / 29 / 28 / 166 | no / yes / no / yes |
| lattice | 32 | 0.80 / 0.79 / 1.21 / 1.72 | 1.32 / 1.31 / 3.93 / 5.06 | — | 0 / 1 / 0 / 0 | 22 / 28 / 24 / 66 | no / yes / no / no |
| lattice | 64 | 0.52 / 0.52 / 0.96 / 1.24 | 0.86 / 0.83 / 2.57 / 3.18 | — | 0 / 0 / 0 / 0 | 8 / 20 / 26 / 52 | no / no / no / no |
| lattice | 128 | 0.38 / 0.38 / 0.90 / 1.04 | 0.54 / 0.52 / 1.82 / 2.22 | — | 0 / 0 / 0 / 0 | 8 / 12 / 18 / 26 | no / no / no / no |
| cross | 4 | 4.80 / 4.86 / 4.14 / 7.76 | 4.91 / 5.05 / 10.44 / 16.63 | — | 0 / 0 / 0 / 0 | 32 / 37 / 44 / 84 | no / no / no / no |
| cross | 8 | 3.07 / 3.07 / 2.47 / 4.55 | 2.97 / 2.98 / 6.88 / 10.12 | — | 0 / 1 / 0 / 0 | 16 / 19 / 28 / 58 | no / yes / no / no |
| cross | 16 | 2.11 / 2.09 / 1.74 / 3.05 | 1.58 / 1.56 / 4.51 / 6.70 | — | 0 / 1 / 0 / 0 | 12 / 10 / 22 / 50 | no / yes / no / no |
| cross | 32 | 1.34 / 1.33 / 1.31 / 2.09 | 0.94 / 0.92 / 3.18 / 4.45 | — | 0 / 1 / 0 / 0 | 6 / 18 / 20 / 36 | no / yes / no / no |
| cross | 64 | 0.91 / 0.89 / 1.03 / 1.45 | 0.56 / 0.54 / 2.11 / 2.93 | — | 0 / 1 / 0 / 0 | 12 / 16 / 12 / 26 | yes / yes / no / no |
| cross | 128 | 0.62 / 0.62 / 0.89 / 1.10 | 0.30 / 0.29 / 1.52 / 2.03 | — | 0 / 0 / 0 / 0 | 10 / 11 / 12 / 20 | no / yes / no / no |
| window | 4 | 3.13 / 3.05 / 2.06 / 4.50 | 3.92 / 3.98 / 13.89 / 36.54 | 100% / 100% / 54% / 4% | 0 / 2 / 7 / 6 | 36 / 38 / 138 / 256 | no / yes / yes / yes |
| window | 8 | 1.78 / 1.76 / 1.41 / 2.67 | 2.09 / 2.12 / 8.55 / 22.91 | 100% / 100% / 86% / 16% | 1 / 0 / 6 / 12 | 16 / 17 / 76 / 258 | yes / no / yes / yes |
| window | 16 | 1.11 / 1.09 / 1.20 / 1.85 | 1.35 / 1.32 / 6.15 / 14.60 | 100% / 100% / 100% / 46% | 0 / 0 / 0 / 15 | 14 / 15 / 68 / 260 | no / no / no / yes |
| window | 32 | 0.76 / 0.74 / 1.05 / 1.41 | 0.75 / 0.73 / 4.72 / 9.50 | 100% / 100% / 100% / 93% | 0 / 0 / 0 / 3 | 12 / 13 / 28 / 116 | no / no / no / yes |
| window | 64 | 0.44 / 0.43 / 0.94 / 1.11 | 0.43 / 0.41 / 3.46 / 5.81 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 12 / 14 / 26 / 68 | no / no / no / no |
| window | 128 | 0.31 / 0.31 / 0.91 / 1.00 | 0.27 / 0.25 / 2.49 / 3.87 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 10 / 11 / 26 / 62 | no / no / no / no |
| cup | 4 | 3.12 / 3.01 / 2.11 / 4.81 | 4.68 / 4.62 / 14.72 / 26.57 | 100% / 100% / 45% / 11% | 0 / 0 / 4 / 9 | 24 / 22 / 148 / 320 | yes / yes / yes / yes |
| cup | 8 | 1.89 / 1.84 / 1.39 / 2.77 | 2.65 / 2.53 / 9.83 / 16.99 | 100% / 100% / 64% / 17% | 0 / 0 / 2 / 10 | 10 / 11 / 40 / 270 | no / no / yes / yes |
| cup | 16 | 1.16 / 1.12 / 1.06 / 1.81 | 1.48 / 1.41 / 7.01 / 10.51 | 100% / 100% / 84% / 34% | 0 / 0 / 0 / 7 | 2 / 6 / 100 / 256 | no / no / yes / yes |
| cup | 32 | 0.77 / 0.74 / 0.90 / 1.32 | 0.95 / 0.87 / 5.15 / 7.04 | 100% / 100% / 98% / 56% | 0 / 0 / 0 / 5 | 8 / 7 / 16 / 114 | no / yes / yes / yes |
| cup | 64 | 0.44 / 0.43 / 0.77 / 0.97 | 0.54 / 0.47 / 3.32 / 4.06 | 100% / 100% / 100% / 99% | 1 / 1 / 0 / 0 | 4 / 6 / 8 / 38 | yes / yes / no / yes |
| cup | 128 | 0.28 / 0.27 / 0.73 / 0.82 | 0.31 / 0.26 / 2.31 / 2.56 | 100% / 100% / 100% / 100% | 0 / 2 / 0 / 0 | 4 / 4 / 6 / 36 | no / yes / no / no |
| wedge | 4 | 2.12 / 2.08 / 1.93 / 4.36 | 1.80 / 1.62 / 7.62 / 10.87 | — | 0 / 0 / 0 / 0 | 12 / 15 / 36 / 84 | no / no / no / no |
| wedge | 8 | 1.30 / 1.26 / 1.34 / 2.49 | 0.94 / 0.87 / 4.50 / 5.92 | — | 0 / 0 / 0 / 0 | 8 / 10 / 16 / 46 | no / no / no / no |
| wedge | 16 | 0.77 / 0.75 / 1.12 / 1.73 | 0.51 / 0.44 / 2.82 / 3.77 | — | 0 / 0 / 0 / 0 | 10 / 8 / 10 / 40 | no / no / no / no |
| wedge | 32 | 0.45 / 0.44 / 1.02 / 1.35 | 0.26 / 0.24 / 2.18 / 2.77 | — | 0 / 0 / 0 / 0 | 2 / 4 / 8 / 26 | no / no / no / no |
| wedge | 64 | 0.28 / 0.27 / 0.99 / 1.13 | 0.12 / 0.12 / 1.54 / 1.97 | — | 0 / 0 / 0 / 0 | 4 / 2 / 6 / 12 | no / no / no / no |
| wedge | 128 | 0.18 / 0.18 / 0.90 / 0.95 | 0.07 / 0.07 / 1.14 / 1.35 | — | 0 / 0 / 0 / 0 | 0 / 0 / 8 / 8 | no / no / no / no |
| flute | 4 | 3.51 / 3.39 / 2.23 / 4.93 | 5.27 / 5.31 / 15.05 / 30.17 | 100% / 99% / 43% / 7% | 1 / 1 / 9 / 13 | 30 / 29 / 228 / 468 | yes / yes / yes / yes |
| flute | 8 | 2.12 / 2.06 / 1.44 / 2.79 | 3.19 / 3.14 / 9.71 / 17.87 | 100% / 100% / 65% / 18% | 0 / 0 / 1 / 22 | 16 / 18 / 148 / 396 | no / yes / yes / yes |
| flute | 16 | 1.26 / 1.23 / 1.16 / 1.90 | 1.79 / 1.77 / 7.36 / 12.25 | 100% / 100% / 86% / 27% | 0 / 0 / 0 / 29 | 12 / 14 / 124 / 444 | no / no / yes / yes |
| flute | 32 | 0.81 / 0.78 / 0.97 / 1.37 | 1.16 / 1.10 / 5.21 / 7.89 | 100% / 100% / 100% / 54% | 0 / 0 / 0 / 6 | 12 / 12 / 32 / 170 | no / no / no / yes |
| flute | 64 | 0.53 / 0.51 / 0.85 / 1.03 | 0.70 / 0.65 / 3.31 / 4.57 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 6 / 8 / 14 / 42 | yes / yes / no / yes |
| flute | 128 | 0.30 / 0.30 / 0.77 / 0.87 | 0.40 / 0.36 / 2.31 / 2.94 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 4 / 5 / 8 / 30 | yes / yes / no / no |
| twin_helix | 4 | 4.67 / 4.66 / 4.10 / 6.64 | 6.21 / 6.29 / 29.85 / 48.64 | 88% / 84% / 7% / 0% | 15 / 15 / 21 / 1 | 125 / 128 / 322 / 326 | yes / yes / yes / yes |
| twin_helix | 8 | 3.04 / 3.12 / 2.52 / 4.05 | 4.06 / 4.11 / 15.86 / 31.17 | 98% / 98% / 32% / 2% | 1 / 2 / 39 / 7 | 84 / 103 / 198 / 316 | yes / yes / yes / yes |
| twin_helix | 16 | 2.08 / 2.14 / 1.68 / 2.78 | 2.16 / 2.12 / 9.56 / 21.63 | 100% / 100% / 60% / 2% | 0 / 1 / 36 / 19 | 64 / 74 / 246 / 328 | no / yes / yes / yes |
| twin_helix | 32 | 1.30 / 1.31 / 1.26 / 1.94 | 1.37 / 1.36 / 5.84 / 14.86 | 100% / 100% / 74% / 11% | 0 / 0 / 26 / 31 | 44 / 40 / 120 / 282 | no / no / yes / yes |
| twin_helix | 64 | 0.85 / 0.86 / 0.97 / 1.36 | 0.76 / 0.74 / 3.66 / 9.30 | 100% / 100% / 96% / 28% | 0 / 0 / 4 / 82 | 18 / 18 / 96 / 264 | no / no / yes / yes |
| twin_helix | 128 | 0.59 / 0.60 / 0.83 / 1.05 | 0.44 / 0.43 / 2.43 / 5.99 | 100% / 100% / 100% / 69% | 0 / 0 / 0 / 64 | 10 / 16 / 40 / 174 | no / no / no / yes |
| burr | 4 | 5.39 / 5.47 / 4.46 / 8.50 | 5.45 / 5.48 / 15.79 / 37.40 | 92% / 92% / 39% / 0% | 3 / 3 / 13 / 7 | 46 / 51 / 186 / 264 | yes / yes / yes / yes |
| burr | 8 | 3.30 / 3.33 / 2.67 / 5.04 | 3.17 / 3.19 / 9.18 / 22.19 | 100% / 100% / 64% / 13% | 0 / 1 / 13 / 16 | 22 / 29 / 107 / 204 | no / yes / yes / yes |
| burr | 16 | 2.14 / 2.13 / 1.84 / 3.34 | 1.76 / 1.74 / 6.24 / 14.59 | 100% / 100% / 72% / 21% | 0 / 1 / 11 / 21 | 12 / 20 / 88 / 202 | no / yes / yes / yes |
| burr | 32 | 1.41 / 1.41 / 1.41 / 2.34 | 1.08 / 1.06 / 4.08 / 9.89 | 100% / 100% / 96% / 39% | 0 / 0 / 3 / 28 | 8 / 15 / 38 / 88 | no / no / yes / yes |
| burr | 64 | 0.92 / 0.91 / 1.05 / 1.55 | 0.67 / 0.65 / 2.58 / 6.02 | 100% / 100% / 100% / 71% | 0 / 0 / 0 / 20 | 8 / 8 / 22 / 66 | yes / no / no / yes |
| burr | 128 | 0.66 / 0.67 / 0.91 / 1.17 | 0.39 / 0.38 / 1.71 / 3.93 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 2 / 2 / 8 / 32 | no / no / no / no |
| links | 4 | 3.58 / 3.50 / 2.47 / 5.56 | 3.35 / 3.41 / 19.16 / 42.04 | 100% / 100% / 48% / 0% | 0 / 0 / 6 / 4 | 18 / 17 / 92 / 192 | no / no / yes / yes |
| links | 8 | 1.99 / 1.97 / 1.55 / 3.18 | 1.75 / 1.73 / 10.19 / 26.25 | 100% / 100% / 69% / 5% | 0 / 0 / 5 / 3 | 8 / 14 / 68 / 180 | no / no / yes / yes |
| links | 16 | 1.22 / 1.19 / 1.20 / 2.17 | 1.03 / 1.00 / 6.52 / 16.97 | 100% / 100% / 91% / 25% | 0 / 0 / 0 / 11 | 4 / 8 / 66 / 196 | no / no / yes / yes |
| links | 32 | 0.77 / 0.76 / 1.03 / 1.55 | 0.66 / 0.63 / 4.41 / 10.93 | 100% / 100% / 100% / 51% | 0 / 0 / 0 / 10 | 2 / 2 / 30 / 86 | no / no / no / yes |
| links | 64 | 0.50 / 0.50 / 0.90 / 1.15 | 0.33 / 0.32 / 2.68 / 6.45 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 2 / 2 / 18 / 46 | no / no / no / no |
| links | 128 | 0.33 / 0.35 / 0.84 / 0.98 | 0.21 / 0.20 / 1.72 / 4.00 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 2 / 2 / 4 / 18 | no / no / no / no |
| bowl | 4 | 3.16 / 3.13 / 2.60 / 4.98 | 5.25 / 5.04 / 12.55 / 26.52 | 100% / 100% / 56% / 11% | 0 / 0 / 6 / 24 | 20 / 20 / 168 / 680 | no / yes / yes / yes |
| bowl | 8 | 2.15 / 2.12 / 1.77 / 2.97 | 3.19 / 3.06 / 8.49 / 15.85 | 100% / 100% / 76% / 20% | 0 / 0 / 6 / 41 | 22 / 24 / 128 / 410 | no / no / yes / yes |
| bowl | 16 | 1.13 / 1.13 / 1.37 / 2.02 | 1.83 / 1.74 / 6.03 / 10.03 | 100% / 100% / 95% / 41% | 0 / 0 / 1 / 25 | 12 / 9 / 68 / 510 | no / no / yes / yes |
| bowl | 32 | 0.73 / 0.71 / 1.12 / 1.49 | 1.06 / 0.97 / 4.49 / 6.53 | 100% / 100% / 100% / 77% | 0 / 1 / 0 / 5 | 10 / 14 / 18 / 54 | no / yes / no / yes |
| bowl | 64 | 0.54 / 0.52 / 0.90 / 1.09 | 0.65 / 0.56 / 2.97 / 3.68 | 100% / 100% / 100% / 100% | 0 / 0 / 0 / 0 | 6 / 6 / 12 / 18 | no / no / no / no |
| bowl | 128 | 0.30 / 0.30 / 0.87 / 0.96 | 0.34 / 0.28 / 2.05 / 2.29 | 100% / 100% / 100% / 100% | 0 / 1 / 0 / 0 | 2 / 5 / 8 / 14 | no / yes / no / no |
| peanut | 4 | 1.61 / 1.57 / 1.44 / 4.17 | 1.41 / 1.37 / 4.17 / 11.26 | — | 0 / 0 / 0 / 0 | 4 / 2 / 4 / 12 | no / no / no / no |
| peanut | 8 | 0.95 / 0.90 / 1.04 / 2.33 | 0.78 / 0.76 / 2.11 / 6.07 | — | 0 / 0 / 0 / 0 | 4 / 4 / 4 / 8 | no / no / no / no |
| peanut | 16 | 0.61 / 0.58 / 0.93 / 1.61 | 0.42 / 0.41 / 1.49 / 3.90 | — | 0 / 0 / 0 / 0 | 4 / 4 / 2 / 4 | no / no / no / no |
| peanut | 32 | 0.34 / 0.32 / 0.88 / 1.19 | 0.26 / 0.25 / 1.18 / 2.47 | — | 0 / 0 / 0 / 0 | 2 / 2 / 4 / 4 | no / no / no / no |
| peanut | 64 | 0.21 / 0.20 / 0.84 / 0.99 | 0.16 / 0.15 / 0.95 / 1.61 | — | 0 / 0 / 0 / 0 | 2 / 2 / 4 / 6 | no / no / no / no |
| peanut | 128 | 0.15 / 0.15 / 0.85 / 0.91 | 0.08 / 0.08 / 0.88 / 1.19 | — | 0 / 0 / 0 / 0 | 0 / 0 / 2 / 4 | no / no / no / no |
| horseshoe | 4 | 1.97 / 1.94 / 1.86 / 4.69 | 1.68 / 1.67 / 4.98 / 13.53 | — | 0 / 0 / 0 / 0 | 0 / 0 / 18 / 30 | no / no / no / no |
| horseshoe | 8 | 1.24 / 1.20 / 1.29 / 2.73 | 0.91 / 0.87 / 2.34 / 7.42 | — | 0 / 0 / 0 / 0 | 4 / 4 / 8 / 16 | no / no / no / no |
| horseshoe | 16 | 0.80 / 0.77 / 1.08 / 1.86 | 0.56 / 0.53 / 1.55 / 4.62 | — | 0 / 0 / 0 / 0 | 6 / 8 / 2 / 10 | no / no / no / no |
| horseshoe | 32 | 0.47 / 0.46 / 0.99 / 1.40 | 0.34 / 0.32 / 1.19 / 2.93 | — | 0 / 0 / 0 / 0 | 4 / 4 / 4 / 0 | no / no / no / no |
| horseshoe | 64 | 0.31 / 0.30 / 0.94 / 1.11 | 0.21 / 0.20 / 1.03 / 1.95 | — | 0 / 0 / 0 / 0 | 0 / 0 / 4 / 0 | no / no / no / no |
| horseshoe | 128 | 0.21 / 0.22 / 0.91 / 0.99 | 0.12 / 0.12 / 0.91 / 1.37 | — | 0 / 0 / 0 / 0 | 0 / 0 / 2 / 0 | no / no / no / no |
| die | 4 | 2.27 / 2.20 / 2.12 / 4.88 | 2.34 / 2.36 / 5.55 / 10.32 | — | 0 / 0 / 0 / 0 | 8 / 8 / 24 / 22 | no / no / no / no |
| die | 8 | 1.48 / 1.42 / 1.39 / 2.82 | 1.31 / 1.31 / 3.11 / 5.73 | — | 0 / 0 / 0 / 0 | 4 / 4 / 16 / 16 | no / no / no / no |
| die | 16 | 0.92 / 0.89 / 1.09 / 1.87 | 0.80 / 0.78 / 2.13 / 3.88 | — | 0 / 0 / 0 / 0 | 2 / 2 / 8 / 16 | no / no / no / no |
| die | 32 | 0.55 / 0.54 / 0.97 / 1.37 | 0.46 / 0.46 / 1.49 / 2.63 | — | 0 / 0 / 0 / 0 | 4 / 4 / 6 / 10 | no / no / no / no |
| die | 64 | 0.37 / 0.36 / 0.83 / 1.04 | 0.25 / 0.25 / 1.05 / 1.77 | — | 0 / 0 / 0 / 0 | 2 / 2 / 4 / 8 | no / no / no / no |
| die | 128 | 0.24 / 0.24 / 0.83 / 0.95 | 0.17 / 0.17 / 0.97 / 1.39 | — | 0 / 0 / 0 / 0 | 2 / 2 / 4 / 8 | no / no / no / no |

### Query time

Nanoseconds per scalar query, median over shapes. The ratio is the median over shapes of the paired median, with its range. Above 1 means the continuous bricks are slower.

| KiB | Points | Against | Continuous bricks | Rival | Ratio | Range |
| --: | :-- | :-- | --: | --: | --: | --: |
| 8 | volume | Bricks, version one | 197 | 78 | 2.45 | 1.95–2.81 |
| 8 | volume | Fitted q8 grid | 187 | 19 | 9.80 | 8.15–11.32 |
| 8 | near | Bricks, version one | 294 | 87 | 3.46 | 2.85–3.88 |
| 8 | near | Fitted q8 grid | 296 | 20 | 15.65 | 11.32–19.15 |
| 32 | volume | Bricks, version one | 203 | 81 | 2.44 | 2.05–2.74 |
| 32 | volume | Fitted q8 grid | 204 | 20 | 10.15 | 8.21–12.53 |
| 32 | near | Bricks, version one | 368 | 97 | 3.85 | 3.17–4.08 |
| 32 | near | Fitted q8 grid | 371 | 19 | 19.74 | 15.61–22.33 |
| 128 | volume | Bricks, version one | 235 | 94 | 2.48 | 2.12–2.87 |
| 128 | volume | Fitted q8 grid | 249 | 23 | 10.91 | 8.37–14.29 |
| 128 | near | Bricks, version one | 491 | 121 | 3.88 | 3.53–4.36 |
| 128 | near | Fitted q8 grid | 485 | 21 | 23.38 | 18.47–26.08 |
<!-- end results -->

## After the final test

A reviewer pointed out that the plan's grid was not the strongest one. These rows were added after
the final results were known, on the same shapes, limits and probes. The plan, its targets and the
rows above are unchanged.

Every grid here has the same size and 8-bit samples. "Cubic" is Catmull-Rom interpolation, which
reads 64 samples instead of 8. "Refitted" samples minimise the squared error at the 131,072 points
that choose the brick layouts, for the way the grid will be read. The two refitted grids start from
the plain grid.

<!-- follow-up results -->
| Method | Volume error | Near error | Points inside thin parts kept | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| Continuous bricks | 0.00130 | 0.00151 | 99.63% | 23 | 17/120 | 753 | 858 |
| Trilinear, fitted (the plan's opponent) | 0.00138 | 0.00545 | 83.68% | 235 | 34/120 | 4,378 | 1,321 |
| Trilinear, refitted to the bricks' points | 0.00165 | 0.00404 | 91.46% | 121 | 31/120 | 2,706 | 1,515 |
| Cubic, same samples as the fitted grid | 0.00271 | 0.00911 | 97.47% | 47 | 12/120 | 611 | 4,656 |
| Cubic, refitted to the bricks' points | 0.00188 | 0.00321 | 97.29% | 86 | 15/120 | 2,519 | 650 |

The continuous bricks against each grid, case by case:

| Grid | Lower near error | Median | Closest | Lower volume error | Fewer loose pieces | Fewer bad meshes |
| :-- | --: | --: | --: | --: | --: | --: |
| Trilinear, fitted (the plan's opponent) | 120/0/0 | -77% | -50.6%, colander at 4 KiB | 75/0/45 | 26/92/2 | 28/81/11 |
| Trilinear, refitted to the bricks' points | 120/0/0 | -71% | -26.9%, cross at 4 KiB | 95/0/25 | 22/94/4 | 26/82/12 |
| Cubic, same samples as the fitted grid | 120/0/0 | -88% | -65.6%, flute at 4 KiB | 120/0/0 | 4/112/4 | 8/99/13 |
| Cubic, refitted to the bricks' points | 120/0/0 | -66% | -3.5%, colander at 4 KiB | 110/0/10 | 7/109/4 | 10/98/12 |
| Best of the four in each case | 120/0/0 | -66% | -3.5%, colander at 4 KiB | 75/0/45 | 4/112/4 | 7/100/13 |

Entries like these are wins/ties/losses. The median and the closest case are changes in near error.

Ordered ties changed the payload in 61 of 120 cases, but not its size. Each kind of payload, read both ways:

| Method | Volume error | Near error | Points inside thin parts kept | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| Version one's choices, read as version one | 0.00129 | 0.00149 | 99.56% | 62 | 52/120 | 681 | 1,162 |
| Version one's choices, blended | 0.00130 | 0.00151 | 99.63% | 23 | 17/120 | 753 | 858 |
| Ordered ties, read as version one | 0.00129 | 0.00148 | 99.56% | 61 | 52/120 | 681 | 1,162 |
| Ordered ties, blended | 0.00130 | 0.00151 | 99.63% | 23 | 17/120 | 753 | 858 |

The mesh checks on grids of 97³ / 129³ / 161³ points. The tables above use 129³.

| Method | Loose pieces | Bad meshes | Bad at 4 to 32 KiB | Bad at 64 and 128 KiB |
| :-- | --: | --: | --: | --: |
| Continuous bricks | 16 / 23 / 17 | 8 / 17 / 8 | 7 / 6 / 8 | 1 / 11 / 0 |
| Trilinear, fitted (the plan's opponent) | 242 / 235 / 235 | 36 / 34 / 36 | 35 / 33 / 34 | 1 / 1 / 2 |
| Trilinear, refitted to the bricks' points | 128 / 121 / 112 | 29 / 31 / 32 | 28 / 30 / 30 | 1 / 1 / 2 |
| Cubic, same samples as the fitted grid | 49 / 47 / 47 | 16 / 12 / 14 | 14 / 12 / 14 | 2 / 0 / 0 |
| Cubic, refitted to the bricks' points | 90 / 86 / 81 | 15 / 15 / 15 | 15 / 15 / 14 | 0 / 0 / 1 |

Query time, one point at a time, median over shapes and range:

| Points | KiB | Cubic / trilinear grid | Bricks / cubic grid | Bricks with the index / cubic grid |
| :-- | --: | --: | --: | --: |
| near | 8 | 3.6 (3.2–4.1) | 4.5 (3.2–5.3) | 3.2 (2.3–3.9) |
| near | 32 | 4.0 (3.3–4.2) | 5.4 (4.2–6.6) | 3.8 (2.4–4.8) |
| near | 128 | 3.6 (3.2–7.8) | 6.6 (5.8–8.3) | 4.5 (2.8–5.1) |
| volume | 8 | 3.6 (3.4–4.4) | 2.6 (2.4–2.9) | 2.1 (1.8–2.4) |
| volume | 32 | 3.8 (3.3–4.0) | 2.8 (2.5–3.4) | 2.1 (1.7–2.4) |
| volume | 128 | 3.7 (3.3–6.2) | 3.2 (2.6–3.8) | 2.2 (1.8–2.7) |
| mesh | 8 | 3.5 (3.2–7.7) | 3.4 (2.6–4.0) | 3.0 (2.1–3.5) |
| mesh | 32 | 3.7 (3.2–4.1) | 3.9 (3.2–4.5) | 3.6 (2.2–4.7) |
| mesh | 128 | 4.0 (3.2–5.4) | 4.7 (4.0–5.6) | 4.1 (3.1–5.3) |
<!-- end results -->

**Accuracy.** The refitted cubic grid had the lowest near error of the four grids in 102 of 120
cases. The closest case is the colander at 4 KiB, with 0.005492 for the bricks and 0.005693 for that
grid, 3.5% lower. Taking the best grid in each case changes nothing: the bricks still win all 120.
Their lead grows with the limit, from a median of 28% at 4 KiB to 84% at 128 KiB. For errors in the
volume the plan's grid stays the strongest.

**Meshes.** Reading the plan's own samples with a cubic takes its loose pieces from 235 to 47 and
its bad meshes from 34 to 12, with a higher near error and 4,656 false rays. So these counts do not
rank the methods on their own. Two shapes, the twin helix and the burr, account for 85 of the 86
loose pieces of the refitted cubic grid, all 47 of the other cubic one, and 19 of the bricks' 23.

**Mesh resolution.** Over all limits the bricks beat the plan's grid on loose pieces and on bad
meshes at all three resolutions. At 64 and 128 KiB the order changes with the resolution. Against
the cubic grids the bricks have fewer loose pieces at all three. They have more bad meshes at 129³
and fewer at 97³ and 161³.

**Speed.** The cubic grid costs 3.5 to 4.0 times as much to read as the trilinear one. Near the
surface the bricks take 4.5 to 6.6 times as long as the cubic grid, or 3.2 to 4.5 times with the
[index](brick-speed.md#queries). Each query ran alone. The cubic grid has no batch path here.

**Settings.** The refit starts from the decoded plain grid. It adds 0.01 times the summed squared
change of the samples to the squared error, and stops after at most 60 steps. On twelve older shapes
at 4, 16 and 64 KiB, other weights, more steps and another start moved the mean near error by 1% or
less. The reviewer's separate program gave the same counts in all 240 cubic cases, and errors within
0.1%.

[Follow-up cells](brick-continuous/follow-up/cells.csv) ·
[Which payloads are the same](brick-continuous/follow-up/same-payload.csv) ·
[Mesh resolutions](brick-continuous/follow-up/resolution.csv) ·
[Timing pairs](brick-continuous/follow-up/timing.csv)

## All shapes

**Rule, fixed on 27 December 2026, 23:19 UTC, before the run.** The refitted cubic grid will be compared with the
bricks on every shape this project has for the method: the 6 development shapes, the 16 from
version one's test and the 20 final ones. At six limits that is 252 cases. The settings stay as they
are and the solver does not change. The general claim, here and wherever the project makes it, will
be the one over all 252 cases, whatever it is: wins, median change and the worst case. The result of
each group stands beside it. The planned test on the twenty shapes keeps its own section.

What was known by then: the results on the twenty final shapes above, and that the cubic grid has
the lower near error in 12 of the 36 development cases. On the 16 shapes the two had not been
compared. The refit had been run on 8 of them at three limits, to check its settings, and only
averages over grids were looked at. The bricks' own errors on the 16 were published in the plan.

The run came after the rule and changed nothing else. "Lower" counts cases where the bricks have the
lower mean near-surface error. The last column of the first table is a median over shapes.

<!-- all shapes -->
| Shapes | Bricks lower | Median | Worst case | Cube within 0.08 of the surface |
| :-- | --: | --: | --: | --: |
| Development (6) | 24 of 36 | -23% | +103.2%, Orbits at 4 KiB | 12.8% |
| Version one's test (16) | 94 of 96 | -67% | +34.5%, tyre at 4 KiB | 5.8% |
| Final test (20) | 120 of 120 | -66% | -3.5%, colander at 4 KiB | 5.5% |
| **All** (42) | 238 of 252 | -61% | +103.2%, Orbits at 4 KiB | 5.7% |

| KiB | Development | Version one's test | Final test | **All** | Median of all | Lost |
| --: | --: | --: | --: | --: | --: | :-- |
| 4 | 1 of 6 | 14 of 16 | 20 of 20 | 35 of 42 | -23% | Gear +2%, Orbits +103%, Cube +52%, Spring +14%, Ring +23%, frame +8%, tyre +35% |
| 8 | 2 of 6 | 16 of 16 | 20 of 20 | 38 of 42 | -43% | Knot +2%, Orbits +20%, Cube +9%, Spring +44% |
| 16 | 4 of 6 | 16 of 16 | 20 of 20 | 40 of 42 | -60% | Orbits +53%, Spring +33% |
| 32 | 5 of 6 | 16 of 16 | 20 of 20 | 41 of 42 | -71% | Spring +15% |
| 64 | 6 of 6 | 16 of 16 | 20 of 20 | 42 of 42 | -80% | none |
| 128 | 6 of 6 | 16 of 16 | 20 of 20 | 42 of 42 | -85% | none |

This grid had the lowest near error of the four in 207 of 252 cases. Against the best of the four in each case the bricks are lower in 238.
<!-- end results -->

The development shapes are the hard ones for the bricks. They were chosen by hand early on. Most
are bigger than the others, and all are centred and lined up with the axes.

### Why the grid sometimes wins

**Mostly because the shape fills much of the box.** This was checked by drawing the six development
shapes again, smaller and turned three ways each, with everything else unchanged. It was
planned after the losses were known, so it explains them and is not a test of the bricks.

<!-- moved shapes -->
| Size | Placed | Cube within 0.08 | Bricks' error | Grid's error | Bricks lower at 4 KiB | 8 KiB | 16 KiB | 32 KiB | Lost |
| --: | :-- | --: | --: | --: | --: | --: | --: | --: | :-- |
| 100% | as drawn | 12.9% | 0.00344 | 0.00327 | 1 of 6 | 2 of 6 | 4 of 6 | 5 of 6 | Knot 1, Gear 1, Orbits 3, Cube 2, Spring 4, Ring 1 |
| 90% | as drawn | 10.3% | 0.00320 | 0.00361 | 4 of 6 | 4 of 6 | 4 of 6 | 6 of 6 | Orbits 3, Spring 2, Ring 1 |
| 90% | turned | 10.4% | 0.00282 | 0.00373 | 13 of 18 | 12 of 18 | 15 of 18 | 18 of 18 | Orbits 6, Spring 8 |
| 60% | as drawn | 4.5% | 0.00232 | 0.00461 | 5 of 6 | 6 of 6 | 6 of 6 | 6 of 6 | Orbits 1 |
| 60% | turned | 4.5% | 0.00213 | 0.00473 | 18 of 18 | 18 of 18 | 18 of 18 | 18 of 18 | none |
<!-- end results -->

- **Size is the main cause.** At 60% of their size the bricks lose 1 of 24 cases as drawn and none of
  72 turned. Bricks save bytes where nothing happens, and a small shape leaves more such space. The
  grid spreads its samples evenly, so its spacing gets coarse against a small shape. The bricks' error
  falls and the grid's rises.
- **It does not settle a case on its own.** The colander, the lattice and the bubble fill the cube
  about as much as the gear and the orbits, and the bricks won all their cases. The colander is
  the closest win of the final test.
- **Lining up with the axes matters for rings.** The ring's loss at 4 KiB goes away when it is
  turned. So does the one of the orbits at 16 KiB. The spring loses either way.
- **The limit matters.** 7 of the 14 losses are at 4 KiB, 4 at 8, 2 at 16 and 1 at 32.
- **Not explained.** The tyre and the frame lose at 4 KiB although both are turned and have only 7.4%
  and 4.2% of the cube near the surface. A smooth shape should suit the cubic reading, but that was
  not tested on its own.

[Rows for the other 22 shapes](brick-continuous/follow-up/development/cells.csv) ·
[Moved shapes](brick-continuous/follow-up/development/moved.csv) ·
[Share of the cube near each surface](brick-continuous/follow-up/development/close.csv)

## Limits

- The families were picked by hand and drawn once each. This describes these shapes. The six
  limits of one shape are not independent.
- The lattice is close in kind to the development cube, and the spur gear to the development gear.
- All twenty exact shapes had the expected topology on the mesh grid.
- The final test's mesh check uses one 129³ grid, and its counts change with the grid. It does not
  certify a surface, and smaller defects can hide.
- The jump at leaf faces is zero by construction. The step over 0.004 is the fairer measure. Its
  median fell from 0.00095 to 0.00015.
- A quarter-cell fade is steep. The field is continuous, but its slope is not.
- The byte limit is the same, not the size. The fitted grid used 83 to 98% of it.
- Timing used scalar queries on a busy shared laptop. The two fields of a pair ran back to back in
  alternating order. A [faster reader](brick-speed.md#queries) came later. It is not used here.
- The program that drew the pictures is not in the repository.

[All cells](brick-continuous/cells.csv) · [Shape controls](brick-continuous/controls.csv) ·
[Timing pairs](brick-continuous/timing.csv) ·
[Development rows](brick-continuous/development/cells.csv) ·
[Development payloads](brick-continuous/payloads.csv)

## Replay

Build with CMake in Release mode, then run

```sh
sdf_brick_continuity final "$WORK/final"
cmp "$WORK/final/cells.csv" docs/brick-continuous/cells.csv
sdf_brick_speed check-ordered docs/brick-continuous/payloads.csv
sdf_brick_continuity follow-up "$WORK/follow-up"
cmp "$WORK/follow-up/cells.csv" docs/brick-continuous/follow-up/cells.csv
sdf_brick_continuity resolution "$WORK/follow-up"
cmp "$WORK/follow-up/resolution.csv" docs/brick-continuous/follow-up/resolution.csv
sdf_brick_continuity follow-up-dev "$WORK/development"
cmp "$WORK/development/cells.csv" docs/brick-continuous/follow-up/development/cells.csv
sdf_brick_continuity moved "$WORK/development"
cmp "$WORK/development/moved.csv" docs/brick-continuous/follow-up/development/moved.csv
python scripts/brick/continuity_report.py --check
```

Cells repeat exactly with the same compiler and flags. Times do not.
