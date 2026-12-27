# Plan: bricks without steps between leaves

Written after the method was frozen in commit `31c375d` and the harness in `5a1fe5f`, and
before any shape was drawn from the final seed. Version one, its [plan](brick-plan.md) and its
[results](brick.md) stay as they are.

## The problem

Version one has low errors, but the gear and the cube look torn at 32 KiB, with floating
slivers and bitten holes. On a 193³ grid, every small loose piece at 32 KiB touched a leaf face
and lay outside the true surface by 0.006 to 0.031. Each leaf is fitted alone. It overshoots
near its own faces and disagrees with its neighbour there, by 0.0015 at the median and 0.030 at
worst on the gear at 32 KiB. The pieces stayed without quantization, 18 against 16, so more
bits would not remove them.

## The one change

`BrickField::query_blended` reads the same payload as a continuous function. Each leaf has a
weight that is one inside, a half on its faces, and zero a quarter of its own cell beyond them.
The weight falls linearly on each axis, and the three axes are multiplied. The result is the
weighted mean of the leaves in reach, each extended by its outermost cell. This costs no bytes
and more query time.

Exact ties in size and loss now go to the lower layout number (`ordered_ties`). Without this,
different C++ libraries could write different bytes. In a cell without fitting points every
layout ties at zero, and the plane now wins. Such cells did not cause the visible steps: at 8
and 32 KiB no near-surface probe on nine shapes fell in one. At 128 KiB up to 0.9% did, and the
plane had the lower mean error there on all five shapes concerned. So they get no
rule of their own.

The allowed revision was not used. Reach and weighting were chosen on the development shapes
from six settings. A reach of half a cell removed slightly more loose pieces, but raised the
near-surface error by 17 to 27% instead of 3%.

## Development results

The six development shapes and the sixteen used shapes of version one, at six limits.
[Rows](brick-continuous/development/cells.csv).

| Method | Near error | Loose pieces | Bad meshes | Missed rays | False rays |
| :-- | --: | --: | --: | --: | --: |
| Continuous bricks | 0.00164 | 49 | 23/132 | 648 | 2,634 |
| Bricks, version one | 0.00159 | 111 | 45/132 | 665 | 3,503 |
| Fitted q8 grid | 0.00515 | 368 | 40/132 | 5,264 | 3,402 |
| Plain q8 grid | 0.01020 | 957 | 61/132 | 15,926 | 388 |

Known weaknesses, which the final test may show again:

- 49 loose pieces are left. The ones inspected on the gear and the cube at 16 KiB and above
  were one to three mesh points at sample points of a leaf, where the fit overshoots a sharp
  edge. Blending between leaves does not address that. At 64 and 128 KiB the fitted grid had
  fewer loose pieces, 8 against 26.
- At 4 KiB the cube loses its corners.
- On the six development shapes alone the fitted grid had fewer bad meshes, 10 against 13.
- A query near the surface took about 3.3 times as long as in version one, and 16 to 22 times
  as long as on a grid.

## Final test

Run once: `sdf_brick_continuity final DIR`.

**Shapes.** Twenty new families, one random member each with a random rotation and shift, from
seed 50318827 plus the family number (`src/apps/brick_panel.hpp`). Thirteen are sharp-edged or
perforated: plate, colander, spur gear, bracket, grille, stairs, nut, lattice, cross, window,
cup, wedge and flute. Seven are smooth: twin helix, burr, links, bowl, peanut, horseshoe and
die. The bowl and die do have some sharp edges. Eleven have thin parts with 256 known points
inside. The lattice is close in kind to the development cube.

The generator was checked on sixteen trial seeds without building any field. In 317 of 320
draws the exact shape had the expected topology on the mesh grid. In the other three a sharp
edge fell between grid points. If that happens in the final draw, the shape stays. The mesh
check compares each field with the exact shape's own mesh on the same grid, so it favours no
method. The report will name the shape.

**Limits.** 4, 8, 16, 32, 64 and 128 KiB, so 120 cases.

**Methods.** All read from decoded payloads or packed samples.

- Continuous bricks: ordered ties, blended query.
- Fitted q8 grid: the main opponent, with the same least-squares fit.
- Plain q8 grid.
- Bricks, version one: its published payload rule and query.

Bricks fit on 131,072 points, half uniform and half near the surface. Every shape has its own
seeds for fitting points, volume probes and near probes.

**Measures.** Mean absolute error on 32,768 uniform points and on 32,768 points within 0.02 of
the surface. Loose pieces, which are mesh components beyond those of the exact shape, never
below zero. Bad meshes, which differ from the exact shape's mesh in components, Euler
characteristic, boundary edges or non-manifold edges. Missed and false rays out of 3,456. Known
points inside thin parts that stay inside. For both brick versions, the jump across leaf faces
near the surface, and the error in the field's change over 0.004 across the face. The second
one matters because the first is zero by construction for the continuous bricks. Paired query
times at 8, 32 and 128 KiB.

## Targets

1. No more loose pieces in total than the fitted grid.
2. No more bad meshes in total than the fitted grid.
3. Lower near-surface error than the fitted grid in at least 90% of the 120 cases.
4. Median paired near-surface error at most 10% above version one.

The report gives every case, the sharp and smooth groups separately, each miss as plainly as
each hit, and the query cost. It shows pictures of the three new shapes on which the continuous
bricks do worst: most loose pieces summed over the six limits, then most bad meshes, then the
highest ratio of near-surface error to the fitted grid. Nothing changes after the run.
