# Brick leaves: test plan

Written before any test shape was generated. The method is frozen at the commit
that adds this file. Development used only the knot, gear, orbits, cube, spring
and ring of the earlier small-budget comparison.

## Why change the leaf

A Gauss q8 leaf spends 20.57 bytes on one interpolation cell: eight on samples,
eight on an offset and scale, four on a descriptor and 0.57 on branches. A plain
q8 grid spends 1.06 to 1.23, because neighbouring cells share samples. At 32 KiB
that is 1,590 cells against 27,000.

| KiB | Gauss cells | Stored values | Grid cells | Stored values |
| --: | --: | --: | --: | --: |
| 4 | 197 | 1,576 | 2,744 | 3,375 |
| 8 | 393 | 3,144 | 6,859 | 8,000 |
| 16 | 792 | 6,336 | 13,824 | 15,625 |
| 32 | 1,590 | 12,720 | 27,000 | 29,791 |
| 64 | 3,179 | 25,432 | 59,319 | 64,000 |
| 128 | 6,371 | 50,968 | 117,649 | 125,000 |

## Frozen method

- A leaf is a brick of k³ cells sharing (k+1)³ samples, for k in 1, 2, 3, 4, 6,
  8, 12, 16, 24, 32, 48 and 64, at two to eight bits per sample. Samples are
  residuals from a plane. A plane alone is also a leaf (k = 0), and k = 1 has no plane.
- Samples are the least-squares fit at two Gauss points per cell and axis.
- Candidates are the default `BrickOptions`: all cells to depth four with at most
  64 cells per axis, then up to 4,096 parents per level to depth eight with k up to 4.
- Each candidate's loss is its decoded squared error on 131,072 fitting points,
  half uniform and half near the surface with Gaussian noise 0.02.
- `brick_allocate` finds the lowest total loss that fits the cap over every
  pruning, brick side and bit depth among those candidates.

There was one revision after the first development run. The fitting pool grew
from 32,768 to 131,072 points, and the solver now tries small gaps first. The second
change returns the same optimum sooner. No setting depends on the shape or budget.

## Opponents and controls

1. **Plain q8 grid.** The largest cube of vertex samples that fits, with one
   float32 offset and scale.
2. **Present Gauss q8.** `PrecisionTree::sparse`, depth eight, 4,096 parents, 32,768
   fitting points and exact fixed-q8 allocation, as in the earlier comparison.

Three controls separate the causes. They are reported but carry no target.

- **Fitted q8 grid:** the plain grid with the bricks' least-squares fit.
- **Fitted grid, best bits:** the same at the two to eight bits with the lowest loss
  on the bricks' fitting points.
- **Gauss q8, same fit points:** opponent 2 with the bricks' 131,072 points.

All fields get the same cap on payload bytes.

## Shapes

Sixteen new shapes come from `fresh()` in `src/apps/brick_shapes.hpp` with seed
7204519 plus the shape index. Eight are thin (hoop, coil, sheet, bubble, frame, thin
knot, pipe, chain) and eight thick (ball, block, star, cone, capsule, drum, tyre, ell).
Dimensions, rotation and shift are random. The families were chosen by hand, and none
of them has been drawn yet with any seed. The generator will first be checked on seed
118201 against the exact distances and the known topology only, with no field built.
A fault found there may be fixed before the final run. The final seed is run once, and
no shape is replaced.

**Amendment after the generator check, before the final run.** On seed 118201 the exact
star broke into two pieces on the 129³ mesh grid, because its tips were sharper than the
grid could follow. The inner radius rose from 0.50–0.60 to 0.62–0.72 of the outer one.
All sixteen exact shapes then matched their known topology. No field had been built.

## Measures

Six budgets: 4, 8, 16, 32, 64 and 128 KiB, so 96 cases per method.

- **Volume error:** mean absolute error at 32,768 uniform points.
- **Near error:** the same at 32,768 points uniform in the band |d| ≤ 0.02.
- **Thin parts kept:** the share of about 256 points per thin shape, inside its
  thinnest direction, with a negative decoded value.
- **Rays:** 3,456 axis-aligned rays with the step rule of the [guarded study](guarded.md).
  Missed and false hits are counted separately.
- **Mesh:** components, Euler characteristic, boundary and nonmanifold edges on a 129³
  grid must match the exact shape on the same grid.
- **Decode speed:** scalar queries at 4, 16 and 64 KiB in alternating pairs, 30 rounds,
  after all fields are built. The laptop is shared, so only the ratios matter, roughly.

## Targets

Against each opponent, over all 96 cases:

1. Lower volume error in at least 90%, with a median ratio of at most 0.85.
2. Lower near error in at least 90%, with a median ratio of at most 0.60.
3. No fewer thin parts kept in total, and also none fewer at 4 and 8 KiB alone.
4. No more wrong rays (missed plus false) in total.
5. No more bad meshes.

There is no speed target. Development measured scalar queries at four to six times
the time of the plain grid and about three times that of Gauss q8.

## What development showed

All rows are in [development](brick/development/cells.csv).

| Method, 36 cases | Volume error | Near error | Thin parts kept | Missed | False | Bad meshes |
| :-- | --: | --: | --: | --: | --: | --: |
| Bricks | 0.00204 | 0.00241 | 99.95% | 220 | 2,617 | 18 |
| Plain q8 grid | 0.00330 | 0.00932 | 85.87% | 3,192 | 356 | 17 |
| Gauss q8 | 0.00699 | 0.00973 | 98.52% | 431 | 6,103 | 22 |
| Fitted q8 grid | 0.00204 | 0.00478 | 95.43% | 718 | 2,088 | 10 |
| Fitted grid, best bits | 0.00220 | 0.00419 | 100.00% | 546 | 2,316 | 10 |

The bricks beat both opponents on both errors in all 36 cases, so targets 1 and 2 ask
whether that survives new shapes. Three weaknesses are already known.

- The fitted q8 grid matched the bricks' mean volume error. Much of the gain over the
  plain grid comes from fitting, not from adapting.
- The gear at 8 KiB kept 97.2% of its thin parts. Gauss q8 kept all of them.
- The bricks made more false hits and slightly more bad meshes than the plain grid.
  Leaves are fitted separately, so the field can jump between them.
