# Making bricks faster to build and to read

The first part is about building a field. The [second](#queries) is about reading one.

## Building

`BrickSolver` returns the same payloads as the frozen builder in the [brick study](brick.md), byte
for byte. Only two shapes were timed both ways. Preparing the gear became 3.8 to 4.6 times faster,
and the thin knot about 8.3 times. The lower figure is native, the table is WebAssembly.

| One thread, WebAssembly in Node | Before | After |
| :-- | --: | --: |
| Gear: candidates ready | 11.4 s | 2.5 s |
| Gear: new budget, median | 371 ms | 8 ms |
| Thin knot: candidates ready | 48.6 s | 5.9 s |
| Thin knot: new budget, median | 668 ms | 9 ms |

Over all 22 study shapes in WebAssembly, candidates were ready in 1.5 to 6.3 s. A new
budget took 4 to 16 ms at the median and 58 to 124 ms at the 95th percentile, over 64
budgets from 4 to 128 KiB. The slowest single budget took 190 ms. The slow ones need a
brick that no earlier budget needed. Drawing the fitting points takes another 0.2 to 3.5 s.

**What was slow.** Of 80 million distance calls, 76 million fitted 2³ and 4³ bricks in deep
cells. The solver can rule most of them out from their size alone. Loss is never negative, so
a brick whose bytes already cost more than the best choice known for its cell cannot win. It is
now fitted only when that test fails. About 6 million calls remain. Each later budget reuses
the fits and visits only cells that could still split.

**What the times are.** Rough single runs with four processes at once on a shared laptop.
`ready_s` covers everything from fitting points to a prepared solver. Each budget time covers
solving and writing the payload. "Before" is the unchanged eager path, timed on two shapes
and six budgets. [All rows](brick/speed.csv)

## Queries

`BrickReader` reads the [continuous bricks](brick-continuous.md) with an index kept in memory. It
returns the values of `BrickField::query_blended` bit for bit, and the payload does not change.

Near the surface, a single query took 16 to 24 times as long as on a trilinear 8-bit grid. It now
takes 11 to 15 times as long. When both sides answer in batches it is 14 to 19 times, because the
grid gains more from a batch. **The bricks are still 7 to 19 times slower to read than that grid**,
going by the medians below.

<!-- continuous results -->
Times a grid's, median over shapes and range:

| Points | KiB | Before | Now, one at a time | Now, batch against batch |
| :-- | --: | --: | --: | --: |
| near | 8 | 15.8 (11.0–19.5) | 11.1 (7.4–14.7) | 14.4 (9.6–17.1) |
| near | 32 | 19.7 (14.0–23.7) | 13.2 (8.0–16.1) | 16.4 (10.9–20.3) |
| near | 128 | 23.8 (19.3–28.1) | 14.5 (9.3–20.0) | 19.1 (12.4–22.6) |
| volume | 8 | 9.7 (8.1–10.8) | 7.6 (6.1–10.0) | 9.4 (8.2–11.0) |
| volume | 32 | 10.1 (8.5–12.0) | 7.6 (5.9–9.4) | 9.2 (7.7–10.8) |
| volume | 128 | 10.7 (8.6–13.2) | 7.3 (5.9–10.4) | 9.0 (7.5–11.7) |
| mesh | 8 | 11.6 (8.5–14.9) | 9.9 (6.8–13.1) | 9.9 (7.6–11.1) |
| mesh | 32 | 13.2 (10.4–17.6) | 12.5 (7.3–15.9) | 11.2 (8.0–14.5) |
| mesh | 128 | 15.9 (12.8–21.3) | 14.6 (10.0–18.2) | 19.0 (11.6–24.4) |

The same reader against the other ways to read a brick:

| Points | KiB | Now / before | Now / version one | Batch / one at a time | Spread between rounds |
| :-- | --: | --: | --: | --: | --: |
| near | 8 | 0.73 (0.61–0.84) | 2.36 (1.76–3.02) | 1.01 (0.99–1.07) | 0.98–1.02 |
| near | 32 | 0.65 (0.52–0.71) | 2.21 (1.63–3.00) | 1.00 (0.99–1.03) | 0.98–1.03 |
| near | 128 | 0.62 (0.46–0.72) | 2.17 (1.53–3.09) | 1.00 (0.99–1.01) | 0.98–1.03 |
| volume | 8 | 0.80 (0.74–0.89) | 1.75 (1.45–2.26) | 1.00 (0.99–1.04) | 0.97–1.02 |
| volume | 32 | 0.73 (0.68–0.80) | 1.64 (1.32–2.12) | 1.00 (0.99–1.03) | 0.96–1.02 |
| volume | 128 | 0.69 (0.62–0.74) | 1.53 (1.26–2.03) | 0.99 (0.99–1.00) | 0.97–1.04 |
| mesh | 8 | 0.90 (0.73–1.04) | 3.21 (2.21–4.12) | 0.75 (0.70–0.83) | 0.98–1.02 |
| mesh | 32 | 0.90 (0.64–1.05) | 3.52 (2.11–4.64) | 0.77 (0.66–0.84) | 0.97–1.03 |
| mesh | 128 | 0.92 (0.69–1.04) | 3.70 (2.46–4.73) | 0.99 (0.89–1.15) | 0.98–1.02 |

| KiB | Index | Payload and index | Time to build the index |
| --: | --: | --: | --: |
| 8 | 4.5 KiB (1.8–5.9) | 12.5 KiB | 0.01 ms |
| 32 | 16.7 KiB (5.8–24.8) | 48.7 KiB | 0.02 ms |
| 128 | 104.9 KiB (25.0–145.0) | 232.9 KiB | 0.13 ms |
<!-- end results -->

The grid here is read with trilinear interpolation. A more accurate cubic reading takes 3.5 to 4.0
times as long, so the indexed bricks take
[3.2 to 4.5 times](brick-continuous.md#after-the-final-test) as long as that near the surface.

"Near" points lie close to the surface and "volume" points fill the cube, both in random order.
"Mesh" points are the nodes that a mesher would ask for, block by block, on a 129³ grid. "Before" is
`BrickField`. Below 1, the reader is faster. The last column is the 10th to 90th percentile of the
30 rounds of one pair, relative to its median.
[All pairs](brick-continuous/query.csv) · [Index sizes](brick-continuous/index.csv)

**What was slow.** On two shapes at 32 KiB, a near query ran about 1,900 instructions and
mispredicted 8 to 12 branches. Version one needs about 470 and 3. A near point is in reach of
2.2 leaves on average. The walk looked for neighbours at every level of the tree, mostly in vain.

**What changed.** The index stores where each child starts and how far the leaves below it reach.
The walk goes straight to the point's own leaf, then only to neighbours that may reach the point.
The batch path also keeps lists of the neighbours of the last eight busy leaves. That took a quarter
off mesh points at 8 and 32 KiB. At 128 KiB the leaves are too small for a list to pay for itself,
and random points gain nothing.

**What the index costs.** Memory, but no stored bytes. It adds about half to 32 KiB and 80% to 128
KiB. A grid given that memory would be more accurate, so a comparison by memory in use is less kind
to the bricks than the one by payload. `BrickField` needs no index.

**What did not help.** Checking first whether the blend could be skipped mispredicted more branches
than it saved. Walking in fixed point without an index was no faster, and neither was walking a
group of points down the tree together. Evaluating 64 points in stages took about 10% more cycles.

**What the times are.** One thread on a busy laptop, on the twenty shapes of the final test. The two
sides of a pair ran back to back in alternating order, 32,768 points at a time. The settings of the
lists were chosen on four shapes, three of them from the twenty. In WebAssembly, on those four at
32 KiB, near queries took 0.67 to 0.84 of the time before. No table covers that single rough run.

## Check

```sh
sdf_brick_speed check docs/brick/payloads.csv
```

This rebuilds 22 shapes at 17 budgets and compares size, loss and a hash with
[payloads](brick/payloads.csv) recorded from commit 893d432. The hashes assume the same math
library, because the shapes and step table use `sin`, `cos` and `exp2`. A test also compares the
solver with the eager path on small trees. If two fields tie exactly in size and in summed
loss, the solver may return the other one. That happened only with 40 fitting points.

```sh
sdf_brick_continuity speed docs/brick-continuous
python scripts/brick/continuity_report.py
```

This times the queries again and rewrites their tables. It stops if a reader or batch value differs
from `BrickField` in any bit. The brick tests check the same on faces, edges, corners, damaged
payloads and the deepest tree allowed.
