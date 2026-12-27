# Making bricks fast enough to drag a budget

`BrickSolver` returns the same payloads as the frozen builder in the [brick study](brick.md),
byte for byte, and prepares a shape about eight times faster.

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

Queries are unchanged. There is still no batch path.

## Check

```sh
sdf_brick_speed check docs/brick/payloads.csv
```

This rebuilds 22 shapes at 17 budgets and compares size, loss and a hash with
[payloads](brick/payloads.csv) recorded from commit 893d432. The hashes assume the same math
library, because the shapes and step table use `sin`, `cos` and `exp2`. A test also compares the
solver with the eager path on small trees. If two fields tie exactly in size and in summed
loss, the solver may return the other one. That happened only with 40 fitting points.
