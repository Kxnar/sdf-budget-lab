# Streaming surface extraction from blended bricks

At 128 cells per axis, extracting an indexed mesh with vertex normals took
a median **61 ms** on one CPU thread in [run one](brick-meshing/run-1.csv).
It was **5.30× faster** than the original mesher and **3.49× faster** than
the fastest of four controls chosen separately in each timing round.
All 18 shape and budget combinations were faster.

```cpp
#include "sdf/brick_surface.hpp"

sdf::BrickReader reader{std::move(field)};
const auto surface = sdf::extract_brick_surface(reader, 128);
// surface.mesh.triangles indexes both surface.mesh.vertices and surface.normals.
```

## Results

Milliseconds per complete mesh. Wins are against the fastest control. A
ratio below 1 means a slowdown. [Forward run](brick-meshing/run-1.csv)

| Cells | Original | Scalar | Batch | Tiled | Raster | vs original | vs best | Wins |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1.52 | 1.14 | 1.26 | 1.33 | 1.02 | 1.59× | 1.15× | 12/18 |
| 63 | 39.84 | 31.33 | 36.93 | 29.71 | 11.05 | 3.68× | 2.51× | 18/18 |
| 128 | 319.12 | 239.04 | 278.41 | 213.25 | 61.14 | 5.30× | 3.49× | 18/18 |

[Reverse case order](brick-meshing/run-2.csv), same executable and inputs

| Cells | Original | Scalar | Batch | Tiled | Raster | vs original | vs best | Wins |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1.39 | 1.00 | 1.09 | 1.14 | 0.87 | 1.53× | 1.15× | 11/18 |
| 63 | 35.78 | 27.10 | 31.94 | 26.35 | 9.67 | 3.71× | 2.49× | 18/18 |
| 128 | 255.83 | 222.52 | 245.28 | 193.51 | 51.04 | 5.21× | 3.61× | 18/18 |

At 128 cells the tiled reader was the fastest control in 309 of 360 rounds.
Raster won all 360. Across all three resolutions it won 48 of 54 cases in
run one and 47 in run two. Median speedups over all 54 cases were 2.51×
and 2.49× respectively.

The small grid has only 4,913 points. At 128 KiB the setup cost outweighed
the savings on all six objects. The worst case in run one was the orbital
rings at **0.55×**. In run two the gear was slowest at 0.57× and the 32 KiB
cube also lost at 0.99×. For a coarse preview of a large field, use the
scalar reader with `extract_surface_slices`.

At 128 cells the lattice plan and scratch plane retained 0.38–4.65 MB,
including vector capacity. The mesher used another 1.20 MB for two planes
of values and edge slots. The original volume of doubles alone was 17.17 MB
before its edge hash. These buffer sizes exclude the reader, output,
allocator overhead and temporary construction data. Peak memory can be higher.

## How the code works

The [lattice plan](../src/core/brick_lattice.cpp) walks the tree to find
the rectangular region of lattice nodes each leaf affects. It unpacks
each contributing brick once and shares interpolation coordinates across
leaves. [BrickLattice](../include/sdf/brick_surface.hpp) can also supply
individual distance slices without building a mesh.

Rounding depends on the order of addition. At a split, the point reader
adds the opposite side first. The lattice plan visits the upper child's
overlap below the split, then the lower child, then the rest of the upper
child. Nesting this rule in z, y, x order preserves the sequence even at
corners. Each slice accumulates weighted values and weights before dividing.

The [streaming mesher](../src/core/brick_surface.cpp) uses a table of 256
cube sign masks. In the original six-tetrahedron split every edge runs from
a lower endpoint along one of seven positive axis combinations. That gives
it a slot at that endpoint. Two planes suffice to reuse the indices. Each
vertex gets the normalised [one-pass gradient](brick-gradients.md) at its
position, clamped to the domain for roundoff. A zero gradient yields zero.

## Controls and checks

The [benchmark](../src/apps/brick_meshing.cpp) times allocation, lattice
setup, sampling, polygonisation, normals and temporary cleanup. Each method
starts with the same indexed field. Fitting, building the shared reader,
I/O, checks and destruction of the returned mesh are outside the clock.

| ID | Method | Distance sampling | Polygonisation |
|---|---|---|---|
| 0 | Original | Indexed scalar reader | Full volume and edge hash |
| 1 | Scalar | Indexed scalar reader | Streaming |
| 2 | Batch | Existing batch reader, one plane per call | Streaming |
| 3 | Tiled | Existing batch reader, a row of 8³ blocks per call | Streaming |
| 4 | Raster | New lattice plan built inside every call | Streaming |

The [six demo objects](live/README.md) use 8, 32 and 128 KiB payload limits.
These are development objects. After one warm-up per method, ten interleaved
rounds put each method in each position twice and each ordered pair next to
each other twice. We take the median of the paired time ratios for each
case, then the median over 18 cases per resolution. Times are medians of
per-case medians, so ratios need not equal quotients of table entries.

Across 54 cases per run, all **43,447,428** lattice values matched the plain
`BrickField::query_blended` decoder bitwise. Every timed mesh matched the
original indexed path on all vertex and normal bits and the full ordered
triangle list. Counting each case once gives 2,729,728 vertices and 5,460,880
triangles. All methods use the same gradient.

**The stored field still loses detail.** At 128 cells, median normal errors
ranged from 2.20° to 17.23° against central differences of the source at
step 2⁻²⁰. The largest absolute source field value at a vertex was 0.0297 in
a box two units wide. Checking recovered vertices alone can miss lost parts.

We also compared component count, Euler characteristic and closed-manifold
status against the source meshed on the same lattice. At 128 cells the knot and
drilled cube differed at all budgets and the gear at 32 KiB, seven cases in
all. The 128 KiB cube had 14 components against one on the source.
Four cases differed at 63 cells and eleven at 16. Even the source knot
gave five components at 128 cells and three at 63.

[Reader tests](../tests/test_brick.cpp) cover all 85 layouts, overlaps and
a 32-level tree. [Mesh tests](../tests/test_brick_surface.cpp) exercise
all 256 sign masks, exact zeros, flat gradients and non-cubic domains.

## Reproduce

Linux, Ryzen 7 5700U, logical CPU 6, GCC 16.2.1, CMake Release with
`-ffp-contract=off`. The laptop was shared. Both runs used binary SHA-256
`fc96c27d99d682f369d637aaaa824b27b8c8d5dbe3a4669a440ecd62c8440205`.
Choose a free CPU on your system.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF
cmake --build build --target sdf_brick_meshing --parallel 2
mkdir -p runs/meshing
taskset -c 6 build/sdf_brick_meshing > runs/meshing/forward.csv
taskset -c 6 build/sdf_brick_meshing --reverse > runs/meshing/reverse.csv
python scripts/brick/meshing_report.py runs/meshing/forward.csv runs/meshing/reverse.csv
python scripts/brick/meshing_report.py
```

The last command [validates](../scripts/brick/meshing_report.py) both
published runs. For a quick native check use `build/sdf_brick_meshing --smoke`.
