# Surface normals in one tree walk

A surface normal gives the direction a surface faces. The usual central
difference estimate reads six nearby distances. The [brick reader](../include/sdf/brick_reader.hpp)
can return the distance and all three derivatives together.

```cpp
sdf::BrickReader reader{std::move(field)};
const auto sample = reader.sample_blended(point);
const double length = sdf::norm(sample.gradient);
if (length > 0) {
    const sdf::Vec3 normal = sample.gradient * (1 / length);
    // Use normal for shading, sample.value for the original field value.
}
```

Across the six [demo objects](live/README.md) at 8, 32 and 128 KiB, one walk
was a median **4.66× faster** than six-point central differences and
**about 3× faster** than a four-point tetrahedral estimate. Every one of the
18 cases was faster on both runs. These are timings for an unnormalised
gradient on one CPU thread. They exclude building the index, fitting, normalising
the vector and rendering. The WebGL demo still uses its own shader.

| Budget | One walk | Four samples | Six samples | Median angle to original |
|---|---:|---:|---:|---:|
| 8 KiB | 118 ns | 361 ns | 562 ns | 10.36° |
| 32 KiB | 151 ns | 445 ns | 700 ns | 5.82° |
| 128 KiB | 158 ns | 473 ns | 732 ns | 3.46° |

Each entry is the median of six per-object medians from [run one](brick-gradients/run-1.csv).
For speed ratios, divide the two times in each round, take the median of the
12 ratios for an object and budget, then the median of those 18 numbers.
The six-sample ratios were 4.660 and 4.661, the four-sample ratios 2.972 and
2.994. The [second run](brick-gradients/run-2.csv) used the same inputs.
The slowest relative gain against four samples was 2.77×.

## What the reader differentiates

A leaf stores a plane plus trilinearly interpolated residuals, or just one
of the two. The same eight corners give both the value and its three slopes.
When leaves overlap, simply averaging their gradients gives the wrong result.
Even two constant leaves can produce a slope where one fades into the other.

Write the blended value as F = sum(wᵢ fᵢ) / sum(wᵢ). The derivative is

```text
grad F = [sum(wᵢ grad fᵢ + fᵢ grad wᵢ) − F sum(grad wᵢ)] / sum(wᵢ)
```

The [implementation](../src/core/brick_reader.cpp) accumulates both sums as it
walks, scaling each local derivative by the leaf resolution and then dividing
by the box extent on that axis. Neither the payload nor the index grows.
The distance-only path skips the gradient work at compile time.

There need not be a unique normal at a cell boundary. At an internal grid
knot the reader selects the upper cell, and at a clamped fade endpoint it uses
zero slope for the fade. A zero gradient has no normal.

## Checks and limitations

For each case we used the 4,096 near-surface probes from the demo, within
0.02 units of the original surface. The same points are reused across budgets.
All 73,728 returned values matched the plain blended decoder bit for bit.
The [tests](../tests/test_brick.cpp) also exercise all 85 layouts, unequal
box extents, overlapping leaves, exact knots and invalid coordinates.

* At a step of 2⁻²⁰, the Euclidean difference from the six-sample gradient
  exceeded 0.00001 at **17 of 73,728** probes. The worst difference was 0.2474.
  A finite step can straddle a change of slope. After seeing these cases we
  added a second check at 2⁻²⁵ across the complete panel. The largest difference
  fell to 2.09 × 10⁻⁹ or less. Both checks are in the CSVs.
* Accuracy against the **original** is a separate question. We estimated the
  original normal by central differences at 2⁻²⁰. Median angular errors ranged
  from 2.43° on the knot at 128 KiB to 20.44° on the drilled cube at 8 KiB.
  All three methods gave similar medians. No vector had zero length.
  Faster derivatives do not repair approximation error in the stored shape.

## Reproduce

Linux, Ryzen 7 5700U, GCC 16.2.1, CMake Release with contraction disabled.
One thread pinned to logical CPU 8. All three methods use the same reader,
with one warm-up over the probes before timing. Each permutation of the three
methods runs twice. The [benchmark](../src/apps/brick_gradients.cpp) reads
every output after stopping the clock.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF
cmake --build build --target sdf_brick_gradients
mkdir -p runs
taskset --cpu-list 8 build/sdf_brick_gradients > runs/gradients.csv
python scripts/brick/gradient_report.py runs/gradients.csv
python scripts/brick/gradient_report.py
```

Choose an available core or omit taskset on another system. The last command
summarises both committed runs. The original exploratory build, before adding
the smaller-step diagnostic, measured 4.54× and 4.54× against six samples,
3.06× and 3.09× against four. Small differences in timing depend on the build
and machine load.
