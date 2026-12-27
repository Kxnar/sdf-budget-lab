# SDF Budget Lab

![The 32 KiB washer passes the mesh check, but red rays miss its edges.](docs/ray-view.png)

**[Turn the shapes in your browser](https://kxnar.github.io/sdf-budget-lab/).**
Drag the washer to see which rays miss. Switch to the thin ring and move the grid
from 32 to 96 KiB to bring it back. The [demo notes](docs/demo/README.md) explain how
to regenerate the fields and open the explorer offline.

The [guarded fit](docs/guarded.md) passed all 96 mesh checks, but missed 246 rays
where the original fit missed 38. The explorer counts rays from your current
view separately.

A [closer check of surface crossings](docs/generalization-v2-current-interpretation.md)
overturned 15 earlier passes. The rounded box still passed at 196,500 bytes on all
five seeds, 25% less storage than the strongest tested 8-bit baseline.

## How should you spend 32 KiB to preserve a thin 3D shape?

A C++17 solver decides where to add detail and how many bits to spend per sample.
Python experiments measure average error, tail risk and CPU query time.

A signed distance field (SDF) tells you how far a point is from a surface. Negative means inside,
positive means outside. In the experiment below, **the uniform grid had the lowest mean
absolute error (MAE) across the volume and lost the entire ring.**

![The grid loses the ring. Adaptive fits recover more of it, especially with a sign penalty.][ring]

[ring]: docs/development/analytic/torus-f0.04/comparison_32768.png

The grid had 20 samples per axis. Its nearest layers were 0.0526 units above and below the
ring's centre plane, further away than the tube radius of 0.04. Every stored distance was
positive. Interpolating between them could never produce an interior. The adaptive methods
put more samples near the tube. Penalising the wrong sign helped close the gaps.

| Method at 32 KiB | Volume MAE | Near-surface MAE | Centreline points classified inside |
|---|---:|---:|---:|
| Uniform grid | **0.00250** | 0.02933 | 0.0% |
| Adaptive, squared error | 0.01319 | 0.01676 | 81.5% |
| Adaptive, squared error + sign penalty | 0.02229 | **0.01264** | **94.5%** |

The table averages [three runs](docs/development/analytic/torus-f0.04/metrics.csv) on one
[axis-aligned ring](docs/development.md), each with 256 centreline probes. The figure shows
seed 0. The grid used 32,064 bytes and both adaptive fields used 32,644.

## Where should the next byte go?

The [octree allocator](src/core/allocation.cpp) can split a cube into eight smaller cubes.
Greedy allocation picks the available split with the largest drop in fitting loss per byte.
An exact tree-knapsack solver also considers which deeper splits each choice makes possible.

Greedy matched the minimum fitting loss in **all 216 tested combinations** of shape, seed
and budget in the [fixed-tree study](docs/allocation-study.md). Every split cost the same.
The chosen splits had the largest gains in the entire tree, even counting splits hidden
behind unchosen parents. That gave a [second check of optimality][cert] independent of the
dynamic program. In a [synthetic test](tests/test_allocation.cpp), an initially costly
split unlocks a better one. Greedy finishes with a loss of 15. The exact solver achieves 9.

In a [later stress test](docs/allocation-bounds.md) on three analytic shapes, greedy
missed the minimum in 133 of 1,116 cases across four ways of measuring error.
Grouping a costly split with the ones it unlocks gives a lower bound on the best
possible loss at each budget.

[cert]: docs/allocation-v1/certificates.csv

## How fast can the packed field run?

The [packed field](include/sdf/precision.hpp) stores the tree in one contiguous buffer.
Each four-byte descriptor uses its two low bits to identify a branch or a leaf encoding.
An 8-bit leaf takes **20 bytes** including metadata, down from **36 bytes** for
float32. That leaves room for finer cells. In the original
[precision study](docs/precision-study.md), 8-bit fields reduced near-surface root mean
squared error by **31%** at 16 KiB, but took longer to query.

The [optimised query](src/core/precision.cpp) follows offsets to a leaf and decodes
eight distances together using AVX2 and FMA on supported x86-64 builds. It keeps
the interpolation sum in the same order.

Across four shapes and four memory caps, **median 8-bit query time fell 43.67%**
on a quiet Ryzen 7 5700U (95% interval 43.26 to 43.87%). All 384 pairs were faster. The
predictions matched bit for bit and the fields used the same number of bytes.

| Measurement | Before | After | Reduction |
|---|---:|---:|---:|
| 8-bit query on the torus at 16 KiB | 34.22 ns | 19.64 ns | 42.69% |
| Float32 query on the torus at 16 KiB | 27.25 ns | 19.28 ns | 29.39% |
| Distance evaluations for a depth-five tree | 299,592 | 35,937 | 88.0% |
| Precision tree construction on the [torus mesh](fixtures/torus.off) | 1,160 ms | 185 ms | 84.0% |

The [tree builder](src/core/allocation.cpp) can reuse distances where adjacent cells
share a corner. At depth five, 37,449 nodes need only 33³ distinct corner samples.
The builder releases about 141 KiB of scratch space when it finishes. For deterministic
distance functions, callers can opt in with `CornerEvaluation::deduplicated`. If rounding
would change a corner coordinate, the builder falls back to evaluating each corner.

<details>
<summary>Benchmark conditions and the remaining cost of compression</summary>

The [before and after builds](https://github.com/Kxnar/sdf-budget-lab/compare/abc5b1d...8d19567)
ran on a Ryzen 7 5700U. The [CPU benchmark](docs/cpu-benchmark.md#gcc-historical-comparison)
used Linux, GCC 16.2.1, Release, CGAL off and AVX2/FMA on the optimised path.
Each build queried the same 32,768 points one at a time after warming up. The builds
alternated which went first over 24 pairs per shape and cap (8, 16, 32 and 64 KiB).
The one-minute load rose from 0.45 to 1.01 on 16 threads. An
[earlier run](docs/cpu-benchmark.md#earlier-gcc-run) gave 43.73%.

The table gives the median time for each build. The percentage reduction was
calculated within each pair. The median reductions for each shape and cap ranged
from 36.05% to 49.57%. The median of those 16 reductions was 43.67%.

The separate mesh test used Clang 23.1.5 and CGAL EPICK over six alternating pairs.
It timed tree construction, including temporary storage, before the solver selected
and packed the final field.

At a fixed budget, the two encodings can choose different trees. A separate 48-round
test gave float32 the exact same splits as the 8-bit field, using 29,028 bytes.
The median time gap fell from **7.34 to 2.03 ns per query** (72.3%). This comparison
holds traversal depth fixed but cannot separate decoding time from memory layout
and cache effects.

Two later changes were timed separately, against different starting points. Their
reductions do not add to the one above.

- [Single queries](docs/cpu-benchmark.md#serial-packed-queries-after-the-batch-work) took a
  further 11.08 to 16.42% less time across three compiler builds.
- If you already have an array of points, `query_batch` can work on several at once. 8-bit
  batches of `Vec3` points took [43.05 to 45.56% less time][batch] than a loop over the
  optimised query.

[batch]: docs/cpu-benchmark.md#quiet-batch-repeat-after-the-rounding-fix

</details>

## Does optimising the worst 1% protect the shape?

The [tail study](docs/tail-study.md) uses CVaR99, the mean of the largest 1% of absolute
errors. For a fixed threshold, the excess errors add across cells, so the same tree solver
can minimise their sum. The [C++ implementation](src/core/tail.cpp) sorts errors once per
cell and uses prefix sums to evaluate each threshold. The solution is exact over the
tested thresholds on the candidate tree.

At 32 KiB, switching from squared error to CVaR reduced uniform-query CVaR99 by **10.6%**
but raised near-surface mean absolute error by **20.5%**. The smallest recoverable features
stayed the same. Each of the [24 paired cases][pairs] used 100,000 fresh points per
distribution, with identical points across methods. An [independent Python decoder][verify]
recomputed the metrics from the packed fields and every saved evaluation point.

A [mixed loss](docs/pareto-study.md) cut near-surface MAE by **17.7%** versus pure tail
allocation on fresh samples over 12 paired cases. Near-surface CVaR99 rose **1.9%**. None of
the eight policies passed both sign checks on the smaller features.

When the [query mix was uncertain](docs/robust-study.md), minimising worst-case regret
cut the cost of guessing wrong by **16.6%**. Near-surface MAE rose **7.1%**, missing
the 5% limit.

Checking a field also costs distance evaluations. With 1,000 labels each,
[stratified sampling](docs/variance-study.md) gave **39.2%** lower MAE estimator variance
than ordinary Monte Carlo and **11.2%** lower field selection regret, averaged over six
fixed menus. Regret rose slightly on two of them. Even 512 stratified labels beat 1,000
ordinary ones, by 24.9% and 21.1%.

[pairs]: docs/tail-v1/tail-evaluation-v1-paired.csv
[verify]: scripts/tail/tail_evidence.py

<details>
<summary>What held up on unseen shapes and real meshes?</summary>

The [original study](docs/generalization-v1/report.md) tested analytic shapes and real
meshes. All three evaluable real meshes failed the combined checks. The
[reassessment](docs/generalization-v2-current-interpretation.md) also found surface
crossings that the fixed-step scan had missed, including on the rounded box at 1 MiB.

A [follow-up on four new meshes](docs/generalization-v2/final/report.md) kept the triangles
and quantised their vertex coordinates to 24 bits. On the three meshes with reliable references,
the median saving was **9.64%** against the best passing compact baseline. The fourth reference
remained unresolved. This approach requires a closed triangle mesh and costs more per query
than interpolation.

</details>

## Run the ring experiment

Use CMake 3.21+, a C++17 compiler and Boost headers including Multiprecision.
From the repository root on Linux or macOS with a single-configuration generator, run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF
cmake --build build --target sdf_bench --parallel 2
./build/sdf_bench --shape torus --feature 0.04 --out runs/torus
```

Read `runs/torus/metrics.csv` or run these commands in a Python virtual environment to
generate `runs/torus/report.html`.

```sh
python -m pip install -r requirements-analysis.txt
python scripts/core/report.py runs/torus
```

Choose a fresh output directory for each benchmark. You can regenerate plots in place.
The original ring experiment used MSVC. The offline demo used GCC. Different standard
libraries can draw different random samples from the same seeds.

<details>
<summary>Compare CPU performance across builds</summary>

With the same build prerequisites and Python 3.10+, run

```sh
python scripts/cpu/cpu_bench.py run runs/cpu
```

This builds a Release worker and reports construction time and warm batch averages for
four fields under a 16 KiB cap. The [CPU benchmark guide](docs/cpu-benchmark.md) shows how
to compare two binaries on identical inputs and check the results.

</details>

<details>
<summary>Run small precision and tail-risk experiments with independent verification</summary>

Using the build and Python environment above, run

```sh
cmake --build build --target sdf_precision_bench sdf_tail_bench --parallel 2
python scripts/precision/precision_evidence.py runs/precision-check --run --smoke \
    --exe build/sdf_precision_bench
python scripts/tail/tail_run.py runs/tail-check --exe build/sdf_tail_bench \
    --stage evaluation --grid 9 --smoke
python scripts/tail/tail_evidence.py runs/tail-check
```

Inspect `runs/precision-check/report.html` for storage and timings, and
`runs/tail-check/paired.csv` for changes relative to squared error. These small runs
exercise the solvers and verifiers. The [scripts index](scripts/README.md) links to the
full experiments behind the published numbers.

</details>

<details>
<summary>Windows, mesh inputs and the full development sweep</summary>

For a Visual Studio build with mesh support, use the [vcpkg manifest](vcpkg.json) and
set the path to your vcpkg checkout.

```powershell
$taskVcpkg = "C:/deps/vcpkg"
cmake -S . -B build -DCMAKE_TOOLCHAIN_FILE="$taskVcpkg/scripts/buildsystems/vcpkg.cmake"
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure
.\build\Release\sdf_bench.exe --shape torus --feature 0.04 --out runs\torus
```

For a classic-mode vcpkg checkout with the dependencies installed, add
`-DVCPKG_MANIFEST_MODE=OFF`. Use a path without spaces for GMP's dependency scripts.

Mesh input requires CGAL 5.6+ and a separate build with `SDF_WITH_CGAL=ON` (the default).
Supply a closed, triangulated mesh in `[-1,1]³` without degenerate faces or self-intersections.
The optional probe file contains known points to test. The reference measures distance to
the triangles, so a tessellated torus and an analytic torus give different answers.

```powershell
.\build\Release\sdf_bench.exe --mesh fixtures\thin_box.off `
    --probes fixtures\thin_box_probes.csv --out runs\mesh
python scripts/core/sweep.py --exe build/Release/sdf_bench.exe --out runs/development
python scripts/core/report.py runs/development
```

The sweep covers a sphere, a torus, a thin box and two separated spheres at 8, 32 and 128 KiB.
See `sdf_bench --help` for individual options and [the scripts index](scripts/README.md)
for the study drivers and verifiers.

</details>

<details>
<summary>Measurement protocol and further experiments</summary>

The [development benchmark](src/apps/benchmark.cpp) fits each adaptive method on the same
8,192 points, half uniform and half near the surface. It ranks splits by the reduction in
squared distance error per byte after normalising distances by the domain scale. The
sign-aware variant adds 0.0025 per incorrect sign. Both can take negative-gain splits.
The [fixed-tree experiment](docs/allocation-study.md) separately tests exact allocation.

Evaluation uses 8,192 fresh points per distribution and seed. Methods share the same queries.
The shifted sample draws 90% of points near the surface with four times the original noise.
Paired bootstrap intervals across three seeds describe variation on the same shape.

Storage includes the query object and its backing array, including internal nodes.
Construction time, reference calls and temporary memory are separate costs. The development
timings cover 11 warm serial CPU batches. The reported p95 is over batch averages.
Independent cells can disagree at boundaries, so later studies also check surface crossings,
dimensions and topology.

- [Precision](docs/precision-study.md) compares 8-bit, 16-bit and float32 distance values.
- [Distortion](docs/distortion-study.md) separates rounding error from spatial resolution.
- [Selective refinement](docs/refinement-study.md) tests where deeper cells help.
- [Fidelity](docs/fidelity-study.md) measures how much a recovered tube or gap shrinks.
- [Mesh study commands](docs/generalization-v2/commands.md) cover the final comparison.

The analytic shapes share dimensions and a sign convention with
[neural-geometry](https://github.com/Kxnar/neural-geometry). This project uses classical
distance fields and compact meshes.

</details>

<details>
<summary>Tests and archival replay</summary>

With the Python dependencies above and the single-configuration build, run

```sh
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
python -m unittest discover -s tests -p "test_*.py"
python scripts/allocation/verify_allocation.py docs/allocation-v1/evidence.zip
```

The last command checks the current archive and the source snapshots inside it. To check
against the original source tree, check out `09ff910` and run `scripts/verify_allocation.py`,
its path at that commit. The
[publication notes](docs/publication-notes.md) explain the manifests and later repository
reorganisation. See [AGENTS.md](AGENTS.md) for the pre-commit hook and contributor guidance.

</details>

## Licence

The code and documentation use the [MIT licence](LICENSE). Meshes used in the studies keep
their authors' licences, listed in the [mesh report](docs/generalization-v2/final/report.md)
and the [v1 protocol](docs/generalization-protocol.md).
