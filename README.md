# SDF Budget Lab

How should you spend 32 KiB to preserve a thin 3D shape?

Open the [interactive demo](docs/demo/index.html) locally to compare the ring and a narrow
gap at four budgets. [Regenerate the fields](docs/demo/README.md).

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

[cert]: docs/allocation-v1/certificates.csv

## What does compression cost at query time?

The [packed field](include/sdf/precision.hpp) stores the tree in one contiguous buffer.
Each four-byte descriptor uses its low two bits to identify a branch or a leaf encoding.
A branch points to eight consecutive descriptors. A [query](src/core/precision.cpp) follows
offsets to a leaf, decodes eight distances and interpolates between them.

An 8-bit leaf takes **20 bytes** including metadata, down from **36 bytes** for float32.
At a 16 KiB cap, that left room for finer cells and reduced near-surface root mean squared
error by **31%**. Warm CPU query time rose from **48.86 to 63.25 ns**.

How much of that cost came from traversing a deeper tree? The
[benchmark](docs/precision-study.md) also measured a float32 copy of the 8-bit tree.
With identical cell boundaries and a larger buffer, it took **54.51 ns** per query.
The remaining difference includes both decoding and cache effects. These
[timings](docs/precision-v1/summary.csv) average per-field batch medians over 24 cases
on one machine.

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
allocation on fresh samples. CVaR99 rose **1.9%**. None of the eight policies passed
both sign checks on the smaller features.

When the [query mix was uncertain](docs/robust-study.md), minimising worst-case regret
cut the cost of guessing wrong by **16.6%**. Near-surface MAE rose **7.1%**, missing
the 5% limit.

For uniform queries, [512 stratified labels](docs/variance-study.md) gave **24.9%**
lower MAE estimator variance and **21.1%** lower field selection regret than 1,000
ordinary Monte Carlo labels across six fixed menus.

[pairs]: docs/tail-v1/tail-evaluation-v1-paired.csv
[verify]: scripts/tail/tail_evidence.py

<details>
<summary>What held up on unseen shapes and real meshes?</summary>

On a held-out rounded box, the adaptive field passed the distance,
feature, width and topology checks using **25.0% fewer bytes** than the strongest tested
8-bit baseline across five fitting seeds. All three evaluable real meshes failed the combined
checks in [the same study](docs/generalization-v1/report.md). A
[stricter audit](docs/generalization-v2-current-interpretation.md) later overturned 15
passes at larger budgets. The rounded-box saving held up.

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

Use commit `09ff910` for archival replay against the original source hashes. The
[publication notes](docs/publication-notes.md) explain the manifests and later repository
reorganisation. See [AGENTS.md](AGENTS.md) for the pre-commit hook and contributor guidance.

</details>
