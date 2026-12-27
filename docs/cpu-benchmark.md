# Local CPU regression check

From the repository root, with Python 3.10+, CMake 3.21+, Boost headers and a C++17 compiler, run

```sh
python scripts/cpu/cpu_bench.py run runs/cpu
```

This builds only the Release worker and its dependencies in `build-cpu/` with CGAL off.
Use a fresh output directory. To compare revisions, save the baseline executable before editing
and rebuild the candidate. For example, with a single-configuration Linux build, run

```sh
cp build-cpu/sdf_cpu_bench build-cpu/baseline
# Make the change, then rebuild.
cmake --build build-cpu --target sdf_cpu_bench --parallel 2
python scripts/cpu/cpu_bench.py run runs/pair --baseline build-cpu/baseline \
    --exe build-cpu/sdf_cpu_bench --budget 16384 --rounds 12
python scripts/cpu/cpu_bench.py report runs/pair
```

Both executables must implement `cpu-v1`. The driver leaves explicit builds alone. Use the same
binary twice to measure repeatability. Keep the machine idle and power settings fixed. On Linux,
prefix the paired command with e.g. `taskset -c 2` to select an available logical CPU.

## What is timed

The baseline (or sole worker) defaults to one torus with tube radius 0.04, and optional
`--shape {torus,thin_box,double_sphere,sphere}` and `--feature <f>` arguments select other
analytic shapes (use `matrix` to sweep a shape-by-budget grid). Both sides read the same
4,096 fitting samples (seed 0) and 32,768 queries (seed 10000). Each stream mixes equal numbers
of uniform and near-surface points with Gaussian noise σ = feature / 2 on the latter. The sample
files use the local native layout. Random draws can differ across standard libraries.

Each round launches one process per binary, alternating AB then BA. Both use the same method
order within a round. The starting method rotates each round, so choose a multiple of four
rounds (4–1000). The byte cap (512–131072) includes the retained query object and its storage.
The methods can spend different amounts under that cap.

- **Construction** measures one fresh build after a discarded build and query pass. The grid
  samples the oracle. The adaptive field uses its default sign penalty. Each packed field
  independently builds a depth-four precision tree, solves fixed-encoding allocation, packs
  the result and releases scratch state. Fitting data is already labelled.
- **Query** warms the new field once, then times one serial pass including checksum accumulation.
  Nanoseconds per query are the elapsed batch time divided by 32,768. These averages cannot
  estimate individual request latency. Both timers use a steady wall clock and exclude startup,
  sample generation, file I/O and accuracy checks.

## Reading a run

`summary.txt` gives medians and inclusive quartiles. Paired changes use
`100 × (candidate / baseline − 1)` **within each round** before aggregation. Positive means slower.
The spread describes timing noise for this workload. One shape and seed cannot establish a
general speedup. Different encodings can also select different trees.

`observations.jsonl` records each method in execution order, including bytes, times, checksum,
mean absolute error against the analytic reference and a SHA-256 digest of every prediction in
order. Warm and timed checksums must agree. For each method, bytes, checksum, error and prediction
digest must match exactly across all runs in the comparison. Even small rounding changes fail
this check. Use the accuracy studies separately to assess changed numerical behaviour.

`manifest.json` identifies the machine, driver checkout, compiler, configuration, executable
hashes, input hashes and raw observations hash. Adjacent CMake cache flags and the current Git
checkout are context only, especially for copied binaries. The `report` command checks hashes,
order and matching results before regenerating the summary without running either binary.

## Rebuild the historical comparison

Use a full Git clone with the three commits below. From the repository root run

```sh
python scripts/cpu/compare_revisions.py runs/paired-history
python scripts/cpu/compare_revisions.py runs/paired-native --native
```

Both commands extract the CMake file, headers and sources from each commit into a fresh
output directory and build Release with two jobs. Add `--boost PATH` if CMake cannot
find the directory containing `boost/`. On a shared machine, pass the same
`--lock PATH` directory to each comparison, or use a pre-existing POSIX lock file for flock.
The driver acquires it after both builds
and releases it even if measurement fails. Each run writes `sources.json` with full
commit and executable hashes and a `results/matrix_summary.csv` alongside per-cell
manifests and raw observations. Where available, load1 records one-minute load before each worker.

The first command uses the same multi-shape benchmark from `68ecded` on both sides.
On `abc5b1d` it removes the two new constructor arguments to use the original
corner evaluation. No library source is changed. The second command keeps both original
executables intact and measures their common torus workload. To compare other compatible
snapshots, specify `--baseline REF --candidate REF`.

### Independent rebuild on 26 December 2026

The first command above gave **64.67% lower packed q8 query time** on KenarAlienware
(i9-10900K, Windows 11 x64, MSVC 19.44.35228.0 Release, CGAL off). This is the median
of the 16 paired percentage changes, one per shape and cap. The middle half of the
reductions was 62.44 to 66.87%, with a range of 59.78 to 68.78%. Each cell had 12 AB/BA rounds.
All 64 method/cell prediction digests, byte counts and MAEs match the 25 December run.
Results on other CPUs or compilers may differ.

This machine was shared. Even the unchanged grid varied from -15.79% to +10.99% across
cells, though its median change was +0.26%. The q8 improvement survived that noise in
every cell. At the same byte cap q8 still took a median 1.81 times the grid query time.
These are warm serial query timings on fixed synthetic inputs. They do not measure
end-to-end runtime or a general improvement in accuracy.

See the [rounds](cpu-v1/rebuild_rounds.csv), [summary with quartiles](cpu-v1/rebuild.csv)
and [source and binary hashes](cpu-v1/rebuild_sources.json). The command writes these as
`results/rounds.csv`, `results/matrix_summary.csv` and `sources.json`.

## Recorded comparison: `abc5b1d` vs `8d19567`

Measured on 25 December 2026 on an Intel Core i9-10900K (`Intel64 Family 6 Model 165 Stepping 5`,
Windows x64) with MSVC 19.44.35228.0 Release builds (`SDF_WITH_CGAL=OFF`), 12 interleaved AB/BA
rounds per case, 32,768 queries per batch. Every paired comparison verified identical bytes,
checksum, MAE and per-query prediction SHA-256 across all rounds.

Note on MSVC at `8d19567`: `SDF_USE_AVX2_DISPATCH` in `src/core/precision.cpp` only enabled the
AVX2/FMA kernel under GCC and Clang. On MSVC, `8d19567` therefore exercises its SSE2 packed
query kernel plus deduplicated candidate corner evaluations against `abc5b1d`'s scalar query and
legacy corner evaluation.

### Unmodified `cpu-v1` torus binaries (`abc5b1d` vs `8d19567`)

Full CSV: [abc5b1d_vs_8d19567_torus_unmodified.csv](cpu-v1/abc5b1d_vs_8d19567_torus_unmodified.csv).

| Cap | Method | Bytes | `abc5b1d` query (ns) | `8d19567` query (ns) | Paired query % [Q1, Q3] | Paired build % [Q1, Q3] | `8d19567` / grid |
|---:|---|---:|---:|---:|---:|---:|---:|
| 8 KiB | `grid` | 6,976 | 17.090 | 17.180 | +0.20% [-4.25, +6.20] | -0.36% [-1.54, +1.77] | 1.00x |
| 8 KiB | `packed_f32` | 8,036 | 67.087 | 20.007 | -70.42% [-70.91, -69.06] | -3.59% [-6.66, -1.63] | 1.16x |
| 8 KiB | `packed_q8` | 8,148 | 83.803 | 30.722 | -63.22% [-64.98, -62.02] | -9.21% [-13.97, -1.23] | 1.79x |
| 16 KiB | `grid` | 13,564 | 16.971 | 17.125 | +1.19% [-1.07, +2.94] | +3.77% [-1.71, +9.85] | 1.00x |
| 16 KiB | `packed_f32` | 16,228 | 78.001 | 22.639 | -71.10% [-71.53, -70.76] | -5.74% [-8.99, -2.86] | 1.32x |
| 16 KiB | `packed_q8` | 16,356 | 94.463 | 32.234 | -65.75% [-66.54, -63.03] | -8.05% [-11.68, -6.26] | 1.88x |
| 32 KiB | `grid` | 32,064 | 16.869 | 16.969 | +0.09% [-3.31, +2.87] | +1.27% [-1.08, +7.73] | 1.00x |
| 32 KiB | `packed_f32` | 32,612 | 86.581 | 23.260 | -73.16% [-73.47, -71.63] | -3.26% [-7.83, -0.81] | 1.37x |
| 32 KiB | `packed_q8` | 32,628 | 96.506 | 31.735 | -67.03% [-67.56, -66.72] | -7.88% [-12.57, -4.91] | 1.87x |
| 64 KiB | `grid` | 62,564 | 17.877 | 17.581 | +0.39% [-1.39, +3.38] | -5.81% [-9.50, -1.08] | 1.00x |
| 64 KiB | `packed_f32` | 65,380 | 91.995 | 24.405 | -73.78% [-74.03, -72.15] | -4.97% [-6.47, -1.11] | 1.39x |
| 64 KiB | `packed_q8` | 65,460 | 104.466 | 34.717 | -66.72% [-67.51, -65.20] | -6.06% [-12.03, -5.12] | 1.97x |

### Four-shape × four-budget matrix (`abc5b1d` core vs `8d19567` core, `feature = 0.04`)

Both binaries link the unmodified `sdf_core` sources of `abc5b1d` (with legacy corner
evaluation) and `8d19567` (with deduplicated corner evaluation) behind the multi-shape driver.
Full 64-row CSV: [abc5b1d_vs_8d19567_matrix.csv](cpu-v1/abc5b1d_vs_8d19567_matrix.csv).

| Shape | Cap | `grid` (ns) | `packed_q8` `abc5b1d` (ns) | `packed_q8` `8d19567` (ns) | Paired query % | Paired build % | `packed_q8` / `grid` | `grid` MAE | `packed_q8` MAE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `torus` | 8 KiB | 17.13 | 82.66 | 30.90 | -62.73% | -8.05% | 1.80x | 0.04171 | 0.02642 |
| `torus` | 16 KiB | 17.31 | 93.93 | 32.21 | -65.75% | -8.07% | 1.86x | 0.01850 | 0.01786 |
| `torus` | 32 KiB | 17.25 | 97.90 | 32.65 | -66.62% | -5.01% | 1.89x | 0.01588 | 0.01649 |
| `torus` | 64 KiB | 17.39 | 104.26 | 34.35 | -67.06% | -10.19% | 1.98x | 0.00806 | 0.01480 |
| `thin_box` | 8 KiB | 17.11 | 72.92 | 30.36 | -58.59% | -10.40% | 1.77x | 0.02951 | 0.01412 |
| `thin_box` | 16 KiB | 17.25 | 80.87 | 31.38 | -61.41% | -8.87% | 1.82x | 0.00416 | 0.00783 |
| `thin_box` | 32 KiB | 17.33 | 86.51 | 32.62 | -61.77% | -9.50% | 1.88x | 0.00950 | 0.00651 |
| `thin_box` | 64 KiB | 18.11 | 100.02 | 34.92 | -65.16% | -3.74% | 1.93x | 0.00232 | 0.00516 |
| `double_sphere` | 8 KiB | 17.00 | 82.03 | 30.93 | -62.29% | -5.04% | 1.82x | 0.01362 | 0.02594 |
| `double_sphere` | 16 KiB | 17.05 | 95.63 | 32.47 | -66.07% | -6.18% | 1.90x | 0.00807 | 0.01127 |
| `double_sphere` | 32 KiB | 17.08 | 99.37 | 33.28 | -66.58% | -4.49% | 1.95x | 0.00479 | 0.00915 |
| `double_sphere` | 64 KiB | 18.28 | 109.12 | 34.91 | -67.87% | -7.93% | 1.91x | 0.00274 | 0.00716 |
| `sphere` | 8 KiB | 17.85 | 80.33 | 29.69 | -63.18% | -6.83% | 1.66x | 0.00830 | 0.01907 |
| `sphere` | 16 KiB | 16.89 | 92.52 | 33.26 | -64.09% | -6.39% | 1.97x | 0.00513 | 0.01038 |
| `sphere` | 32 KiB | 17.62 | 99.91 | 33.79 | -65.78% | -7.12% | 1.92x | 0.00279 | 0.00659 |
| `sphere` | 64 KiB | 17.54 | 106.93 | 35.42 | -66.93% | -6.40% | 2.02x | 0.00174 | 0.00484 |

Across all 16 shape-budget cells, `8d19567` reduced `packed_q8` query time by 58.6% to 67.9%
(median -65.8%) and construction time by 3.7% to 10.4% (median -7.5%) with identical outputs,
while `grid` and `adaptive` controls remained within noise. Even after this gain, `packed_q8` on
MSVC remained 1.66x to 2.02x slower per query than `grid`. Note also the accuracy caveat visible
in the table: the uniform grid achieves the lowest overall distance MAE across smooth volumes
(and whenever its lattice planes intersect a thin feature), whereas adaptive packed fields spend
their cap on thin features that coarse grids can miss completely.

## GCC historical comparison

The 27 December quiet repeat measured **43.67% lower median packed q8 query
time** (95% interval 43.26–43.87%) for `8d19567` against `abc5b1d`. All 384 pairs
were faster across the same 16 cells. The earlier 43.73% estimate is inside
that interval. Both rebuilt binaries matched their published SHA-256 hashes.
This measures a loop of single-point calls, separate from the later batch API.

Use the same command below with `--rounds 24` and a fresh folder, following
the [quiet protocol](cpu-v1/quiet/protocol.md). The one-minute load rose
from 0.45 to 1.01. The [raw rounds](cpu-v1/quiet/history.csv) include build
times and both unchanged controls. Median grid time rose 0.08% and adaptive
time fell 0.11%. Both control intervals include zero change.

### Earlier GCC run

On a Ryzen 7 5700U (Linux x86-64, GCC 16.2.1, Release, CGAL off), `8d19567`
reduced warm serial packed q8 time by **43.73%** against `abc5b1d`. The 16 shape
and cap medians ranged from 35.59% to 49.69% lower, and all 192 pairs were faster.
With baseline first the median reduction was 43.51%, and with candidate first it
was 43.82%. The 16 KiB torus alone measured **42.68% lower**, with separate medians
of 34.44 and 19.74 ns/query. The unchanged `grid` and `adaptive` controls moved by
0.12% each at the median. All 64 method and cell prediction hashes agreed between
revisions.

These are medians of within-round percentage changes, first within a cell and
then across cells. A percentage computed from two separate timing medians can differ.
The one-minute load was 1.27 to 1.34 on 16 logical CPUs. An earlier run under a load
of 17.32 to 21.93 gave 43.53%, with the same prediction hashes. The result describes
the historical change already on main and applies to this CPU and compiler. The batch
API has a separate comparison against `8d19567` below.

```bash
CXX=g++ CMAKE_GENERATOR=Ninja python scripts/cpu/compare_revisions.py runs/paired-history \
  --boost "$BOOST" --lock "$LOCK"
```

See the [matrix](cpu-v1/gcc_history.csv), [raw rounds and load](cpu-v1/gcc_history_rounds.csv)
and [source and executable hashes](cpu-v1/gcc_history_sources.json).

## Floating-point agreement

For the same field and valid input points, the supported CMake builds require
bitwise equality between batch distances and a serial loop. The reference
interpolator rounds each corner product before adding it to the accumulator.
Explicit FMAs for decoding quantized values and computing dyadic coordinates
remain intentional. Implicit fusion of the final weight multiplication and
accumulation can change the rounded result.

Ubuntu 26.04 GCC 15.2.0 has distinct generic amd64 and amd64v3 packages. In
Release mode the generic compiler passed both tests before the fix. The v3
compiler enables FMA by default and reproduced the two failures from
[PR CI](https://github.com/Kxnar/sdf-budget-lab/actions/runs/52018862174).
The packed single-leaf failure was also present in
[main CI](https://github.com/Kxnar/sdf-budget-lab/actions/runs/50582663053).
Before the fix the v3 grid loop contained eight fused multiply-add instructions.
After the fix it contains none. The tests still compare all bits.

Linking the `sdf_core` CMake target now applies `-ffp-contract=off` to GCC and
Clang consumers as well as the library, because `interpolate` is inline. When
compiling callers by hand, use the same option. Keep MSVC's precise floating-point
mode. The guarantee assumes the default floating-point environment and excludes
fast-math or overrides that permit reassociation. A fixed seed alone does not
make different standard libraries generate identical inputs.

## Matched serial and batch queries on Linux

Use a completed `compare_revisions.py` matrix as input. The example uses a Bash shell,
GCC, a fresh output directory and an existing lock file. Set `BOOST` to the include
directory containing `boost/` and `LOCK` to the file shared with other timing jobs.
The worker is compiled against both libraries so that the baseline needs no batch API.
Use the same rounding policy on both sides. The archived baseline needs an
explicit flag on FMA-enabled targets. This controls for rounding when measuring
batch throughput. It does not retroactively change the historical runs above.

```bash
mkdir build-main-src
git archive 8d19567 CMakeLists.txt src include | tar -x -C build-main-src
cmake -S build-main-src -B build-main -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  -DCMAKE_CXX_FLAGS=-ffp-contract=off -DSDF_WITH_CGAL=OFF -DSDF_BOOST_HEADERS="$BOOST" \
  -DCMAKE_CXX_COMPILER=g++
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF \
  -DSDF_BOOST_HEADERS="$BOOST" -DCMAKE_CXX_COMPILER=g++
cmake --build build-main --target sdf_compact -j2
cmake --build build-release --target sdf_compact sdf_cpu_bench -j2
g++ -std=c++17 -O3 -DNDEBUG -ffp-contract=off -Ibuild-main-src/include src/apps/query_benchmark.cpp \
  build-main/libsdf_{compact,core}.a -o build-main/query
g++ -std=c++17 -O3 -DNDEBUG -ffp-contract=off -Iinclude -DSDF_QUERY_BATCH \
  src/apps/query_benchmark.cpp build-release/libsdf_{compact,core}.a -o build-release/query
flock "$LOCK" python scripts/cpu/compare_queries.py runs/queries runs/paired-history/results \
  build-main/query build-release/query
```

Each worker builds its field once, warms the serial loop, then runs one discarded round
of each mode before 12 measured rounds in alternating forward and reverse order. The
timer covers writing all 32,768 predictions to the same preallocated output array.
Input conversion, output hashing and file I/O are outside the timer. Each output must
match the worker's serial prediction bytes and all workers must agree within a cell.
The `Vec3` and `Samples` batch calls each have a serial loop over the same input layout.
The compact mesh cases use the torus fixture and the torus 8 KiB query stream for all
five codecs. The codec number occupies the cap column for these rows. No memory cap
is imposed on that mesh. These checks cover signed point distance, excluding ray events.

`rounds.csv` records individual times, prediction hashes and one-minute system load.
`summary.csv` reports median paired percentage changes, including separate medians for
each order. Negative values mean lower elapsed time. Use `--study fields` or
`--study compact` for a subset and `--serial-only` for two serial builds.

### Compact traversal and rejected changes

The Ryzen 7 5700U run used the GCC settings above and a single
[2,048-triangle torus](../fixtures/torus.off). Changing compact traversal and
vertex decoding reduced signed point-query time by **82.70%** at the median of
the five paired codec medians. All 60 pairs favored the change. Every output
matched the corresponding baseline byte for byte. The one-minute load ranged
from 5.30 to 16.65, so the results are provisional. The
[compact rounds](cpu-v1/gcc_compact_rounds.csv) cover the merged implementation
before deleting an unused interval subtraction overload.

| Codec | Baseline µs/query | Candidate µs/query | Paired reduction | Median load |
|---|---:|---:|---:|---:|
| f64 | 125.71 | 20.93 | 83.25% | 14.95 |
| f32 | 117.96 | 20.47 | 82.65% | 12.24 |
| q24 | 126.11 | 20.25 | 83.81% | 9.51 |
| q28 | 123.00 | 21.28 | 82.70% | 7.54 |
| xor32 | 127.42 | 39.48 | 69.45% | 5.86 |

[Per-cell diagnostics](cpu-v1/gcc_query_diagnostics.csv) compare several packed
variants against `8d19567`. The `merged` and `repeat` rows use the incoming
Morton traversal with BMI2 deposits and breadth-first packing (`7e7646f` query
code). The 8 KiB torus f32 serial loop took 231.93% and 219.00% longer. Its
batches improved on that loop but lost to the original serial code.

The `layout` control substitutes just the two breadth-first constructors into
`8d19567`. The median serial changes were −0.03% for q8 and −0.32% for f32,
with opposite signs in forward and reverse order for both. The `shifts` and
`shifts-repeat` controls restore depth-first packing and replace deposits with
lane-wise shifts. Serial q8 still took 8.01% and 8.63% longer. These temporary
controls describe the implementation decision. Only the final implementation
and the incoming merge are preserved in Git.

The batch change at `4c097c8` retained the original packing and single-query implementations.
Both `field.cpp.o` and `precision.cpp.o` matched the GCC baseline byte for byte.
Batch dispatch lives in a separate translation unit and checks CPU support before
using AVX2/FMA. Packed batches use the serial path for custom domains, incomplete
groups and exceptionally deep trees. The serial change below was measured separately.

### Initial GCC 16.2.1 batch comparison

Two runs of the Linux command above used the same 16 input cells with
`--study fields`, the worker at `4c097c8`, and separate fresh output directories.
One-minute load ranged from 4.81 to 5.05 on the first run and 4.81 to 4.82 on
the second. Each entry below gives the two runs' median paired reductions in
ns/query. The control is a serial loop reading the same input type and writing
the same output array. All 48 method/cell streams matched in both runs.
[Raw timings, hashes and load](cpu-v1/gcc_batch_rounds.csv) include all 12
rounds in each order-balanced run.

| Field | Vec3 vs 8d19567 | Samples vs 8d19567 | Vec3 vs current serial | Samples vs current serial |
|---|---:|---:|---:|---:|
| Uniform grid | 65.80%, 66.58% | 66.84%, 66.07% | 66.65%, 66.41% | 65.51%, 65.84% |
| Packed q8 | 43.04%, 43.36% | 44.87%, 46.12% | 44.30%, 44.37% | 44.92%, 45.44% |
| Packed f32 | 41.38%, 40.80% | 43.76%, 43.06% | 40.69%, 40.03% | 42.75%, 42.44% |

Against the historical serial loop, each batch mode had lower median time in
every cell in both runs. On the 8 KiB torus, f32 serial time changed by +1.50%
then −0.36%, while the Vec3 batch saved 40.07% then 39.71%. Order effects remain
visible even between identical serial implementations. These results cover
warm throughput on this CPU, with no guarantee for individual calls, other
hardware, different query distributions or end-to-end application runtime.

### Quiet batch repeat after the rounding fix

On 27 December, `0ad771a` reduced median query time for Vec3 batches against
the matched serial loop at `8d19567` by **43.05–45.56% for q8** and
**40.85–43.02% for f32**. Both ranges exceed the earlier shared-host results
(28.91–40.63% and 26.81–39.19%). These are separate from the historical q8
comparison. Use the commands below with 12 pairs per cell and the
[quiet timing conditions](cpu-v1/quiet/protocol.md).

| Linux Release build | Run | q8 reduction (95% CI) | f32 reduction (95% CI) | Load, start → end |
|---|---:|---:|---:|---:|
| Ubuntu GCC 15.2.0 v3 | 1 | 45.56% (44.97–45.67) | 43.02% (42.11–43.30) | 0.38 → 0.51 |
| GCC 16.2.1 generic | 1 | 43.79% (43.21–44.00) | 41.27% (41.14–41.62) | 0.26 → 0.40 |
| Ubuntu GCC 15.2.0 v3 | 2 | 44.90% (44.49–45.26) | 42.81% (41.52–43.12) | 0.56 → 0.60 |
| GCC 16.2.1 generic | 2 | 43.05% (42.90–43.52) | 40.85% (40.47–41.35) | 0.27 → 0.41 |

The [raw timings](cpu-v1/quiet/batch.csv) include both input layouts. Both
batch modes beat both matched serial loops in every cell at the median.
[Cell results](cpu-v1/quiet/cells.csv) include serial controls that got slower.

### Earlier shared-host run after the rounding fix

At `0ad771a`, both the Ubuntu 26.04 GCC 15.2.0 amd64v3 build and the Arch
GCC 16.2.1 generic build passed the original bitwise tests. The table gives
median paired reductions in warm Vec3 query time against `8d19567` compiled
with the same rounding rule. This measures the benefit of batching on each
compiler. It cannot isolate the cost of fixing a previously different answer.
All four earlier runs shared the host with other jobs.

| Compiler and run | Grid | Packed q8 | Packed f32 | One-minute load |
|---|---:|---:|---:|---:|
| GCC 15.2.0 v3, first | 66.18% | 40.63% | 39.19% | 16.35–17.69 |
| GCC 16.2.1, first | 68.10% | 28.91% | 26.81% | 15.52–16.35 |
| GCC 15.2.0 v3, repeat | 66.49% | 32.10% | 33.70% | 15.32–15.70 |
| GCC 16.2.1, repeat | 67.86% | 30.19% | 31.55% | 14.74–15.70 |

All 13,824 observations matched the corresponding historical prediction hashes.
Both batch APIs beat their matched serial controls at the median in all 16 cells
on both compilers in both runs. The [cell summaries](cpu-v1/contraction_check.csv)
include median load, hashes, forward and reverse order results, and the number of
faster pairs out of 12. A negative change in the CSV denotes lower time.

The serial grid and packed objects matched between revisions within each
compiler. On the 8 KiB torus, f32 serial changes were +19.20% then −7.68% on v3
and +0.64% then +0.06% on GCC 16.2.1. The corresponding Vec3 batches saved
22.33% then 29.46% on v3 and 20.68% then 31.25% on GCC 16.2.1. The spread in
serial controls illustrates why small differences should be treated cautiously.

To reproduce, use the matched build instructions above twice with separate
build directories. For the Ubuntu v3 compiler use `build-main-v3` and
`build-fixed` in place of `build-main` and `build-release`. For the generic
compiler use `build-main-generic` and `build-native`. Run the following instead
of the last comparison command. Use the same GCC 16.2.1 inputs for both. The
four-round matrix below prepares the inputs only. Each comparison uses the
default 12 rounds. Run from Bash with `LOCK` set to the shared file.

```bash
flock "$LOCK" python scripts/cpu/cpu_bench.py matrix runs/inputs \
  --exe build-native/sdf_cpu_bench --rounds 4
for run in 1 2; do
  flock "$LOCK" python scripts/cpu/compare_queries.py "runs/v3-$run" runs/inputs \
    build-main-v3/query build-fixed/query --study fields
  flock "$LOCK" python scripts/cpu/compare_queries.py "runs/generic-$run" runs/inputs \
    build-main-generic/query build-native/query --study fields
done
```

## Serial packed queries after the batch work

On a Ryzen 7 5700U, `b3a71d4` cut median warm serial query time for packed
fields by **about 11–16%** against `92e9258` across the tested compiler builds.
The quiet repeats on 27 December ranged from 11.08% to 16.42%, close to the
[earlier shared-host range](cpu-v1/serial_pairs.csv) of 10.96–16.24%.
The table compares q8 and f32 separately on torus, thin box, double sphere
and sphere at 8, 16, 32 and 64 KiB. Each pair used the same 32,768 queries.

| Linux Release build | Pairs per cell | q8 reduction (95% CI) | f32 reduction (95% CI) | Load, start → end |
|---|---:|---:|---:|---:|
| GCC 16.2.1 generic | 16 | 14.68% (14.30–15.17) | 15.01% (14.63–15.30) | 0.18 → 0.41 |
| GCC 16.2.1 generic | 24 | 14.48% (14.26–14.92) | 14.74% (14.43–15.22) | 0.18 → 0.33 |
| Ubuntu GCC 15.2.0 v3 | 16 | 14.98% (14.20–15.28) | 16.42% (15.80–16.69) | 0.39 → 0.39 |
| Ubuntu GCC 15.2.0 v3 | 24 | 14.18% (13.68–14.50) | 16.29% (15.62–16.73) | 0.62 → 0.62 |
| Clang 23.1.5 | 16 | 11.45% (11.06–11.79) | 11.13% (10.72–11.55) | 0.37 → 0.58 |
| Clang 23.1.5 | 24 | 11.85% (11.34–12.08) | 11.08% (10.75–11.30) | 0.60 → 0.71 |

The new path was faster in 3,804 of 3,840 individual packed pairs. All 192
packed cell medians improved, as did all 384 medians split by execution order.
The smallest order-specific reduction was 6.16%. Median time for the unchanged
grid control increased by at most 0.16%, with every interval including zero.
All prediction hashes matched the published GCC matrix.

The [protocol](cpu-v1/quiet/protocol.md) fixes the counts and interval method.
For each cell take the median of the paired after/before ratios. Take the
median of these 16 ratios and report `100 × (1 − ratio)`. Intervals resample
adjacent forward/reverse rounds within each cell. They describe run noise on
these fixed workloads. The three studies have different baselines and their
reductions should not be added.

[Raw serial timings](cpu-v1/quiet/serial.csv) · [Medians and ratios by cell](cpu-v1/quiet/cells.csv) ·
[Run summaries](cpu-v1/quiet/summary.csv) · [Start and end loads](cpu-v1/quiet/sessions.csv)

### Where the time went

On generic GCC, grouping the same points by leaf depth reduced branch misses
from about 0.39 per q8 query and 0.44 per f32 query to less than 0.001 each.
Grouping was diagnostic only. Fixed four-level traversal did extra work on shallow
leaves. Caching domain checks and unrolling alone gave inconsistent results.
Passing a point by reference also failed to help consistently on Clang.

The public `query(Vec3)` now forwards three coordinates to a private function.
This lets the x86-64 caller pass them in registers instead of copying the
24-byte point through the stack. For a field on the default cube, packing checks
whether the root and all eight children split. A spare bit in the aligned byte
count records that fact. The AVX2 path can then compute two octants without
testing for leaves between them. It still checks the point against the domain.
Other trees use the general traversal. The object size, serialized payload and
interpolation order stay the same. Rebuild callers with the updated header.

In a separate generic GCC counter run with the original query order (load 2.18),
median retired instructions per query fell from 173 to 144 for q8 and 146 to
116 for f32. Branch misses remained near 0.38 and 0.44 respectively. The timings
cover warm depth-four trees fitted on the analytic shapes. They do not establish
a gain for custom domains, shallow trees, construction or the batch API.

### Repeat the serial comparison

Check out `b3a71d4` for the candidate and set `BOOST` and `LOCK` as above.
For the quiet repeat follow the [per-invocation gate](cpu-v1/quiet/protocol.md)
before each call to `serial_run`, including back-to-back calls. Run the
following in Bash once per compiler, using a fresh directory for each pair of
builds. The v3 run used Ubuntu 26.04's amd64v3 GCC package and sysroot. Use its
compiler and headers together. Set `V3_CXX` to that compiler or a wrapper which
passes its sysroot. Use the generic GCC build first to prepare one
set of inputs for all three comparisons.

```bash
mkdir -p build-serial/base-src
git archive 92e9258 CMakeLists.txt src include | tar -x -C build-serial/base-src
build_pair() {
  local name="$1" compiler="$2" side src dir
  for side in base candidate; do
    src=.
    if [[ "$side" == base ]]; then src=build-serial/base-src; fi
    dir="build-serial/$name-$side"
    cmake -G Ninja -S "$src" -B "$dir" -DCMAKE_CXX_COMPILER="$compiler" \
      -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DSDF_WITH_CGAL=OFF \
      -DSDF_BOOST_HEADERS="$BOOST"
    cmake --build "$dir" -j2 --target sdf_compact sdf_cpu_bench
    "$compiler" -std=c++17 -O3 -DNDEBUG -ffp-contract=off -I"$src/include" \
      src/apps/query_benchmark.cpp "$dir"/libsdf_{compact,core}.a -o "$dir/query"
  done
}
build_pair generic g++
build_pair v3 "$V3_CXX"
build_pair clang clang++
flock "$LOCK" python scripts/cpu/cpu_bench.py matrix runs/inputs \
  --exe build-serial/generic-base/sdf_cpu_bench --rounds 4
serial_run() {
  local name="$1" rounds="$2"
  flock "$LOCK" taskset -c 2 python scripts/cpu/compare_queries.py \
    "runs/$name-$rounds" runs/inputs "build-serial/$name-base/query" \
    "build-serial/$name-candidate/query" --study fields --serial-only --rounds "$rounds"
}
for name in generic v3 clang; do serial_run "$name" 16; done
for name in clang v3 generic; do serial_run "$name" 24; done
```

## Packed fields and NanoVDB level sets

On one Ryzen 7 5700U thread (GCC 16.2.1, load 1.44–1.48), packed queries were faster in
both orders at 384, 512, 768 and 1,024 KiB, but NanoVDB had lower mean and maximum
error in every shared-band comparison.
Across the 16 shape–cap pairs per encoding, median NanoVDB/packed time ratios ranged from
2.45 to 3.24, while median packed/NanoVDB mean absolute error ratios were 5.09 (float)
and 4.39 (Fp8) near the surface and 8.30 and 21.81 respectively in the shared band.
NanoVDB truncates distances outside its band, which inflates whole-domain errors.

[Size sweep](nanovdb/sizes.csv) · [Search rule](nanovdb-plan.md) · No fits at 8–64 KiB · Torus Fp8 at the search limit at 1,024 KiB

| [Query set](nanovdb/cells.csv) | [Packed faster](nanovdb/rounds.csv) | Packed lower mean absolute error | Packed lower maximum error |
| --- | ---: | ---: | ---: |
| Whole domain | 32/32 | 32/32 | 32/32 |
| Near surface | 32/32 | 1/32 | 25/32 |
| Shared active band | 32/32 | 0/32 | 0/32 |

[Build and run](../scripts/cpu/nanovdb_study.py) · [Run details and column definitions](nanovdb/run.json)

[Follow-up with sparse depth-eight fits](sparse-precision.md)

## How fast can the packed field run?

The [packed field](../include/sdf/precision.hpp) stores the tree in one contiguous buffer.
Each four-byte descriptor uses its two low bits to identify a branch or a leaf encoding.
An 8-bit leaf takes **20 bytes** including metadata, down from **36 bytes** for
float32. That leaves room for finer cells. In the original
[precision study](precision-study.md), 8-bit fields reduced near-surface root mean
squared error by **31%** at 16 KiB, but took longer to query.

The [optimised query](../src/core/precision.cpp) follows offsets to a leaf and decodes
eight distances together using AVX2 and FMA on supported x86-64 builds. It keeps
the interpolation sum in the same order.

Across four shapes and four memory caps, **median 8-bit query time fell 43.67%**
on a quiet Ryzen 7 5700U (95% interval 43.26 to 43.87%). All 384 pairs were faster. The
predictions matched bit for bit and the fields used the same number of bytes.

The query rows come from the [quiet run](cpu-v1/quiet/cells.csv). The mesh and
matched-tree comparisons below are the published [README figures](https://github.com/Kxnar/sdf-budget-lab/blob/795081dd853220f8150b6f161563a507cd0a3261/README.md#how-fast-can-the-packed-field-run).

| Measurement | Before | After | Reduction |
|---|---:|---:|---:|
| 8-bit query on the torus at 16 KiB | 34.22 ns | 19.64 ns | 42.69% |
| Float32 query on the torus at 16 KiB | 27.25 ns | 19.28 ns | 29.39% |
| Distance evaluations for a depth-five tree | 299,592 | 35,937 | 88.0% |
| Precision tree construction on the [torus mesh](../fixtures/torus.off) | 1,160 ms | 185 ms | 84.0% |

The [tree builder](../src/core/allocation.cpp) can reuse distances where adjacent cells
share a corner. At depth five, 37,449 nodes need only 33³ distinct corner samples.
The builder releases about 141 KiB of scratch space when it finishes. For deterministic
distance functions, callers can opt in with `CornerEvaluation::deduplicated`. If rounding
would change a corner coordinate, the builder falls back to evaluating each corner.

### Benchmark conditions and the remaining cost of compression

The [before and after builds](https://github.com/Kxnar/sdf-budget-lab/compare/abc5b1d...8d19567)
ran on a Ryzen 7 5700U. The [CPU benchmark](#gcc-historical-comparison)
used Linux, GCC 16.2.1, Release, CGAL off and AVX2/FMA on the optimised path.
Each build queried the same 32,768 points one at a time after warming up. The builds
alternated which went first over 24 pairs per shape and cap (8, 16, 32 and 64 KiB).
The one-minute load rose from 0.45 to 1.01 on 16 threads. An
[earlier run](#earlier-gcc-run) gave 43.73%.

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

- [Single queries](#serial-packed-queries-after-the-batch-work) took a
  further 11.08 to 16.42% less time across three compiler builds.
- If you already have an array of points, `query_batch` can work on several at once. 8-bit
  batches of `Vec3` points took [43.05 to 45.56% less time][batch] than a loop over the
  optimised query.

[batch]: #quiet-batch-repeat-after-the-rounding-fix
