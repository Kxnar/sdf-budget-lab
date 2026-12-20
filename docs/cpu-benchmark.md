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

The baseline (or sole worker) samples one torus with tube radius 0.04. Both sides read the same
4,096 fitting samples (seed 0) and 32,768 queries (seed 10000). Each stream mixes equal numbers
of uniform and near-surface points with Gaussian noise σ = 0.02 on the latter. The sample files
use the local native layout. Random draws can differ across standard libraries.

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
