# Quiet CPU repeat, 27 December 2026

Fix the counts, order and interval calculation before observing timings. Keep the
existing code and harness. Run one worker at a time on logical CPU 2 with mains
power and the shared benchmark lock. Record the governor, load before and after
each run, and per-observation load. Require two minutes of one-minute load below
1.0 at the start of each study, sampled once a second. If no such window occurs
by 07:40 UK, report the actual starting conditions and qualify the result. Do
not select or drop runs based on timings.

- Primary study, serial queries. Use the [PR 3 recipe](../../cpu-benchmark.md#repeat-the-serial-comparison)
  with exactly `92e9258` and `b3a71d4`. Prepare the inputs once with four rounds
  on generic GCC. Run 16 alternating pairs on generic GCC, Ubuntu GCC v3 and
  Clang, then 24 pairs on Clang, Ubuntu GCC v3 and generic GCC. Report both
  repeats, all methods including the grid control, and both orders.
- Historical serial comparison. Use the unchanged shared driver from `68ecded`
  with `abc5b1d` and `8d19567`, generic GCC, 24 alternating pairs per cell to
  give both orders 12 observations. Keep the harness's rotating method order.
- Separate batch comparison. Repeat the [post-fix recipe](../../cpu-benchmark.md#rerun-after-the-rounding-fix)
  for `8d19567` and `0ad771a` twice, v3 then generic GCC each time, 12
  alternating pairs per cell per repeat. Keep all serial and batch modes.
- Use torus, thin box, double sphere and sphere, feature 0.04, 8/16/32/64 KiB,
  4,096 fit samples and 32,768 warm queries. Check prediction hashes against
  the saved GCC matrix. Report the median after/before time ratio for each
  cell and the median of the 16 cell ratios per build, run and method.
- For 95% percentile intervals resample adjacent forward/reverse pairs of rounds
  as blocks with replacement within each cell, preserving the original count.
  Use 10,000 replicates, NumPy PCG64 seed 20261227, and keep the workload
  matrix fixed. Recompute both medians in each replicate. These intervals
  describe within-run variation only. Longer-term drift, different processors
  and new shapes are outside their scope.

## Additional start check

The continuous serial and batch sessions passed their start gates, but load
crossed 1.0 before the last compiler invocations. Retain both sessions. Before
computing the packed summaries, fix one additional serial and batch schedule
with exactly the same pair counts, inputs and compiler order, this time requiring
a separate two-minute preflight and lock acquisition for each invocation.
Use those individually gated runs for the quote. The history run already had
an individual preflight. Keep the two schedules separate in the report.

## Run record and replay

On the Ryzen 7 5700U, logical CPU 2 is on physical core 1, package 0. Affinity
was restricted to CPU 2 alone. The sibling CPU 3 was not reserved. The existing
`acpi-cpufreq` governor was `performance`. The machine was on mains at all
recorded checks. No other commands from this study ran alongside the timings.
Each lock covered one session and was released immediately afterwards.

The [preflight samples](preflight.csv) show the last 121 consecutive one-second
checks for each session. [Session records](sessions.csv) include governor, power,
load and UTC timestamps. The primary results use `solo-` runs and `history`.
Every individual gate passed before 07:40 UK. The continuous sessions without
that prefix had peak loads of 1.32 (serial) and 1.19 (batch). Their serial
reductions were 11.23–15.98%. No timing observations were discarded.

| Evidence | Contents |
| --- | --- |
| [Serial](serial.csv) | One row per worker call, baseline and serial |
| [Historical](history.csv) | Each build and serial query measurement from the shared driver |
| [Batch](batch.csv) | All six modes, in execution order within each round |
| [Input preparation](preparation.csv) | Four input-generation rounds, excluded from the comparisons |
| [Provenance](provenance.json) | Worker, harness, input and historical source hashes |
| [Cells](cells.csv) | Time medians in ns/query, paired ratios, intervals, order splits and wins |
| [Summary](summary.csv) | Medians across the 16 fixed cells and counts of improvements |

The compiler labels are generic Arch GCC 16.2.1, Ubuntu 26.04
`15.2.0-16ubuntu1` amd64v3 with its sysroot, and Clang 23.1.5.
For serial, use the exact archives of both revisions and the `b3a71d4`
query worker on both sides. The [batch recipe](../../cpu-benchmark.md#matched-serial-and-batch-queries-on-linux)
uses the same `8d19567` baseline and `0ad771a` candidate as the post-fix
study. The candidate sources, headers and CMake file match `92e9258` exactly,
so the candidate reused the serial baseline libraries with the batch worker
enabled. All comparisons used byte-identical input files for the same cell.

For the [historical comparison](../../cpu-benchmark.md#gcc-historical-comparison),
call the unchanged `build_snapshot` for each side before the quiet window, then
`run_matrix` under the lock and `export_rounds` after unlocking. The executable
digests match the [previous rebuild](../gcc_history_sources.json). For each
timing session check the power supply and one-minute load once per second for
at least 120 seconds. Take the shared file lock without blocking and recheck
before launching on CPU 2. The gate applies to starting a session. Load includes
the worker itself once it starts.

### Recomputing the intervals

For each summary row, group by run, method, mode and control. Form a matrix
`ratios` with rows in ascending (shape name, numeric budget) order and columns
in round order. Divide mode time by control time within the same round.
Historical data uses `side` for mode. The first forward round is zero.
For the batch API, `batch` takes Vec3 inputs and `samples` takes Sample inputs.
The controls named `baseline` and `baseline_samples` use the old revision.
The controls named `serial` and `serial_samples` use the new revision.

The following computes the ratio and its bounds with NumPy 2.3.3. Restart
the generator for each summary row. To report percentage time saved, map
the ratio to `100 * (1 - ratio)` and reverse the interval endpoints.

```python
import numpy as np

rng = np.random.default_rng(20261227)
replicates = []
for row in ratios:
    blocks = row.reshape(-1, 2)
    indices = rng.integers(len(blocks), size=(10000, len(blocks)))
    replicates.append(np.median(blocks[indices].reshape(10000, -1), axis=1))
cell_bounds = np.quantile(replicates, [0.025, 0.975], axis=1)
ratio = np.median(np.median(ratios, axis=1))
bounds = np.quantile(np.median(replicates, axis=0), [0.025, 0.975])
```
