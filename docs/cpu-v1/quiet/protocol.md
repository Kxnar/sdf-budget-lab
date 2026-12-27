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
