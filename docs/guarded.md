# Guarding the sparse Gauss fit

**The guarded fit passed all 96 mesh checks on twelve new shape draws at
384–1,024 KiB. The original Gauss fit failed 18.** Both guarded encodings
kept median near-surface mean absolute error (MAE) within 1.25× Gauss,
but only f32 met the false-hit target against both fitted NanoVDB grids.

**The cost showed up in missed rays.** Compared with Gauss, false hits
fell from 268 to 81 while misses rose from 38 to 246. There were 23,400
reference hits per method. All guarded misses came from sharp-edged shapes.
The spherical shell accounted for 47 of the 81 false hits. Both encodings
had higher median matched depth MAE than Gauss. No trace exhausted its
step budget.

**Coverage changed the q8 result.** Against the narrow Fp8 grid, guarded q8
had 0.376× the MAE on all near queries but 1.454× on points supported by
every grid. The wider Fp8 grid covered every query at coarser resolution.
Against that grid the ratios were 0.846 and 0.734. The f32 ratios were below
one against both grids on both sets, though at 1,024 KiB narrow float won
on the common subset.

**The jumps remain.** Median field p99 and maximum jumps fell in both
encodings, while median mean jumps increased. The largest observed
guarded jump was 0.0405, against less than 1.5e−8 on the grids. Guarded
shared-band maximum errors also remained higher than the narrow grids'
by median factors of 1.433 and 2.565. Passing the sampled mesh checks
does not imply continuity or reliable ray hits.

For workloads like this panel, choose guarded f32 when near-surface MAE
across a broad query region matters more than continuity and missed hits.

<!-- guarded results -->
## Targets at 384–1,024 KiB

Each encoding has 48 shape-cap pairs. For false hits the guarded count comes first.
The error target uses the median of paired ratios. Common near points have a
complete active stencil in every grid.

| Target | f32 / float | q8 / Fp8 |
| --- | ---: | ---: |
| Zero mesh failures | 0 · hit | 0 · hit |
| False hits ≤ narrow fit | 41 vs 56 · hit | 40 vs 22 · miss |
| False hits ≤ wide fit | 41 vs 82 · hit | 40 vs 36 · miss |
| All near MAE ≤ 1.25× Gauss | 1.158× · hit | 1.113× · hit |
| Common near MAE ≤ 1.25× Gauss | 1.205× · hit | 1.140× · hit |

## Error ratios

Each entry is guarded MAE divided by the reference MAE, then the number
of shapes with a lower median ratio over four caps. Band uses uniform points
with complete support. The last two columns use all near queries.

| Encoding | Reference | All near | Common near | Band | Worst near | Above 1.25× |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| f32 | gauss | 1.158 · 0/12 | 1.205 · 0/12 | 1.129 · 1/12 | 1.534 | 16/48 |
| f32 | vertices | 0.323 · 12/12 | 0.326 · 12/12 | 0.309 · 12/12 | 0.415 | 0/48 |
| f32 | narrow | 0.526 · 11/12 | 0.742 · 8/12 | 0.826 · 7/12 | 1.948 | 5/48 |
| f32 | wide | 0.488 · 9/12 | 0.415 · 9/12 | 0.507 · 9/12 | 3.582 | 7/48 |
| q8 | gauss | 1.113 · 0/12 | 1.140 · 0/12 | 1.069 · 2/12 | 1.303 | 2/48 |
| q8 | vertices | 0.343 · 12/12 | 0.348 · 12/12 | 0.316 · 12/12 | 0.462 | 0/48 |
| q8 | narrow | 0.376 · 12/12 | 1.454 · 1/12 | 1.746 · 0/12 | 1.917 | 3/48 |
| q8 | wide | 0.846 · 8/12 | 0.734 · 9/12 | 0.874 · 7/12 | 2.996 | 11/48 |

### Near MAE ratios by cap

Each pair shows all near queries followed by common near queries.

| KiB | Encoding | Guarded / Gauss | Guarded / narrow | Guarded / wide |
| ---: | --- | ---: | ---: | ---: |
| 384 | f32 | 1.389 / 1.400 | 0.316 / 0.311 | 0.239 / 0.238 |
| 384 | q8 | 1.099 / 1.098 | 0.676 / 0.711 | 0.428 / 0.419 |
| 512 | f32 | 1.184 / 1.216 | 0.597 / 0.568 | 0.380 / 0.370 |
| 512 | q8 | 1.102 / 1.123 | 0.494 / 1.440 | 0.760 / 0.708 |
| 768 | f32 | 1.147 / 1.189 | 0.708 / 0.966 | 0.580 / 0.531 |
| 768 | q8 | 1.120 / 1.145 | 0.143 / 1.663 | 1.027 / 0.868 |
| 1024 | f32 | 1.124 / 1.166 | 0.425 / 1.314 | 0.761 / 0.658 |
| 1024 | q8 | 1.152 / 1.223 | 0.069 / 1.520 | 0.936 / 0.806 |

## Surface checks

Counts sum across 48 fields per row. Depth MAE and the three face
statistics are medians across fields, in domain units. Matched rays and
sampled faces can differ between methods.

| Method | Bad meshes | Missed | False | Depth MAE | Jump mean | Jump p99 | Jump max |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| gauss_f32 | 10 | 26 | 145 | 0.000414 | 0.000422 | 0.00434 | 0.0264 |
| gauss_q8 | 8 | 12 | 123 | 0.000275 | 0.000306 | 0.00334 | 0.0245 |
| guarded_f32 | 0 | 132 | 41 | 0.000438 | 0.000434 | 0.004 | 0.0227 |
| guarded_q8 | 0 | 114 | 40 | 0.000329 | 0.000316 | 0.00312 | 0.0225 |
| vertices_f32 | 3 | 301 | 0 | 0.00104 | 0.00053 | 0.00519 | 0.026 |
| vertices_q8 | 2 | 214 | 0 | 0.000618 | 0.00043 | 0.00432 | 0.0259 |
| narrow_f32 | 0 | 120 | 56 | 0.000395 | 8.21e-10 | 3.73e-09 | 7.45e-09 |
| narrow_q8 | 0 | 72 | 22 | 0.00015 | 7.83e-10 | 2.33e-09 | 3.73e-09 |
| wide_f32 | 0 | 182 | 82 | 0.000703 | 2.74e-10 | 3.73e-09 | 7.45e-09 |
| wide_q8 | 0 | 94 | 36 | 0.000269 | 1.89e-10 | 2.33e-09 | 7.45e-09 |

## Grid coverage

Ranges span twelve shapes. Outside counts near queries missing at least one
active corner. Each grid saw 32,768 near queries per shape and cap.

| KiB | Encoding | Narrow N | Wide N | Narrow outside | Wide outside | Common near |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 384 | f32 | 32–64 | 32–48 | 0–35 | 0 | 29586–32711 |
| 384 | q8 | 72–132 | 60–92 | 57–3182 | 0 | 29586–32711 |
| 512 | f32 | 60–108 | 52–80 | 13–1450 | 0 | 24042–31958 |
| 512 | q8 | 112–200 | 88–140 | 810–8726 | 0 | 24042–31958 |
| 768 | f32 | 88–168 | 72–112 | 228–6084 | 0 | 21981–30209 |
| 768 | q8 | 156–228 | 124–184 | 2559–10734 | 0 | 21981–30209 |
| 1024 | f32 | 108–200 | 88–136 | 704–8726 | 0 | 20117–25877 |
| 1024 | q8 | 180–256 | 144–208 | 6891–12535 | 0 | 20117–25877 |
<!-- end results -->

## Checks and exceptions

- All 480 fields fit. The narrow Fp8 menu reached its N = 256 ceiling on
  the washer, ring and pill at 1,024 KiB. No wider grid lacked an active
  stencil on any near point. Up to 12,535 near points lacked narrow support.
- All 192 solves took 26–47 iterations with recomputed relative residuals
  below 1e−10. All 49,152 numerical gradient checks passed. The largest
  brute-force distance discrepancy was below 0.00374. Every exact field
  gave the expected mesh on the common grid.
- The 1.25× target was a median. On all near points 16 f32 and two q8
  fields exceeded it. The worst f32 ratio was 1.534 on the 384 KiB sleeve.
  On the common subset 23 f32 and ten q8 fields exceeded it, with worst
  ratios of 1.614 and 1.451.

## Method and limits

Use `LeafFit::guarded` with `PrecisionTree::sparse`. The [frozen rule](guarded-choice.md)
replaces a Gauss coefficient with the sampled distance if their signs disagree.
In a cell with both negative and nonnegative samples it also limits how far
each coefficient may fall below its vertex sample. The ordinary candidate ranking
and exact pruning see the decoded loss. No mode bit or extra values are stored.
The cost is sixteen distance evaluations per non-root candidate instead of eight.

This is a local check before quantization. It does not enforce signs at interior
points or equality across shared faces. Each field has its own faces. Probing
both sides of their centres can miss larger jumps elsewhere. The mesh test uses
one common 129³ grid with marching tetrahedra. Matching components, Euler
characteristic and edge counts there cannot certify the underlying field.
Ray errors use the actual sampler and the [stage 1 step rule](fair-fit-plan.md).
Matched depths exclude missed and false hits. A ray can hit a different part
of the shape and still count as matched.

The [plan](guarded-plan.md) specifies all twelve draws, eight with sharp edges.
It reuses shape families and sampling conventions. Caps on a given shape share
points. This panel supports descriptive comparisons only. Each cap includes
the packed object and payload or the complete grid buffer, pointer, accessor
and sampler. Both NanoVDB variants use the same complete-cube Gauss least
squares fit before conversion to float or Fp8.

The narrow half-band is three voxels. The wide one is at least 0.125 plus
one voxel diagonal in world units. An exact distance changes by at most
that diagonal between a query and any corner of its interpolation cell.
We check all eight active flags on the converted grid. Wider coverage costs
resolution at the same cap. Neither the fit nor the width uses near test
locations. The common near subset is identical across methods within a
shape and cap, but changes across caps. Band points are a separate uniform
sample filtered by the same support test.

[All cells](guarded/cells.csv) · [Size sweeps](guarded/sizes.csv) ·
[Shape controls](guarded/controls.csv) · [Paired ratios](guarded/pairs.csv) ·
[Mesh, ray and face results](guarded/health.csv) · [Development](guarded/development.csv)

## Replay

Run `python scripts/fair/guarded_report.py` to rebuild the tables or add
`--check` for a read-only audit. For a native replay follow the
[pinned build](fair-fit.md#reproduce) through CTest, using the same Linux
GCC Release flags and OpenVDB headers. Then run the following from the
repository root with an empty scratch directory for the results.

```sh
EXE="$WORK/build/sdf_guarded_bench"
for panel in dev final; do
  nice -n 19 python scripts/fair/guarded_study.py "$panel" "$WORK/$panel" \
    --exe "$EXE" --cpus 2 4 --output "$WORK/evidence"
done
for file in controls sizes cells development; do
  cmp "$WORK/evidence/$file.csv" "docs/guarded/$file.csv"
done
```

Omit `--exe` to collect completed worker rows without running the fields.
Each checkpoint records the binary digest, panel and index. Each of the
two workers is pinned to one logical CPU and limited to 1,200 MiB of address
space. The study includes no timings.
