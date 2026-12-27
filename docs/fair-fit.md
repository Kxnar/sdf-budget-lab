# Fitting both sides of the sparse field comparison

**Sparse Gauss kept a near-surface mean error advantage on these twelve shapes
at 384–1,024 KiB, but lost on all three shared-band measures.** With both sides
fitted, median near error was 0.588× NanoVDB float and 0.387× Fp8. In the shared
band, mean error was 1.502× and 2.215× as large. Maximum error was 2.407× and
4.166× as large. These are medians of paired ratios. At 512 KiB the f32 near
mean ratio was above one.

The fit matters on both sides. On this same panel, fitting NanoVDB changed
the f32 band mean comparison from 0.703× to 1.502×. With plain samples on
both sides, sparse vertices lost on median near and band mean error in both
encodings. The [earlier study](sparse-precision.md) used different shapes and
points, so the within-panel comparisons below isolate the change of baseline.

**The two workloads answer different questions.** As N grows, a three-voxel
band gets physically narrower while the near query noise stays fixed. On the
1,024 KiB capsule, 12,430 of 32,768 near queries lacked a full Fp8 stencil.
Sparse q8 near MAE was 0.0000815 against fitted Fp8's 0.002524, yet on the
shared uniform subset it was 0.0000714 against 0.0000250. The near result
includes truncation. It cannot establish which interpolant is more accurate
at the same fully supported near points.

**The surface is a real limitation.** Sparse Gauss failed 11/48 f32 and 10/48
q8 mesh checks. All failures were on the thin box, hexagonal prism and frustum.
The frustum had four to six components instead of one at every cap in this
range. The exact fields, both grid variants and sparse vertices passed every
mesh check. Vertex fields also had jumps, so these observations alone cannot
attribute the topology failures to discontinuities. No ray exhausted its step
budget. Out of 24,840 reference hits per method, Gauss missed fewer than the
fitted grids but produced more false hits and higher median matched depth MAE.
Individual matched depths differed by as much as 0.44 on Gauss fields.

The twelve shapes are the units of comparison. They include eight new families
and four transformed originals. The four caps reuse each shape's points. No
population inference or query-speed claim follows.

<!-- fair tables -->
## Sparse Gauss divided by fitted NanoVDB

Each entry gives the median ratio, then the number of lower errors in 48
shape-cap pairs and the number of shapes with a lower median ratio over
four caps. The decision rule requires a ratio below one and at least seven shapes.

| Absolute error | f32 / float | q8 / Fp8 |
| --- | ---: | ---: |
| Near mean | 0.588 · 33/48 · 9/12 | 0.387 · 40/48 · 11/12 |
| Near p99 | 0.567 · 35/48 · 10/12 | 0.148 · 40/48 · 12/12 |
| Near max | 0.892 · 27/48 · 7/12 | 0.239 · 40/48 · 11/12 |
| Band mean | 1.502 · 20/48 · 3/12 | 2.215 · 3/48 · 0/12 |
| Band p99 | 1.465 · 19/48 · 2/12 | 2.736 · 4/48 · 1/12 |
| Band max | 2.407 · 11/48 · 1/12 | 4.166 · 1/48 · 0/12 |

### Median paired ratios by cap

| KiB | Encoding | Near mean | Near p99 | Near max | Band mean | Band p99 | Band max |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 384 | f32 | 0.350 | 0.423 | 1.347 | 0.415 | 0.438 | 1.056 |
| 384 | q8 | 0.978 | 0.999 | 0.980 | 1.894 | 1.892 | 1.882 |
| 512 | f32 | 1.036 | 0.837 | 1.978 | 1.314 | 0.930 | 1.770 |
| 512 | q8 | 0.544 | 0.181 | 0.295 | 2.732 | 2.584 | 3.373 |
| 768 | f32 | 0.899 | 0.764 | 0.413 | 2.685 | 2.228 | 3.020 |
| 768 | q8 | 0.131 | 0.048 | 0.175 | 2.523 | 4.463 | 5.022 |
| 1024 | f32 | 0.484 | 0.213 | 0.302 | 3.292 | 3.195 | 3.874 |
| 1024 | q8 | 0.067 | 0.037 | 0.158 | 2.199 | 3.304 | 4.046 |

### How much does the fit change mean error?

Median of 48 ratios. Vertices and Gauss use the same candidate rule, but
the fitted values can change which cells get refined. Plain and fitted grids
always share resolution and support within an encoding.

| Numerator / denominator | Near f32 | Near q8 | Band f32 | Band q8 |
| --- | ---: | ---: | ---: | ---: |
| gauss / fitted | 0.588 | 0.387 | 1.502 | 2.215 |
| gauss / plain | 0.387 | 0.353 | 0.703 | 1.260 |
| vertices / plain | 1.460 | 1.139 | 2.565 | 4.251 |
| fitted / plain | 0.675 | 0.939 | 0.361 | 0.592 |
| gauss / vertices | 0.261 | 0.279 | 0.267 | 0.280 |
| gauss / packed | 0.076 | 0.057 | 0.090 | 0.069 |

### Surface checks at 384–1,024 KiB

Jump mean, jump p99 and matched depth MAE are medians over fields. Worst
jump is the largest sampled difference. Mesh failures count fields. Ray
counts sum over 48 fields per method with 3,456 rays each.

| Method | Jump mean | Jump p99 | Worst jump | Mesh failures | Missed | False | Depth MAE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| packed_f32 | 0.000304 | 0.00255 | 0.0294 | 4 | 808 | 0 | 0.00359 |
| vertices_f32 | 0.000528 | 0.00524 | 0.0559 | 0 | 276 | 0 | 0.00126 |
| gauss_f32 | 0.000393 | 0.00402 | 0.0543 | 11 | 34 | 126 | 0.000494 |
| plain_f32 | 8.19e-10 | 3.73e-09 | 7.45e-09 | 0 | 324 | 0 | 0.000484 |
| fitted_f32 | 8.5e-10 | 3.73e-09 | 7.45e-09 | 0 | 90 | 32 | 0.000293 |
| packed_q8 | 0.000106 | 0.00154 | 0.0294 | 4 | 804 | 0 | 0.00358 |
| vertices_q8 | 0.000401 | 0.00428 | 0.0558 | 0 | 208 | 0 | 0.000848 |
| gauss_q8 | 0.000274 | 0.00285 | 0.0501 | 10 | 40 | 100 | 0.000369 |
| plain_q8 | 7.71e-10 | 2.33e-09 | 7.45e-09 | 0 | 166 | 0 | 0.000194 |
| fitted_q8 | 7.85e-10 | 2.33e-09 | 7.45e-09 | 0 | 62 | 10 | 0.00012 |

### Narrow-band coverage

Each range spans twelve shapes. Outside gives the percentage of near
queries missing at least one active corner. Shared gives the number
of uniform points with full support in both encodings, out of 32,768.

| KiB | Float N | Float outside | Fp8 N | Fp8 outside | Shared |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 384 | 32–64 | 0.00–0.14% | 64–124 | 0.16–7.76% | 242–2153 |
| 512 | 56–104 | 0.03–3.81% | 104–180 | 2.62–21.59% | 173–1648 |
| 768 | 80–160 | 0.88–13.53% | 152–256 | 8.87–36.76% | 116–1379 |
| 1024 | 104–188 | 2.62–22.57% | 176–256 | 20.56–38.16% | 116–1082 |
<!-- end fair tables -->

## Checks and limits

- All 96 grid solves reduced quadrature SSE in 18–46 steps. The largest
  recomputed relative residual was below 1e−10. These checks precede storage.
  Between zero and 79 active voxels per fit belonged to no complete cube.
- The largest NanoVDB face difference was 7.46e−9 or less. Every Gauss field
  exceeded the 1e−6 continuity threshold. Opposite signs alone need not imply
  a jump, particularly when a continuous field crosses zero at the probe.
- All 49,152 gradient checks passed. The largest gap to a brute-force closest
  surface sample was 0.00552 or less. This is a finite sample check. The
  samplers use different patch weights across families.
- All 192 grid attempts at 8–64 KiB were no-fits. The 768 retained fields
  stayed within their caps. Fp8 reached N = 256 on the torus at 768 and
  1,024 KiB and on the capsule and link at 1,024 KiB. The menu tests no
  higher resolution. Some shared subsets had only 116 points, so the
  observed tails are particularly sensitive to location.

## What was measured

The [plan](fair-fit-plan.md) fixes the shapes, transforms, seeds, sample counts,
thresholds and decision rules. Each cap limits retained bytes. For the packed
fields this includes the object and its payload. For NanoVDB it includes the
whole buffer, grid pointer, accessor and cached trilinear sampler. The same
[grid builder and sampler](../src/apps/nanovdb_field.hpp) serve both studies.
The 244 size rows for the four untransformed development shapes matched the
[old sweep](nanovdb/sizes.csv) exactly.

- **Packed** uses the original depth-five tree. **Vertices** and **Gauss** use
  the [frozen sparse rule](sparse-precision-choice.md). Each leaf stores its own
  coefficients. All three use exact pruning on their own candidate trees.
- **Plain** uses signed distance samples. **Fitted** assigns a single value to
  each active voxel shared by incident cells. The [solver](../src/apps/fair_fit.hpp)
  minimizes squared error at the eight interior Gauss points of every cube with
  eight active corners. It applies the tensor-product mass matrix without forming
  a global dense matrix. It recomputes the residual and the objective from the
  quadrature errors, then rounds to float and converts to float or Fp8.
- Active voxels outside all complete cubes keep their samples. The signed
  background stays fixed. Transition cubes contribute no fitting terms.
  **Near** includes queries there and beyond the band. **Band** uses only
  uniform points with complete active stencils in every available grid.
  Its sample count varies with shape and cap. Error maxima are sample maxima.
- All lengths use the same units as the side-two domain. A jump is the absolute
  difference across a face centre at offsets of 1e−9. This includes coarse-to-fine
  interfaces. Each method has its own faces, so these distributions do not use
  identical locations. A sign change at that spacing can also be a true zero.
- The [mesh check](../src/apps/fair_probes.hpp) extracts indexed triangles on a
  129³ grid. It welds by intersected grid edge and uses only incidence for
  components, Euler characteristic and edge counts. This can bridge discontinuities
  or miss small defects. The ray test uses the actual query path, with the same
  fixed directions and step rule for every field. Depth statistics condition on
  hits in both fields. The matching rays can differ across methods.

[Raw cells, including no-fits](fair-fit/cells.csv) · [Size sweep](fair-fit/sizes.csv) ·
[Distance and surface controls](fair-fit/controls.csv) · [Paired results](fair-fit/pairs.csv) ·
[Surface results](fair-fit/health.csv)

## Reproduce

From the repository root, rebuild the tables directly from the three raw CSVs
with Python 3.11 or newer. Add `--check` to verify without writing.

```sh
python scripts/fair/fair_report.py
```

For a native replay use Linux, GCC 16.2.1 Release, Boost headers and the pinned
OpenVDB 13.0.0 headers. Set `WORK` to an empty scratch directory on disk.

```sh
export TMPDIR="$WORK"
git clone --depth 1 --branch v13.0.0 --filter=blob:none --sparse \
  https://github.com/AcademySoftwareFoundation/openvdb.git "$WORK/openvdb"
git -C "$WORK/openvdb" sparse-checkout set nanovdb/nanovdb
test "$(git -C "$WORK/openvdb" rev-parse HEAD)" = 7c03e1f084873cd1b3422c7ff7aec6ee681b3b38
NANO="$WORK/openvdb/nanovdb"
nice -n 19 cmake -S . -B "$WORK/build" -DSDF_WITH_CGAL=OFF \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_CXX_FLAGS=-march=x86-64-v3 -DSDF_NANOVDB_INCLUDE="$NANO"
nice -n 19 cmake --build "$WORK/build" -j2
nice -n 19 ctest --test-dir "$WORK/build" --output-on-failure
nice -n 19 python scripts/fair/fair_mutations.py "$WORK/build" "$NANO"
EXE="$WORK/build/sdf_fair_bench"
nice -n 19 python scripts/fair/fair_study.py dev "$WORK/dev" --exe "$EXE" --cpus 2 4
nice -n 19 python scripts/fair/fair_study.py final "$WORK/raw" --exe "$EXE" --cpus 2 4
python scripts/fair/fair_study.py collect "$WORK/raw" --output "$WORK/evidence"
for file in controls sizes cells; do
  cmp "$WORK/evidence/$file.csv" "docs/fair-fit/$file.csv"
done
```

The runner pins two independent jobs, each limited to 1,200 MiB address space.
It records independent build costs locally, excluding common samples and the
size sweep. The collector omits those files. The mutation test builds isolated
copies that sample one side twice, add edges to Euler characteristic and omit
fitted value writes. Each must fail its own check.

Query timing is deferred. On a quiet host set `LOCK` to the shared benchmark
lock file and run the following separately. It uses the published resolutions,
one CPU and twelve warm serial passes with alternating order. Busy attempts
are discarded when the one-minute load reaches 2.5. Checkpoints include the
binary digest, dataset, grid choices and CPU.

```sh
nice -n 19 python scripts/fair/fair_study.py final "$WORK/timing" \
  --exe "$EXE" --cpus 2 --timing --lock "$LOCK"
```
