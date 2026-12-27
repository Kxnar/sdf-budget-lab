# Field explorer

Open [index.html](index.html) directly in a browser with the files in this directory together.
No server, build or network connection is needed. Drag either shape or focus the canvas
and use the arrow keys. Hold Shift for larger steps. Turn off **Mark errors** to see
the compressed shape by itself. Without WebGL 2 or workers the explorer opens **Slices**.

## What the 3D view counts

Each pixel in a 480 × 320 view sends one orthographic ray through the true shape
and the compressed field. The two views share the same rays. During a drag the
preview uses 144 × 96 rays. The displayed counts always belong to the rendered
frame. Red marks a miss, yellow a false hit. The shader expands marks by one
pixel at full resolution without counting neighbours as errors.

The [worker](trace.js) reads the original little-endian float32 grid or packed
octree payload. Its step is 0.8 times the current distance, starting at entry to
the domain. It stops on a value ≤ 1e−5, domain exit or 2,048 samples. The
analytic reference uses 1e−10 and 32,768 samples. WebGL shades normals estimated
from the fields at those hits. The mesh label is independent. The [exporter](../../src/apps/ray_export.cpp)
runs marching tetrahedra on 129³ nodes, checking for one component, Euler
characteristic zero and no open or nonmanifold edges.

- **Washer** uses draw 5 and fitting seed 912716 from the [guarded study](../guarded-plan.md).
  We picked 32 KiB and 28° azimuth, 25° elevation for visible edge misses.
  This cap is below the study range. **Typical view** is the median by miss
  count among nine views of the 384 KiB guarded washer. For i = 0…8 use
  azimuth 40i° and elevation 10(i+1)°, with the same −12° roll. The median
  was 1,410 misses at 200°, 60°. This is a camera comparison on one field.
  The [246 and 38 study misses](../guarded.md) came from different rays,
  over twelve shapes, four budgets and two encodings.
- **Thin ring** uses the axis-aligned torus from the slices. At 32 KiB
  the 20³ grid has no negative samples. At 96 KiB the 29³ grid recovers
  a connected ring. Both sparse options use 32,768 fitting points, half
  near the surface with noise 0.02, seed 0 for the ring. The three data
  scripts store the raw payloads as base64 so local files work offline.
  Only the small washer script loads on opening, after the controls paint.

## Regenerate and check the rays

Use the [build dependencies](../../README.md#run-the-ring-experiment) and
Node.js with Playwright and Chromium. Set `CHROMIUM` for an alternate executable.
The browser test runs headless and offline. Its native comparison rebuilds
the fields and passes the browser camera vectors to C++ for the same rays.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF
cmake --build build --target sdf_ray_export --parallel 2
python scripts/core/ray_assets.py build/sdf_ray_export --check
SDF_RAY_EXPORT_EXE="$PWD/build/sdf_ray_export" node --test tests/test_rays.cjs
```

On Linux x86-64 with GCC 16.2.1 and headless Chromium, all 1,585,152 hit
decisions agreed across 792,576 ray pairs. The largest absolute depth
difference among 394,561 matched hits was 2.67e−15 or less. This covers all
29 fields at 96 × 64 from a second angle plus the opening and typical views
and the 32 and 96 KiB ring grids at full resolution. Other angles and browsers
can differ near tangencies. Omit `--check` to write regenerated data.

## Slice view

Select **Adaptive · MSE + sign** at 32 KiB, then **Packed · 8-bit** and turn on
**Show cells**. Tab to the plots and use the arrow keys to inspect a point.

### Regenerate

From the repository root with the [build dependencies](../../README.md#run-the-ring-experiment),

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF
cmake --build build --target sdf_demo_export sdf_bench --parallel 2
./build/sdf_demo_export > build/fields.js && cp build/fields.js docs/demo/fields.js
```

The [exporter](../../src/apps/demo_export.cpp) uses the axis-aligned analytic shapes and
sampling settings of `sdf_bench` with feature 0.04. Each fit uses 8,192 points, half near
the surface (seed 0). Volume and near-surface scores use independent sets of 8,192 points
(seeds 10000 and 20000). The adaptive depth limit is 10 and the sign penalty is 0 or 0.0025.
Packed fields use these same shapes and samples with a depth-five precision tree, one encoding
per fit. This is a separate comparison from the shifted shapes in the precision study.

At z = 0 each cell is bilinear. A row `[i, j, n, a, b, c, d]` covers a square of side 2/n
starting at (−1 + 2i/n, −1 + 2j/n). The four distances run in x-fastest order, rounded to
ten significant digits. The browser compares these with the analytic cross-section.
Metrics and byte counts come from the full native fields. The feature scores cover only the
named inside or outside probes. Perfect scores do not establish topology.

### Check

Run this **before** replacing the saved data to check for drift. Exact regeneration assumes
the same toolchain (Linux x86-64, GCC 16.2.1, libstdc++). Standard library random distributions,
floating-point evaluation and object sizes can vary.

```sh
SDF_DEMO_EXPORT_EXE="$PWD/build/sdf_demo_export" \
    python -m unittest discover -s tests -p test_demo.py
```

The test checks coverage and probe counts for both saved and regenerated fields. On the
fixture toolchain it also checks the export byte for byte. On every platform it compares the
regenerated grid and adaptive metrics and slices with the same build of `sdf_bench`. For the optional offline interaction test, use Node.js with
Playwright and Chromium available. Set `CHROMIUM` to use a specific executable.

```sh
node --test tests/test_demo.cjs
```
