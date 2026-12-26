# Field explorer

Open [index.html](index.html) directly in a browser with the files in this directory together.
No server, build or network connection is needed. Select **Adaptive · MSE + sign** at 32 KiB,
then switch to **Packed · 8-bit** and turn on **Show cells**. Tab to the plots and use the
arrow keys to inspect a point. Hold Shift for larger steps.

## Regenerate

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

## Check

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
