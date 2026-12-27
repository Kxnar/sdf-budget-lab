# Live field

Drag the budget or use its arrow keys. Drag the object to rotate it. With the canvas
focused, use the arrow keys, Shift for larger steps and Home to reset. In Compare,
focus the divider and use Left, Right, Home or End. Nothing rotates automatically.

## Build and check

Use a C++17 compiler, Emscripten 4.0.15, Node.js 22 or newer, `playwright-core@1.60.0`
and Chromium. Set `CHROMIUM` to the browser executable. On a headless Linux machine,
leave `DISPLAY` unset for SwiftShader. From the repository root run

```sh
bash scripts/live/build.sh build-live --check
```

The first argument is the output directory. Omit `--check` to build only the site.
Serve its `site/` directory over HTTP with the WebAssembly MIME type
`application/wasm`. Pages publishes this directory, including the original
[offline explorer](../demo/README.md) at `explorer/`. No models or fields are
downloaded by the live solver.

[The check](../../tests/live.cjs) runs the production worker in headless Chromium
and a [native reference](../../tests/live_native.cpp) built from the same C++ sources.

- On each of five shapes at 4, 32, 64 and 256 KiB it compares every packed byte,
  including all branch addresses, leaf tags and coefficients, and every grid byte.
- It checks the two buffer lengths under all 97 slider caps on each shape. Browser
  interactions compare the displayed counts with the transferred buffers and the cap.
- It reads back the production GLSL decoders at 4,096 points per shape and cap in the
  four-cap comparison. The absolute tolerance against native C++ is 0.000002 field
  units for float32 arithmetic. This tests field values, not ray hit decisions.
- Node recomputes both mean absolute errors from the native per-point distances
  within 1e-12. The UI check also verifies five-place rounding.
- It exercises the desktop and phone layouts with reduced motion, the slider,
  keyboard rotation, divider, local file parsing, error handling and fallback.

## What gets measured

[Scene](../../src/apps/live_scene.hpp) draws 131,072 uniform points in the cube
[−1, 1]³. Fitting keeps every 32nd point and every point within 0.055 of zero.
The [precision tree](../../src/core/precision.cpp) goes to depth five and refines
up to 768 cells at depth six. PrecisionDP builds its tables once per loaded shape
with 8-bit leaves, minimising squared fitting error over the available prunings.
Changing the cap recovers a pruning and packs it. The displayed time covers those
two calls only. A float32 uniform grid is rebuilt when its resolution changes.

Both methods receive the same byte limit. Each reports its own unpadded payload
length. Neither can use a fraction of a split or a fraction of a grid layer. This
differs from study budgets that also count an ABI-dependent C++ wrapper. The
solver tables, grid dimensions, common domain, texture alignment, GPU address
index and other runtime storage are outside the payloads.

Cell cost shows a level-three region's subtree bytes, including its descriptor.
Each split adds 144 bytes. A leaf above level three costs 20 bytes. Lines trace
the actual leaves. The shader reads packed coefficients through a 32³ address
index and follows any further branch in the buffer. The ray marcher uses a
0.0006 hit threshold and at most 100 steps. Seams, missing parts and false hits
are possible. The preview uses fewer pixels, shadow samples and bisection steps while dragging.

Evaluation uses the next 4,096 uniform points, independent of allocation. The
reported error is the mean absolute difference from the source field in cube
units. A grid can have lower error over the volume even if thin features disappear.

## Geometry

The [five formulas](../../src/apps/live_geometry.hpp) are part of this project.
The knot and spring use 192 capsule segments each. The gear, cube and orbits
combine simple fields. These formulas define the reference values and can differ
from exact Euclidean distance at joins.

Imports stay in the worker. Use OBJ triangles or convex quads, or a single ASCII
or binary STL solid, up to 4 MiB, 60,000 OBJ vertices and 20,000 triangles.
The longest bounding-box side is rescaled to 1.65. The importer welds equal
positions, checks triangles, edge pairs and vertex links, then uses a bounding
volume hierarchy for nearest distance and ray parity for sign. It assumes a
closed, consistently oriented mesh without self-intersections. It does not
certify self-intersection freedom or repair invalid input.
