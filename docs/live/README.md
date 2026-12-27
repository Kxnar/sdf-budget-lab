# Live page

Pick an object, drag the memory budget and compare the C++ solver with a plain 8-bit
grid under the same limit. The page opens on a thin ring at 8 KiB because thin parts
are where the solver helps.

Drag the object to rotate it, or focus it and use the arrow keys, Shift for larger steps
and Home to reset. In Compare, drag the divider or focus it and use Left, Right, Home or
End. Nothing moves by itself.

## Build and check

Use GCC with C++17, Emscripten 4.0.15, Node.js 22 or newer, `playwright-core@1.60.0`
and Chromium. Set `CHROMIUM` to the browser executable. On a headless Linux machine,
leave `DISPLAY` unset for SwiftShader. From the repository root run

```sh
bash scripts/live/build.sh build-live --check
```

The first argument is the output directory. Omit `--check` to build only the site.
Serve its `site/` directory over HTTP with the WebAssembly MIME type
`application/wasm`. The original [offline explorer](../demo/README.md) is included at
`explorer/`.

[The check](../../tests/live.cjs) runs the built page and worker in headless Chromium
beside a [native reference](../../tests/live_native.cpp) built from the same C++ sources.

- Every byte of both buffers matches the native build for the six objects and one mesh
  at 4, 8, 16, 32, 64 and 128 KiB.
- Neither buffer is larger than the budget at any of the 81 slider positions, for each
  object and the mesh. The grid is always the largest that fits.
- Both GPU decoders are read back at every measurement point and compared with the C++
  decoders. The limit is 0.000002 field units for float32 arithmetic.
- The errors and thin-part counts are recomputed in Node from native per-point values.
  They must also equal the [recorded measurements](../../tests/live_measurements.csv),
  within 1e-12 for errors and exactly for counts and bytes.
- The page is stepped through all 36 recorded cases and its text compared with that file.
  The fixed sentences about where the grid wins are tested against it too.
- For three objects, the ray walk is compared with 1,500 plain samples along each ray.
- Both layouts, keyboard control, imports, rejected files, the explorer and the fallback
  are exercised with reduced motion.

The native build also compares its training points with `sample_queries` from the library,
whose random distributions belong to the C++ standard library. This is why it needs GCC.

## What gets measured

[Scene](../../src/apps/live_scene.hpp) fits each object once, with the settings of the
[guarded study](../guarded.md): 32,768 training points, half of them near the surface
with noise 0.02, and up to 4,096 split cells per level to depth eight. Cells use the Gauss
fit with 8-bit samples. PrecisionDP builds its tables once and then finds the best choice
of cells for each budget. Only the random seed depends on the object.

The plain grid is the largest cube of 8-bit samples that fits, with one float32 minimum
and scale for the whole grid. Bytes count each packed buffer. They leave out solver
tables, texture padding, the GPU address index and the lowest sample per grid cell that
the ray walk uses.

| Measure | Points |
|:--|:--|
| Thin parts kept | 256 to 768 known points inside the thin parts. Counts those with a value below zero. |
| Error near the surface | Mean absolute error at 4,096 points within 0.02 of the surface |
| Error over the whole volume | Mean absolute error at 4,096 uniform points in the cube [−1, 1]³ |

The points are not used for fitting. The count does not check thickness, breaks between
points or extra pieces. There is one set of points per object.

In the recorded cases the grid has the lower whole-volume error in all 36 and the lower
near-surface error in 22. The solver keeps more of the thin parts in 8, the grid in 1, and
27 are equal. Results for the grid also depend on where its samples land. The ring lies at
z = 0, where a grid with an even number of samples per side has none.

## Drawing

The ray walk visits each cell on the ray and solves for the first value below zero, so it
does not step over thin parts. Normals average the field over 0.034 units. Cells are fitted
separately and can disagree where they meet. The steps, gaps and loose fragments this
causes are in the stored field and are drawn as they are.

## Files

| File | Role |
|:--|:--|
| `index.html`, `style.css` | Markup and looks |
| `app.js` | Connects the page to the parts below |
| `describe.js` | Sentences and number formats |
| `objects.js` | Object list, cameras, opening view and slider steps |
| `engine.js`, `worker.js`, `mesh.js` | Requests, the C++ worker and mesh parsing |
| `render.js`, `field.glsl`, `trace.glsl` | WebGL setup, the grid decoder and the ray walk |
| `codec.js`, `codec.glsl`, [`live_codec.hpp`](../../src/apps/live_codec.hpp) | The solver's leaf encoding |

To try another leaf encoding, replace the last three. The rest of the page only sees
bytes, a query and one trilinear cell at a time. Text about 20-byte cells in How it works
and the colour key of Cell cost would also need changing.

## Elements and states for styling

The scripts find elements by the ids and attributes here and use no class names. Move,
wrap or restyle them freely. An element with `data-value` can appear more than once or not
at all.

| Element | Notes |
|:--|:--|
| `#canvas` | Transparent background. It can be any size. Drag and arrow keys rotate. |
| `#stage` | Holds the canvas. Gets `aria-busy`. |
| `button[data-view]` | `compare`, `surface` or `cost`. Gets `aria-pressed`. |
| `#split`, `#divider` | Shown in Compare. `--divider` is set on `#split`. Both must span the canvas width. |
| `#legend` | Shown in Cell cost. Its colours come from `costColor` in `trace.glsl`. |
| `#budget` | Range input. `--filled` is set on it. |
| `[data-object]` | `ring`, `orbits`, `spring`, `gear`, `cube` or `knot`. Gets `aria-pressed`. |
| `#progress`, `#progressText` | Fitting progress |
| `#upload`, `#file`, `#error` | Import button, hidden input and rejection message |
| `#reset`, `#fallback` | Reset rotation, and the message without WebGL 2 |
| `[data-thin-only]` | Hidden for imports, which have no known thin parts |

`data-value` names: `headline`, `errors`, `name`, `budget`, `fit`, `allocate`,
`adaptive.cells`, `grid.side`, and `bytes`, `kept`, `near` and `volume` after `adaptive.`
or `grid.`. Bytes, thin parts and both errors must stay visible for both methods.
An element with `data-measure` gets `data-winner` set to `adaptive`, `grid` or `tie`.

The `html` element carries the state.

| Attribute | Values |
|:--|:--|
| `data-state` | `fitting`: first use of an object, 0.4 to 3 s, numbers show a dash. `updating`: a new budget, usually a few milliseconds, so avoid a visible change. `ready`. `unsupported`: controls are disabled. |
| `data-view` | `compare`, `surface` or `cost` |
| `data-dropping` | Present while a file is dragged over the page |

A rejected mesh shows `#error` and returns to the previous object.

## Geometry

The [ring](../../src/core/oracle.cpp) is the library torus with radius 0.55 and tube
radius 0.04. The [other five](../../src/apps/live_geometry.hpp) are formulas from this
project. The knot and spring use 192 capsule segments each. The gear, cube and orbits
combine simple fields and can differ from exact Euclidean distance at joins.

Imports stay in the worker. Use OBJ triangles or convex quads, or a single ASCII
or binary STL solid, up to 4 MiB, 60,000 OBJ vertices and 20,000 triangles.
The longest bounding-box side is rescaled to 1.65. The importer welds equal
positions, checks triangles, edge pairs and vertex links, then uses a bounding
volume hierarchy for nearest distance and ray parity for sign. It assumes a
closed, consistently oriented mesh without self-intersections. It does not
certify self-intersection freedom or repair invalid input.
