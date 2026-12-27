# Live page

Pick an object, drag the memory budget and compare the C++ solver with an 8-bit grid
under the same limit. The page opens on three thin rings at 8 KiB because thin parts are
where the solver helps most.

The fields for the six objects were computed beforehand by the native C++ solver. The page
loads them and does no fitting for them. Your own mesh is fitted in the browser by the same
code, compiled to WebAssembly.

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

The build makes the field files with [live_fields](../../src/apps/live_fields.cpp), which
takes about a minute. An ordinary build keeps them while that program is unchanged. They are
not in Git.

[The check](../../tests/live.cjs) makes the field files again and runs the built page in
headless Chromium beside a [native decoder](../../tests/live_native.cpp).

- Every payload matches the hash in the [recorded measurements](../../tests/live_measurements.csv),
  for six objects at 11 budgets. Bytes and counts match exactly and errors within 1e-12.
- No payload is larger than its budget. The grid is always the largest that fits.
- The errors and point counts are recomputed in Node from values decoded by native C++.
- Both GPU decoders are read back at every measurement point and compared with the native
  ones. The limit is 0.000002 field units for float32 arithmetic.
- A mesh is fitted in the browser. Its payloads go through the same checks, decoded natively.
  They are not compared with a native fit of the same mesh, because two leaf layouts of
  equal size and loss can come out in a different order from another C++ library.
- For three objects, the ray walk is compared with 1,500 plain samples along each ray.
- The page is stepped through all 66 recorded cases and its text compared with that file.
  The fixed sentences about where each method wins are tested against it too.
- Both layouts, keyboard control, missing field files, imports, rejected files, cancelling,
  the explorer and the fallback are exercised with reduced motion.

The native decoder also compares its training points with `sample_queries` from the library,
whose random distributions belong to the C++ standard library. This is why it needs GCC.

## What gets measured

[Scene](../../src/apps/live_scene.hpp) fits each object once, from 131,072 training points,
half of them near the surface with noise 0.02. The solver divides space with an octree whose
leaves are bricks: blocks of 1 to 64 cells a side that share their corner samples, stored at
2 to 8 bits each. It measures many possible bricks and then finds the best set for each
budget. The random seed depends on the object. A mesh in the browser splits up to 1,024 cells
per level below depth four. The six objects split up to 4,096.

The 8-bit grid is the largest cube of 8-bit samples that fits, with one float32 minimum and
scale for the whole grid. Its samples get the same least-squares fit as the samples in a
brick. The plain grid has the same size and stores the exact distance at each sample point,
rounded to 8 bits. Its numbers are in How it works. Bytes count each packed buffer. They
leave out solver tables, texture padding, the GPU address index and the lowest sample per
grid cell that the ray walk uses.

| Measure | Points |
|:--|:--|
| Thin-part points still inside | 256 to 768 known points inside the thin parts. Counts those with a value below zero. |
| Error near the surface | Mean absolute error at 4,096 points within 0.02 of the surface |
| Error over the whole volume | Mean absolute error at 4,096 uniform points in the cube [−1, 1]³ |
| Separate pieces | Solid pieces on a lattice of 129 points per side, for the six objects only. Two inside points are joined if they are next to each other along an edge or diagonal of the lattice's tetrahedra. Hollows do not count, and a gap or fragment smaller than 1/64 of a unit can be missed. |

The points are not used for fitting. The count does not check thickness, breaks between
points or extra pieces. There is one set of points per object.

In the 66 recorded cases the solver has the lower near-surface error in all, and the grid
has the lower whole-volume error in 24. The solver keeps more of the thin-part points in 6,
the grid in 2 (the gear at 8 and 12 KiB), and the rest are equal. The solver's number of
pieces is closer to the original's in 5 cases, on the ring and the orbital rings. The grid's
is closer in 16, on the gear and the cube, where the solver leaves loose pieces. The six
objects were used while the bricks were being developed, so they are not an independent
test.

Results for the grid also depend on where its samples land. The orbital rings were measured
at 8 KiB in [12 moved and tilted positions](../../tests/live_positions.csv). The solver kept
all 768 points in each. The grid kept 428 to 768, and all of them in one position. The page
shows the rings turned by 30° about y, where the grid keeps 640. The median is 606, and 572
is equally close to it. The original has 4 pieces. The solver has 4 in ten positions
and 6 in two, so it can leave small loose pieces. To make those rows again, run

```sh
build-live/live_fields positions 0 1 2 3 4 5 6 7 8 9 10 11
```

## Drawing

The ray walk visits each cell on the ray and solves for the first value below zero, so it
does not step over thin parts. Normals average the field over 0.034 units. Bricks are fitted
separately and can disagree where they meet. The steps, gaps and loose fragments this
causes are in the stored field and are drawn as they are.

Cell cost outlines the bricks and colours each of 512 equal regions of the cube by the bytes
stored for it. A brick that covers several regions is shared out evenly between them. Branches
above the regions are left out.

## Files

| File | Role |
|:--|:--|
| `index.html`, `style.css` | Markup and looks |
| `app.js` | Connects the page to the parts below |
| `describe.js` | Sentences and number formats |
| `objects.js` | Object list, cameras, opening view and slider stops |
| `engine.js`, `fields.js` | Finds the result for an object and budget. Reads field files. |
| `worker.js`, `mesh.js` | Fits an imported mesh with the C++ code. Reads OBJ and STL. |
| `render.js`, `field.glsl`, `trace.glsl` | WebGL setup, the grid decoder and the ray walk |
| `codec.js`, `codec.glsl`, [`live_codec.hpp`](../../src/apps/live_codec.hpp) | The solver's leaf encoding |

A field file is a four-byte little-endian header length, a JSON list with one record per
budget, and then each budget's two payloads. The records hold sizes and measurements for the
solver, the grid and the plain grid. The worker returns the same records for a mesh.

To change the leaf encoding, replace the last three files in the table. The rest of the page
only sees bytes, a query and one trilinear cell at a time. Then run the check. It writes new
measurements to `live_measurements.csv` in the output directory, to be copied to `tests/` if
the change is intended, and it names any fixed sentence on the page that is no longer true.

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
| `#fitting` | Holds the next three. Shown while loading or fitting. |
| `#progress`, `#progressText`, `#cancel` | Fitting progress and its cancel button. Only the text is shown while loading. |
| `#upload`, `#file`, `#error` | Import button, hidden input and message for a rejected mesh or missing file |
| `#reset`, `#fallback` | Reset rotation, and the message without WebGL 2 |
| `[data-thin-only]` | Hidden for imports, which have no known thin parts |
| `[data-source]` | `built-in` or `import`. Shown only for that kind of object. The page must say that the built-in fields were computed beforehand. |

`data-value` names: `headline`, `errors`, `name`, `budget`, `adaptive.leaves`, `grid.side`,
`fit` and `solve` for imports, and `bytes`, `kept`, `near` and `volume` after `adaptive.`,
`grid.` or `plain.`.

`original.pieces`, `adaptive.pieces` and `grid.pieces` are only set for the six objects. Put
them inside `data-source="built-in"`. With `data-measure="pieces"` the method whose count is
closer to the original's is ahead.

For one large result per method, use `adaptive.lead` and `grid.lead`, with `lead.unit`
beside the number and `adaptive.leadNote` and `grid.leadNote` below it. They show the
percentage of thin-part points still inside. When both methods keep every point, or an
import has none to count, they show the error near the surface and `lead.unit` is empty. The
page does not use these names yet. Bytes, thin-part points and both errors must stay visible
for the solver and the grid. An element with `data-measure` set to `kept`, `pieces`, `near`,
`volume` or `lead` gets `data-winner` set to `adaptive`, `grid` or `tie`.

The `html` element carries the state.

| Attribute | Values |
|:--|:--|
| `data-state` | `loading`: fetching a field file of 0.9 MB. The last object stays on screen. `fitting`: an import, about half a minute for 1,000 triangles and longer for more, numbers show a dash. `updating`: a new budget, instant for the six objects and up to a few seconds for an import that has just been fitted. `ready`. `failed`: the first field file did not load. `unsupported`: controls are disabled. |
| `data-lead` | `kept` or `near`: what the large results show |
| `data-view` | `compare`, `surface` or `cost` |
| `data-dropping` | Present while a file is dragged over the page |

A rejected mesh or a missing file shows `#error` and returns to the previous object. Cancel
goes back without a message.

## Geometry

The [ring](../../src/core/oracle.cpp) is the library torus with radius 0.55 and tube
radius 0.04. The [other five](../../src/apps/live_geometry.hpp) are formulas from this
project. The knot and spring use 192 capsule segments each. The gear, cube and orbits
combine simple fields and can differ from exact Euclidean distance at joins.

Imports stay in their own worker. Use OBJ triangles or convex quads, or a single ASCII
or binary STL solid, up to 4 MiB, 60,000 OBJ vertices and 20,000 triangles.
The longest bounding-box side is rescaled to 1.65. The importer welds equal
positions, checks triangles, edge pairs and vertex links, then uses a bounding
volume hierarchy for nearest distance and ray parity for sign. It assumes a
closed, consistently oriented mesh without self-intersections. It does not
certify self-intersection freedom or repair invalid input.
