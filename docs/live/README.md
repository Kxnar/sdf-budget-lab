# Live page

Pick an object, drag the file size and compare the C++ solver with an 8-bit grid
under the same limit. The page opens on a drilled cube at 32 KiB.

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
  for six objects at 11 budgets. Bytes, counts, displayed numbers and comparison outcomes
  must match exactly. The absolute error tolerance is 1e-12 except for the refitted cubic
  grid on the ring at 4, 6 and 8 KiB. Differences in `hypot` between glibc 2.43 and 2.44
  affect that fit. The check bounds each difference separately, up to 4e-7 near the
  surface and 1e-6 across the volume.
- No payload is larger than its budget. The grid is always the largest that fits.
- The errors and point counts are recomputed in Node from values decoded by native C++.
  The refitted cubic grid is not in the files, so its numbers are only recorded.
- Both GPU decoders are read back at every measurement point and compared with the native
  ones. The limit is 0.000002 field units for float32 arithmetic.
- A mesh is fitted in the browser. Its payloads go through the same checks, and a native fit
  of the same mesh must give the same bytes at every budget.
- For three objects, both ray searches are compared with 1,500 plain samples along each ray.
- The page is stepped through all 66 recorded cases and its text compared with that file.
  The fixed sentences about where each method wins are tested against it too.
- The choice of picture size is tested with [simulated graphics cards](../../tests/live_pace.mjs)
  that need 5 to 3,000 ms for a sharp picture. A picture drawn in strips must equal one drawn at
  once.
- Both layouts, keyboard control, missing field files, imports, rejected files, cancelling,
  the explorer and the fallback are exercised with reduced motion.

The native decoder also compares its training points with `sample_queries` from the library,
whose random distributions belong to the C++ standard library. This is why it needs GCC.

## What gets measured

[Scene](../../src/apps/live_scene.hpp) fits each object once, from 131,072 training points, half
of them near the surface with noise 0.02. The solver divides space with an octree whose leaves are
bricks: blocks of 1 to 64 cells a side that share their corner samples, stored at 2 to 8 bits
each. A leaf can also be a plane alone, without samples, like 502 of the 1,387 in the cube at 32
KiB. For each budget the solver minimises the summed squared error of the leaves at the fitting
points. Each leaf is measured on its own there, before blending, so the error of the blended field
is not what it minimises. It splits up to 4,096 cells per level below depth four, for a mesh in
the browser too. The random seed depends on the object. The fitting points of a mesh are rounded
to float coordinates, because the logarithm in their noise can differ in the last bit between C++
libraries.

Near its faces a brick is blended with its neighbours, so the field has no steps. See the
[brick study](../brick-continuous.md).

The 8-bit grid is the largest cube of 8-bit samples that fits, with one float32 minimum and scale
for the whole grid. Its samples get the same least-squares fit as the samples in a brick. It is
read with trilinear interpolation. The plain grid has the same size and stores the original
shape's field at each sample point, rounded to 8 bits. Its numbers are in How it works. Bytes
count each packed buffer. They leave out solver tables, texture padding, the lowest sample per
grid cell and the GPU index of the bricks in reach of each place. That index takes 0.5 to 1.4 MiB
in the 66 saved cases, more than the fields themselves. It is made from the payload in a worker,
for every budget ahead of time, and every value is read from the payload.

| Measure | Points |
|:--|:--|
| Thin-part points still inside | 256 to 768 known points inside the thin parts. Counts those with a value below zero. |
| Error near the surface | Mean absolute error at 4,096 points within 0.02 of the surface. The large results show it as a percentage of the width of the cube, which is 2. |
| Error over the whole volume | Mean absolute error at 4,096 uniform points in the cube [−1, 1]³ |
| Separate pieces | Solid pieces on a lattice of 129 points per side, for the six objects only. Two inside points are joined if they are next to each other along an edge or diagonal of the lattice's tetrahedra. Hollows do not count, and a gap or fragment smaller than 1/64 of a unit can be missed. |

The points are not used for fitting. The count does not check thickness, breaks between
points or extra pieces. There is one set of points per object.

In the 66 recorded cases the solver has the lower near-surface error in all, by 49% at the
median, and the grid has the lower whole-volume error in 25. The solver keeps more of the
thin-part points in 6, the grid in 2 (the gear at 8 and 12 KiB), and the rest are equal. The
solver's number of pieces is closer to the original's in 7 cases, on the ring, the orbital
rings and the cube. The grid's is closer in 8, on the gear and the cube, where the solver
leaves loose pieces. The six objects were used while the bricks were being developed, so they
are not an independent test.

Points kept and pieces depend on how the grid is read as well as on its samples. Catmull-Rom
interpolation keeps more points and leaves fewer pieces. How it works gives those results from the
[brick study](../brick-continuous.md). The samples can also be fitted again for that reading. The
near-surface error of this refitted cubic grid has a row in the table for the 66 cases. The solver
is lower in 47 of them, by 28% at the median over all 66. That grid is lower in the other 19, all
at 32 KiB or less, among them the orbital rings at 8 KiB. The rows named `smooth` in
[live_measurements.csv](../../tests/live_measurements.csv) have its other measurements.

Results for the grid also depend on where its samples land. The orbital rings were measured
at 8 KiB in [12 moved and tilted positions](../../tests/live_positions.csv). The solver kept
all 768 points in each. The grid kept 428 to 768, and all of them in one position. The page
shows the rings turned by 30° about y, where the grid keeps 640. The median is 606, and 572
is equally close to it. The original has 4 pieces, and so has the solver in every position.
The refitted cubic grid also kept all 768 points, and its near-surface error was lower
than the solver's in all 12.

The cube was measured in the same way at 32 KiB, because the page opens with it. The solver had
the lower near-surface error than both grids in all 12 positions, and the lower whole-volume
error in 11. In the page's own position, the first row, the trilinear grid is lower by 1%. It left
more than one piece in 5 positions, the refitted cubic grid in 1 and the solver in 2. The page's
position is one of four where the trilinear grid left 9 pieces, the most of all. To make the rows
again, run

```sh
build-live/live_fields positions orbits 0 1 2 3 4 5 6 7 8 9 10 11
build-live/live_fields positions cube 0 1 2 3 4 5 6 7 8 9 10 11
```

## Drawing

Both methods look for the first value below zero on each ray by solving for it in one piece of the
ray after another, without sample steps. In the grid, the value along a ray is a cubic in each
cell. Where bricks are blended, the sign of the field is that of a sum of weight times value.
Between two bends in the weights that sum is a polynomial of degree six. It is written in
Bernstein form, where a curve lies between its lowest and highest coefficient. A piece whose
coefficients are all positive has no crossing. Others are halved until the signs settle where the
first crossing is. The search has limits. If a part is still open below 1/1000 of its piece, or
after 64 steps, its start counts as the hit. Values are float32, and lookups are made 0.00001
units beyond each boundary. The check compares sampled rays, which does not prove that no ray can
miss. Rays skip the parts of the index where every brick in reach is positive.

A single query near the surface took 4.5 to 6.6 times as long as on the refitted cubic grid. These
are medians over 20 shapes at 8, 32 and 128 KiB in the [brick
study](../brick-continuous.md#after-the-final-test). Drawing costs more too. On a laptop's
integrated Radeon graphics, a full frame of the solver's field at 1562 by 1000 pixels took 55 to
95 ms, and the grid's 11 to 17 ms.

[pace.js](pace.js) chooses the size of the picture from measured times. While something moves,
it draws as many pixels as fit into about 30 frames a second. Then it draws the picture again
at twice the width until it is sharp, in short strips and out of sight. A new
request stops this after the strips under way. Work is handed over slightly early, because
many graphics cards lower their clock when they are idle between frames.

Add `?slow=16` to the address to draw everything 16 times over, which shows what a slower
graphics card gets. On that laptop, with four other busy processes, dragging the orbital rings
at 8 KiB gave

| Address | While dragging | Frames a second | Sharp after letting go |
|:--|:--|--:|--:|
| plain | 1043 by 701 or more | 39 to 42 | 0.4 s |
| `?slow=4` | about 450 by 300 | 38 | 1.0 s |
| `?slow=16` | about 170 by 115 | 36 | 2.2 s |

The last column includes 0.2 s before the page starts to sharpen.

Normals average the field over 0.026 units. Sharp edges can look uneven and loose
fragments can remain. They are in the stored field and are drawn as they are.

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
| `render.js`, `pace.js`, `trace.glsl` | WebGL setup, picture size and shading |
| `grid.js`, `grid.glsl`, [`live_grid.hpp`](../../src/apps/live_grid.hpp) | The 8-bit grid and how it is read |
| `tables.js`, `tables-worker.js` | Make the GPU index for every budget in a worker |
| `codec.js`, `codec.glsl`, [`live_codec.hpp`](../../src/apps/live_codec.hpp) | The solver's leaf encoding |

A field file is a four-byte little-endian header length, a JSON list with one record per
budget, and then each budget's two payloads. The records hold sizes and measurements for the
solver, the grid and the plain grid. The worker returns the same records for a mesh.

To change the leaf encoding or the grid, replace the three files in its row. The rest of the
page only sees bytes, a query and a ray search. Then run the check. It writes new
measurements to `live_measurements.csv` in the output directory, to be copied to `tests/` if
the change is intended, and it names any fixed sentence on the page that is no longer true.

## Elements and states for styling

The scripts find elements by the ids and attributes here and use no class names. Move,
wrap or restyle them freely. An element with `data-value` can appear more than once or not
at all.

| Element | Notes |
|:--|:--|
| `#canvas` | Transparent background. It can be any size. Drag and arrow keys rotate. `data-detail` is `sharp`, or the size of the picture on screen while it is coarser. |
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
`grid.` or `plain.`. `thinParts` is a sentence about the points kept. For the cube at 32 KiB it
is about the 12 positions instead. It also says when the refitted cubic grid has the lowest
near-surface error. `grid.smooth` is the
near-surface error of the grid fitted for Catmull-Rom as a percentage of the box width, with
`data-measure="smooth"`. Only the six objects have it.

`original.pieces`, `adaptive.pieces` and `grid.pieces` are only set for the six objects. Put
them inside `data-source="built-in"`. With `data-measure="pieces"` the method whose count is
closer to the original's is ahead.

For one large result per method, use `adaptive.lead` and `grid.lead`, with `lead.unit` beside the
number and `adaptive.leadNote` and `grid.leadNote` below it. They show the error near the surface
as a percentage of the box width, for every object and budget. Bytes, both errors, thin-part
points and pieces must stay visible for the solver and the grid. An element with `data-measure`
set to `kept`, `pieces`, `near`, `smooth`, `volume` or `lead` gets `data-winner` set to
`adaptive`, `grid` or `tie`. Give both winners the same emphasis.

The `html` element carries the state.

| Attribute | Values |
|:--|:--|
| `data-state` | `loading`: fetching a field file of 0.9 MB. The last object stays on screen. `fitting`: an import, about 10 seconds for 1,000 triangles and longer for more, numbers show a dash. `updating`: a new budget, instant for the six objects and up to a few seconds for an import that has just been fitted. `ready`. `failed`: the first field file did not load. `unsupported`: controls are disabled. |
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
