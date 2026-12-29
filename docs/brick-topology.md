# Preserving the topology of a sampled surface

The 128³ [streaming mesher](brick-meshing.md) reproduced the old output
exactly. Seven of those 18 meshes still differed from the source meshed
on the same grid. A small list of sign corrections brought that count
to **zero** within the original 8, 32 and 128 KiB limits. Doubling the
resolution of the uncorrected field left **six** discrepancies.

This is an **encoding option** for a known output resolution. It needs
access to the original shape during encoding. It cannot recover detail
from an existing payload alone, and it preserves sampling artifacts too.

## Where the differences come from

Each pair below is **component count, total Euler characteristic**.
The actual check compares sorted per-component Euler characteristics
and requires closed manifolds. All seven corrected meshes match the
source at 128. The other eleven matched already and used no sign flips.

| Shape | KiB | Plain 128 | Source 128 | Plain 256 | Source 256 | Edits | Patch bytes |
|---|---:|---:|---:|---:|---:|---:|---:|
| Knot | 8 | 3, −14 | 5, −16 | 3, −12 | 10, −22 | 57 | 96 |
| Knot | 32 | 3, −14 | 5, −16 | 5, −16 | 10, −22 | 20 | 48 |
| Knot | 128 | 12, −2 | 5, −16 | 15, −6 | 10, −22 | 25 | 52 |
| Gear | 32 | 1, −16 | 1, −12 | 1, −12 | 1, −12 | 2 | 12 |
| Drilled cube | 8 | 1, −146 | 1, −160 | 4, −120 | 1, −160 | 92 | 185 |
| Drilled cube | 32 | 1, −168 | 1, −160 | 1, −168 | 1, −160 | 6 | 20 |
| Drilled cube | 128 | 14, −152 | 1, −160 | 8, −148 | 1, −160 | 26 | 65 |

* **Sampling.** Only the source knot changed signature between 128 and
  256. The [source](../src/apps/live_geometry.hpp) is a union of capsules.
  Its sampled boundary has five components at 128 and ten at 256.
  Matching five does not resolve what happens between lattice sites.
* **Triangulation alone.** In a [separate check](brick-topology/diagonals.csv)
  we kept every sign fixed and [reflected the grid](../src/apps/brick_diagonals.cpp)
  to try all four body diagonals. At 128 cells the uncompressed knot had
  five components on the default and y-reflected splits, three on x and z.
  The other source signatures stayed fixed. The original seven discrepancies
  survived every split. The x reflection also broke the 128 KiB gear.
  A patch targets the specific six-tetrahedron convention used to encode it.
* **Compression.** At fixed resolution and tetrahedra, the signs determine
  mesh connectivity. The magnitudes move the crossings along the edges.
  Correcting every sign reproduced the source signature in every case.
  Keeping the reduced field but omitting the patch left the same seven
  failures. The changes therefore came from the sign edits.
* **Interaction.** At 256, the gear recovered while the cube still differed
  at all budgets. For the 128 KiB cube the component count fell from 14 to
  eight, still far from one. A denser grid also resolves small errors in
  the stored field. These tests do not isolate quantisation from fitting
  or blending, or prove convergence at either resolution.

## The local test

The [encoder](../src/core/brick_topology.cpp) starts with source signs.
It visits disagreements in x-fastest order. For each one it tries to
adopt the compressed sign while preserving the current surface.

An interior lattice point has 14 neighbours along the positive and negative
nonempty subsets of the axes. The 24 triangles opposite it in incident
tetrahedra form a sphere, called the link. Test whether the negative vertices
are nonempty and connected along link edges, and likewise for the positive
vertices. Exact zeros count as positive, as in the original extractor.

The piecewise-linear argument has three steps.

1. On each link triangle each sign region connects to its corners of that
   sign. The edge test therefore counts the connected regions of each sign.
2. The zero contours are disjoint loops. On a sphere, both signs form one
   connected region each exactly when there is one loop. It bounds two disks.
3. Along a ray from the centre to the link, linear interpolation crosses
   zero once if the endpoint has the opposite sign. The surface inside the
   incident tetrahedra is a disk over that side of the link. Changing the
   centre sign replaces this disk by another with the same boundary.

Each accepted edit updates the signs **before** testing the next. Rejected
edits may become safe later. Four sweeps bound the work. Stopping early can
cost extra bytes, and the method does not minimise patch size. All boundary
disagreements stay in the patch because their links are not spheres.

The remaining indices toggle the compressed signs at decode time.
Unchanged signs retain the field magnitudes, as do toggled nonzero values.
A toggled zero becomes the negative of the usual positive perturbation.
Only the mesh changes. Queries and vertex shading gradients still come from
the unpatched field. Floating-point degeneracies remain possible.

## Use

```cpp
#include "sdf/brick_topology.hpp"

// At encoding, reuse this target for any number of brick allocations.
sdf::BrickSignTarget target(source, 128, field.domain());
const auto patch = target.encode(field);
if (field.payload_bytes() + patch.size() > cap) {
    throw std::length_error("Refit the field with a smaller allowance");
}

// At decode, supply just the matching field, its domain and the patch bytes.
sdf::BrickReader reader{std::move(field)};
auto result = sdf::extract_brick_surface(reader, sdf::BrickSignPatch(patch));
```

The [benchmark](../src/apps/brick_topology.cpp) shows how to retry the
allocation. The patch starts with little-endian 16-bit cells and a 32-bit
edit count. Each unsigned base-128 integer skips unchanged nodes since
the previous edit, starting at node zero. Put this self-delimiting record
before the brick bytes or store the two separately. The parser expects
exactly the patch bytes. It checks the format and bounds, but cannot
tell whether the caller supplied the right field. Use the same domain,
payload and floating-point decoding at both ends.

The encoder keeps one byte per source node, a mutable copy for the local
test, four bytes per pending index before vector slack, a scratch slice
and the usual lattice plan. Decoder storage beyond the encoded patch is
one 32-bit index per edit plus vector and object overhead. No volume of
source values is retained by the decoder.

## Results

[Forward run](brick-topology/run-1.csv). Matches and fits are counts out
of 18. The other columns are medians over cases, including over-budget
controls. Each extraction time is the median of six rounds for a case
before taking the median across cases.

| Method | Matches | Fits | Patch bytes | Vertex error | Probe error | Normal error | Mesh ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| plain | 11 | 18 | 0 | 0.001068 | 0.000966 | 5.53° | 75.40 |
| fine | 12 | 18 | 0 | 0.001087 | 0.001028 | 5.74° | 515.39 |
| reduced | 11 | 18 | 0 | 0.001072 | 0.000967 | 5.54° | 65.97 |
| all | 18 | 0 | 2437.5 | 0.000954 | 0.000885 | 5.53° | 67.32 |
| refit | 18 | 13 | 2657 | 0.001115 | 0.001043 | 6.14° | 68.54 |
| topology | 18 | 18 | 6 | 0.001072 | 0.000967 | 5.54° | 63.50 |

* **plain** and **fine** use the full allowance at 128 and 256 respectively.
  Both are checked against the source at their own resolution.
* **reduced** uses the field allocated for the topology method, omitting
  its patch. **all** uses that same field and toggles every wrong sign.
* **refit** gives the all-sign control its own budget retries.
  **topology** uses the local disk test and the same retry rule.

The topology patches used **544 bytes** across the 18 cases, compared with
83,108 for all incorrect signs on the same fields. There were 228 edits
out of 68,677 disagreements. Eleven patches contained just the six-byte
header. Among the seven nonempty patches the median was 52 bytes.

The all-sign refit exceeded five 8 KiB caps, fitting only the ring at
that budget. Where both fit, it had lower mean vertex error in **11 of 13**
cases and lower mean probe error in **8 of 13**. Its median paired vertex
error was 4.76% lower. Storing more signs can be worthwhile if geometry
matters more than the extra encoding work. The doubling rule does not
prove that an over-budget case could never fit with another allocation.

### Geometric cost

The domain is two units wide. Vertex error is mean absolute source field
value over output vertices. It weights denser triangulations more heavily
and need not be Euclidean distance. Probe error is mean nearest-triangle
distance from 4,096 independently drawn source surface points per shape,
using the [demo BVH](../src/apps/live_geometry.hpp) and seed 570281 plus
shape ID. Neither measures a worst-case bound.

Relative to plain 128, **topology** raised median paired vertex error
by 0.14% and probe error by 0.20%. Vertex error increased in 11 cases
(worst +1.56%, 8 KiB orbits), probe error in 12 (worst +2.97%, 8 KiB gear).
The maximum absolute source value rose in three cases, most in relative
terms on the 32 KiB spring (+19.6%). The worst sampled probe distance
rose in two cases. On the 8 KiB cube it went from 0.0371 to **0.0508**.
The reduced field alone reached 0.0812 there. Even an empty patch can
affect geometry because we reserve space before solving.

Normal error is the median angle to a central-difference gradient of the
source at step 2⁻²⁰. It increased in 12 cases, by up to 0.315° on the
8 KiB cube. No normals were undefined. The number of triangles facing
against the sum of their three shading normals rose from 5,375 of
4,382,156 to 6,016 of 4,382,032. Preserving connectivity does not ensure
smooth shading.

### Time and memory

In the forward and [reverse](brick-topology/run-2.csv) runs the patched
mesh took 63.50 and 61.20 ms. **Paired** time ratios to plain 128 were
1.000 and 0.999. It was slower in nine cases and eight respectively.
At 256 the uncorrected path took 7.46× and 7.55× the plain 128 time.
The raw medians in the table can move with load and case mix. We use
the median of six within-round ratios per case, then the median over
18 cases. There is no measurable overall extraction speedup here.

The cost moves to encoding. Median times in milliseconds follow.
Preparation includes generating the training set and preparing the
solver. Each target is sampled once per shape, with **2,146,689 extra
source queries**. Allocation and encoding times are per budget and sum
over all attempts, including discarded ones.

| Operation | Forward | Reverse |
|---|---:|---:|
| Shared solver preparation | 1918.32 | 1863.58 |
| Sampling the source signs | 65.55 | 70.23 |
| Plain allocation | 12.28 | 13.74 |
| Topology allocation | 10.47 | 10.13 |
| Topology patch encoding | 32.64 | 34.63 |
| Topology allocation and encoding together | 48.93 | 44.84 |
| All-sign refit allocation and encoding together | 262.96 | 270.24 |

The shared solver caches fits. Allocations always run plain first, then
topology and finally the all-sign retries. These single observations per
case are indicative, without a cold-start guarantee. The two complete
benchmark processes peaked below 570 MiB each, including the solver,
both resolutions, independent topology checks and distance BVHs.

Extraction starts with an indexed reader and includes parsing the patch,
building the lattice plan, marching, computing shading normals and
releasing scratch space. It excludes reader construction, checking the
result and destroying the output. After one untimed extraction per method,
the six timing orders balance each position and every ordered adjacent
pair. Run two reverses case order and each timing order. All non-timing
columns agreed across the two runs.

## [Protocol fixed before the experiment](https://github.com/Kxnar/sdf-budget-lab/commit/d8ed2f7)

Target the source sampled at **128 cells per axis**, with the existing six
tetrahedra per cube and exact zeros outside. A match requires a closed
manifold and the same sorted list of Euler characteristics by component.
This tests the sampled mesh. It cannot establish the topology of the
continuous source. Use only the six built-in development shapes, in their
published poses, at 8, 32 and 128 KiB with the existing demo training seeds.

Test an optional encoder that can query the source once at every target
lattice node. Starting at the source signs, accept changes towards the
compressed signs only where the local surface stays a disk. Save the
remaining differences as a list of lattice indices. Decoding gets only
the field and this list. Count all bytes of the patch, including its header,
against the cap. Start with 64 bytes reserved, doubling until it fits
or half the cap is reserved. Count failure to fit as a loss. Keep the
unmodified reader and extraction API available.

Compare with the full-budget field at 128 and 256 cells and the source at
both resolutions. Report both same-grid comparisons and changes of the
reference itself. At 128 also test the reduced-budget field without its
patch and the simple alternative of storing **all** wrong signs, gap coded
on the same reduced field, even when that exceeds the cap. Use the same
mesher and normal computation throughout the compressed cases.

Require all 18 patched meshes to fit and match, fewer mismatches than
either plain resolution against its own source, and a smaller median
patch than storing all sign errors. Check that the median paired increase
in mean absolute source value at output vertices is at most 5% versus
the full-budget 128 grid. Report individual regressions, maximum errors,
and normal errors. A correct component count alone cannot rule out lost
geometry. No speedup claim is required. Report source sampling, encoding
and complete extraction costs separately on one CPU thread, including
all retries. Never include topology verification in extraction time.

## Additional control

During a first pass, the all-sign patch on the same field exceeded the
remaining space even on the knot at 128 KiB. Also let that control refit
with the same 64-byte doubling rule up to half the cap. Score it over
budget if the last attempt still fails. Keep the original all-sign
comparison and criteria unchanged.

## Reproduce

Linux, Ryzen 7 5700U, logical CPU 6, GCC 16.2.1, CMake Release with
`-ffp-contract=off`. The laptop was shared. Use an available CPU on your
machine. No holdout shapes enter the study.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DSDF_WITH_CGAL=OFF
cmake --build build --parallel 1 --target sdf_brick_topology sdf_brick_diagonals \
    sdf_brick_topology_tests
ctest --test-dir build -R sdf_brick_topology_correctness --output-on-failure
mkdir -p runs/topology
taskset -c 6 build/sdf_brick_topology > runs/topology/forward.csv
taskset -c 6 build/sdf_brick_topology --reverse > runs/topology/reverse.csv
taskset -c 6 build/sdf_brick_diagonals > runs/topology/diagonals.csv
python scripts/brick/topology_report.py runs/topology/forward.csv runs/topology/reverse.csv
cmp runs/topology/diagonals.csv docs/brick-topology/diagonals.csv
python scripts/brick/topology_report.py
```

The last command [checks the published data](../scripts/brick/topology_report.py).
The [native test](../tests/test_brick_topology.cpp) independently traces
contour loops for all 16,384 link sign masks. It also checks sequential
edits on 80 random grids against two decoders, zero handling, non-cubic
domains and malformed patches. For a smaller timing run use
`build/sdf_brick_topology --smoke`.

Binary SHA-256 for the main study was
`70836170b0321d72d507eeaed2c983347f9d9c21e1e8ada307cabde671325051`.
For the diagonal check it was
`c4ca08fcc8c7bea5798c9a1bbbd34ec0d497b0cb30eb3d2f423f6c5d5798279b`.
