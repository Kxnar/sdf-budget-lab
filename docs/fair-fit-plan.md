# A fairer fit comparison, stage 1

Freeze before inspecting any final geometry or results. This is a one-pass descriptive
stress test of the [published comparison](sparse-precision.md). No tuning, replacement
shapes, stopping on a favourable result or second stage. Smoke-test on the four
original untransformed shapes only, feature 0.04, seeds 37/10037/20037 for fit,
uniform and near. Save each completed job. Report any failure and leave its result
missing unless a purely operational interruption requires resuming.

## Twelve exact distances

Use local coordinates, z as axis and lengths in world units. In this order, starting
at index zero, use these solids.

| Name | Definition | Surface components, Euler characteristic |
| --- | --- | --- |
| sphere | radius .55 | 1, 2 |
| torus | major .55, minor .04 | 1, 0 |
| thin_box | half lengths .6, .6, .04 | 1, 2 |
| double_sphere | radii .3, centres at x = ±.32 | 2, 4 |
| capsule | segment z = ±.40 swept by ball of radius .16 | 1, 2 |
| rounded_box | box half lengths .42, .28, .15 dilated by .08 | 1, 2 |
| cylinder | radius .32, half height .44 | 1, 2 |
| hex_prism | regular hexagon circumradius .46, vertex on +x, half height .29 | 1, 2 |
| link | tube radius .085 around xy stadium with straight sides x = ±.28 from y = −.25 to .25 and semicircular ends | 1, 0 |
| frustum | capped cone from radius .43 at z = −.38 to .12 at z = .38 | 1, 2 |
| shell | concentric radii .42 and .49 | 2, 4 |
| rounded_cylinder | cylinder radius .27, half height .35 dilated by .095 | 1, 2 |

For each use mt19937_64(691731 + index), top 53 bits divided by 2^53 per U.
Draw three angles 2πU, rotate about fixed x then y then z, then translate by
three independent .16U − .08 coordinates. No claim of uniform rotations. Domain
[-1,1]³. Use the original surface samplers for the first four. For new shapes
sample explicit surface patches, choosing patch types uniformly (including cap
versus side, equal choice of signs) and uniform parameters, without area correction.
Use both the zero-set test and a separate closest-point check against 131,072
parametric surface samples per shape. On 128 uniform points require absolute
distance within .025 of the brute-force minimum. Require sampled surface residual
below 1e−10 and central-difference gradient norm within 1e−4 of one on at least
99% of 4,096 uniform points (step 1e−6, allow medial ties). Use validation seed
93241 + index, in order surface, closest points, gradients. Check signs at known
interior and exterior points and extract the exact field on the common grid too.
Flag invalid controls and withhold conclusions on failure.

## Fields and fits

Use 8, 16, 32, 64, 384, 512, 768 and 1,024 KiB, recording actual and unused
bytes and explicit no-fits. At each shape and cap build ten methods independently.

- Original depth-five packed, sparse vertices and sparse Gauss, each f32 and q8.
  Charge PackedField::bytes(). Keep [the frozen depth-eight rule](sparse-precision-choice.md)
  with K = 4096, exact fixed-encoding pruning and the vertex root.
- Plain and fitted NanoVDB float and Fp8. Follow [the original menu and accounting](nanovdb-plan.md)
  exactly, OpenVDB 13.0.0 at 7c03e1f084873cd1b3422c7ff7aec6ee681b3b38.
  Scan N = 16 through 256 by four, retain the largest fitting N for each encoding,
  same mask for both fits. Save every size and verify converted bytes. Count buffer,
  grid pointer, accessor and cached sampler. Report search ceiling hits.
- Set h = 2/N. Use only cubes with eight active corners (|distance| < 3h at
  each). Minimize the sum over these cubes and the eight equal-weight tensor
  Gauss points at local coordinates (1 ± 1/√3)/2 of squared differences between
  the shared trilinear interpolant and exact distance. Each incident active voxel
  has one unconstrained value shared by all its cubes. Leave isolated active
  values sampled, signed flood-filled background fixed, partial cubes outside
  the objective. No clamping, reactivation or dithering. Solve normal equations
  in double precision by diagonally preconditioned conjugate gradients from
  samples, at most 160 steps. Recompute relative L2 residual against RHS (≤1e−9)
  and require non-increasing quadrature SSE before storage. Record both SSEs,
  residual, iterations and support counts. Round to float, then convert as usual
  including for Fp8. This does not minimize quantized error. Evaluate the real
  stored fields, including transitions to inactive values.

## Observations

For shape index i use 32,768 fitting points (seed 73103 + i, half near), 32,768
uniform (83103 + i) and 32,768 near (93103 + i) shared across caps. Use
sample_queries with Gaussian noise .02. For near and the uniform subset supported
by all available NanoVDB grids report count, mean, nearest-rank p99 and maximum
absolute error. Mark band unavailable without a grid. Count unsupported near
points per grid. Use the same three statistics for jumps and matched ray depth
errors, always in domain units.

- Probe the middle of each internal packed leaf interface, once per smaller
  subface at unequal depths, and the middle of each face shared by two fully
  active NanoVDB cubes. Query at ±1e−9 along the normal. Pool faces equally
  within field. A NanoVDB maximum above 1e−6 invalidates the continuity control.
  Also count opposite signs. Face centres can miss larger off-centre jumps.
- Sample every field at 129³ nodes, including endpoints. Extract zero by marching
  tetrahedra, six ordered-axis paths per cube along the low to high diagonal,
  negative inside. Weld intersections by grid edge. Compare surface components,
  V−E+F and open edges (expected zero), also flag edges used more than twice.
  Count a failure if any disagree. This checks the sampled mesh only.
- Trace inward from each cube face on a 24×24 regular pixel-centre grid
  spanning the face (3,456 rays). Start at depth zero, hit at value ≤1e−5,
  otherwise advance by .8 times value, miss beyond depth 2 or after 2,048
  samples. Reference uses exact SDF with threshold 1e−10 and 32,768 samples.
  Record exhaustion, missed and false hits and absolute first-depth errors on
  matches. This numerical reference has finite tolerance at tangencies.
- Record independent wall build costs locally including fitting, DP or conversion,
  excluding common points, probes and size sweep. **Publish no timing** on this
  busy machine. Defer query timing to an explicit quiet-host invocation with the
  original lock, CPU pin, load checks, warm serial passes and reversed orders.

## Decision rules

Primary comparison per encoding is sparse Gauss / fitted NanoVDB at 384–1,024
KiB across all 48 shape-cap pairs. Require complete pairs and valid controls.
Call a near MAE advantage only if median paired ratio < 1 and a strict majority
of shapes have median ratio < 1 over their four caps. Apply the same rule to
band MAE, p99 and maxima separately. Report paired wins, ratios, per-cap results,
plain baseline and within-format fit effects. No confidence intervals or population
claims. Compare jumps against numerical continuity, count topology failures and
total missed and false hits and compare matched depth errors. Treat any topology
failure or jump above control tolerance as a limitation, even on a mean-error win.
No overall winner or speed conclusion. Show every low-cap row separately in the
data even if no outside grid fits. Select a single follow-up for review on measured
weaknesses only. Do not implement it here.
