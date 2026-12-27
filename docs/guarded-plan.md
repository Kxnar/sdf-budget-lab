# Stage 2 plan, before development

Can a local check keep the sparse Gauss error reduction without the topology
failures in the [first comparison](fair-fit.md)? Keep the old modes unchanged.
Only the new option can change. No query or build timing.

## Decisions

Use 384, 512, 768 and 1,024 KiB. For each of f32 and q8 compare the new
option against the current Gauss fit, plain sparse vertices and two fitted
NanoVDB grids (float and Fp8 respectively). Keep depth eight, K = 4096,
the vertex root, exact fixed-encoding DP on the resulting candidates and the
[stage 1 byte rules, fit and probes](fair-fit-plan.md). Charge all retained
bytes. Select grid resolutions independently by a complete N = 16, 20, …, 256
sweep. Record no-fits, cap slack, ceiling hits and actual grid sizes.

Decide separately per encoding over all 48 final shape-cap pairs.

1. **Mesh** requires zero mismatches against known components, Euler
   characteristic, boundary and nonmanifold edges.
2. **False hits** requires no more in total than fitted three-voxel NanoVDB.
   Also score against the wider fit separately. Require both to claim the
   target without qualification. Record misses, exhaustion and matched depths.
3. **Near MAE** requires the median paired new / Gauss ratio ≤1.25 on all
   near points. Report the worst ratio and number above 1.25 as well, and
   score the same test on the common supported near subset. A median pass
   does not imply a per-field pass.

Report each cell, per-cap medians, shape-level wins (median across caps),
and the change in median field mean, p99 and maximum jumps. No continuity
claim. No intervals, no treating caps as independent shapes, no advantage
claim with missing pairs or failed controls. Feature failures are results,
not reasons for a rerun. Look at the final panel once, after committing
the method choice. No tuning or replacements there.

## Development

Use the four original untransformed development shapes with seeds
37/10037/20037. Use the earlier rotated thin box, hexagonal prism and frustum
as seen development cases with their stage 1 seeds. Add four new draws
(triangle, square plate, washer, sleeve below, indices 0, 1, 5, 6) with
generation seed 381741 + index and fit/uniform/near seeds
4401/14401/24401 plus index. Start at 384 and 1,024 KiB. Use a subset for
iteration. Compare the selected option to current Gauss over all eleven at
both endpoints before freezing. Smoke-test the grid path on development only.

Start with a vertex fallback or constrained coefficients where extrapolation
threatens the sign. Evaluate decoded SSE before refinement and pruning.
Prefer fewer wrong surfaces and false hits, then lower mean error. Inspect
edge or face probes and alternative constraints if needed. Record the
actual choice, development evidence and reasons before the final pass.

## Fresh panel

Use mt19937_64 seeded with 853127 + zero-based row index. For each draw
A, B, C independently from the top 53 bits divided by 2^53, then the
three angles and three offsets as in stage 1, in that order. Local z is
the axis. Regular polygons have one vertex on +x. H is half-height and
R is circumradius or outer radius. The first eight have sharp edges.

| Index | Name | Dimensions |
| ---: | --- | --- |
| 0 | triangle | triangular prism R=.48+.10A, H=.19+.13B |
| 1 | square_plate | square prism R=.61+.09A, H=.035+.018B |
| 2 | pentagon | pentagonal prism R=.32+.11A, H=.34+.11B |
| 3 | octagon_plate | octagonal prism R=.45+.10A, H=.05+.025B |
| 4 | taper | capped frustum R=.39+.09A at −H, radius .13+.09C at +H, H=.30+.09B |
| 5 | washer | annular cylinder R=.44+.09A, inner .19+.07C, H=.044+.022B |
| 6 | sleeve | hollow cylinder R=.33+.09A, wall .065+.025C, H=.32+.10B |
| 7 | drum | capped cylinder R=.38+.10A, H=.24+.09B, both rims bevelled by .07+.06C at 45° |
| 8 | ring | circular torus major .42+.12A, minor .052+.036B |
| 9 | pill | segment along z with endpoints ±(.32+.13A), ball radius .115+.07B |
| 10 | skin | spherical shell R=.46+.12A, wall .06+.025B |
| 11 | soft_drum | cylinder R=.24+.09A, H=.27+.11B dilated by ball of radius .065+.055C |

Expect one closed component with Euler characteristic two except washer,
sleeve and ring (one, zero) and skin (two, four). Check independent patch
samples, brute-force nearest distances, gradients, known signs and exact
mesh and rays as in stage 1, validation seed 641921 + index. Sample surface
patch types or profile segments uniformly, uniform angles and linear
parameters, equal signs, area-uniform disks and polygon caps. These are
parameter draws, not twelve new shape families.

## Support and observations

Use 32,768 points each for half-near fitting, uniform and near queries,
seeds 912711/922711/932711 plus index. Noise .02 and domain [-1,1]³.
One grid keeps the three-voxel half-band. For the other fix the world
half-band at max(3h, .125 + √3 h), h = 2/N. The second term covers all
corners for |d| ≤ .125 by the distance Lipschitz bound, with no fitting
to test locations. Check every actual near stencil after conversion. Any
uncovered point fails the coverage test. Both grids use the same eight
Gauss points, complete-cube least squares, signed background, convergence
criteria and conversion as stage 1.

For each shape-cap share near queries and their intersection supported
by all four available grids across both encodings. Also keep the uniform
common-band subset. Report counts, mean, nearest-rank p99 and maximum
absolute errors for each, plus stage 1 face-centre jumps at ±1e−9, 129³
marching tetrahedra and 3,456 inward rays with the same .8 step and
tolerances. Report mesh failures, missed and false hits and matched depth
errors. These probes cannot certify a continuous or correct surface.
