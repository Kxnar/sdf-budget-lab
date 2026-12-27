# Frozen sparse fit choice

The [development rows](sparse-precision/development.csv) use seeds 37/10037/20037.
Across the 32 shape, cap and encoding pairs, the median ratios of interior-fit to
vertex-fit mean absolute error were 0.248 near the surface, 0.247 in the common
band and 0.273 on uniform points. Each ratio was below one in every pair.
The [selection rule](sparse-precision-plan.md) therefore chooses the Gauss fit for
both f32 and q8 before final measurement.

Use the standard vertex root. At all other levels take the eight samples of the
two-point tensor Gauss rule and extrapolate the trilinear interpolant to the vertices
before encoding. These coefficients need not agree at shared corners and need not
equal the distance at vertices. This can reduce curvature bias without extra payload.
No continuity or sign guarantee follows.

At depths 5, 6 and 7 admit an occupied parent when at least one fitting distance has
magnitude at most one cell width, or the larger of f32 and q8 fitting RMSE is at
least 3% of that width. Rank by the larger decoded fitting SSE, break ties by node
index, discard zero scores and take at most 4,096 per level. Width means the longest
edge. Use the same candidate rule for both fixed encodings, then optimize each with
the existing exact DP. The sparse option changes the fit as well as the topology.
