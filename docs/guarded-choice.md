# Frozen choice for the second panel

Use `LeafFit::guarded` for both encodings. Keep the vertex root. At each
other candidate evaluate the existing Gauss coefficients and the eight true
corner samples, both rounded to float. At each corner independently replace
a coefficient with the sample if their inside tests (value below zero) differ.
If the eight **sample** signs include both classes, also raise each coefficient
to at least d − 0.25|d|, where d is its sample. Encode as usual, then score
decoded loss before ranking and DP. This costs sixteen oracle calls per
non-root candidate and adds no field metadata.

A negative extrapolation error can put a ray inside a solid too early. The
one-sided bound limits this at corners where the leaf crosses the surface.
It can also push a thin surface out of reach of a ray. The sign check precedes
quantization and constrains neither interior values nor neighbouring leaves.

## Development only

On the three previously seen failures, falling back to all eight samples for
one sign disagreement fixed the endpoint mesh checks but left 28 false hits.
Also falling back for any negative correction over 7.5% of leaf width raised
one near MAE to 3.38× Gauss. Trials with half-distance limits and either
whole-leaf or per-corner fallback motivated the tighter quarter-distance
bound. No face or edge samples enter the resulting method.

Across eleven development shapes at 384 and 1,024 KiB, applying that bound
everywhere had median near MAE ratios of 1.242 and 1.180 versus Gauss.
Restricting it to mixed-sign leaves improved these to 1.186 and 1.127 with
the same zero mesh failures and 25 and 17 false hits. Freeze the latter.
[Endpoint rows](guarded/development.csv) include all 44 pairs. Compared
with Gauss the chosen rule cut false hits from 453 to 42 but increased misses
from 39 to 141. It is not a general guarantee of safe tracing.

The development square plate exercised both grid paths. At 1,024 KiB the
wider Fp8 grid dropped from N = 256 to 184 and covered all 32,768 near
queries. The narrow one lacked full support on 10,892 of them. Keep the
[planned](guarded-plan.md) width and comparisons.
