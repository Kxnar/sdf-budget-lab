# How many labels does validation need?

Fixed before evaluation. For a uniform query in [-1,1]³, estimate each packed
field's mean absolute distance error (MAE) in scene units, then deploy the field
with lowest estimated MAE. Break ties by bytes then zero-based field ID. Does
sampling design reduce noise and does that change which field to deploy?

## Fixed menus and costs

Use the [translated scenes](pareto-protocol.md) in order, wall .020 and .060,
torus .035 and .100, sphere gap .060 and .100. In case c (zero based) use seed
base B = 6710000 + 10000c. Build one full depth-five tree, counting every corner
call including repeats. Fit five q8 prunings by existing tree knapsack, each with
its own 5,000 uniform labels (B + field ID), minimising summed absolute error
under 32,768 bytes including the object. Freeze the menu before validation.
These are five competing fits to the same task. No pilot or refitting.

For each side m = 4, 6, 8, 10, draw 160 independent randomisations, each using
seed B + 100m + r (r = 0,…,159). Use the existing MT19937-64 unit draws. Pair
methods by starting each from the same n = m³ independent triples u in [0,1)³.

- MC uses x = 2u − 1.
- Grid uses x = 2(j + u)/m − 1, one independent jitter per equal-volume cell
  j in x-fastest order. Each cell has mass 1/n.
- Antithetic uses the first n/2 MC points and their negatives. Reflection
  preserves the uniform law. Dependence within a pair can raise or lower variance.

Give each point weight 1/n. Each method actually pays n distance calls, including
the shared coordinates, and queries all five fields per label. No extra regime
or importance weights. After decisions, score against one separate IID uniform
reference of 262,144 labels per case (B + 9000), shared across fields and trials.
Keep it out of fitting and selection. Report reference standard errors (SEs),
including paired field differences. Count labels separately from wall time.

## Readout

Primary comparison at 1,000 labels is grid versus MC on mean sample variance
of MAE across randomisations (equal weights for cases and fields). Also compare
512 grid labels to 1,000 MC labels directly. Report all methods and budgets,
signed mean estimate minus reference, root mean squared error against reference,
and mean regret (reference MAE of chosen field minus menu minimum on reference).
No correction for reference noise. Lower variance and lower regret are separate
outcomes. Report paired differences versus MC with Monte Carlo SEs, keeping all
fields and methods in a trial together, using delete-one trial jackknife for
variance and trial means for regret. Combine independent cases in quadrature.
For unequal budgets use independent trial errors. For regret contrasts also
propagate shared reference uncertainty using the difference in selection frequencies
applied to per-point losses. These are descriptive comparisons conditional on six
fixed menus. No extrapolation to other shapes, fitting draws, workloads or latency.

Smoke alone uses torus .060, B = 6700000, depth three, 2,048 bytes, 250 fit labels
per field, m = 2 and 4, four trials and 1,024 reference points.
