# One field for an uncertain query mix

Fixed before final evaluation. The [Pareto study](pareto-study.md) found opposite
directions for uniform and near-surface error. Suppose both workloads matter, but
either can account for nine in ten queries. Can a single field reduce the cost of
guessing the mix wrong, while keeping near-surface accuracy and sign recall?

## Design

- Reuse the [translated scenes and probes](pareto-protocol.md), including both sizes
  of wall, torus and sphere gap, on [-1,1]³. Use base seeds 184301 and 184302 across
  all six geometries. Each of the 12 cases gets one full depth-five candidate tree.
  Limit each packed q8 field to 32,768 bytes including the query object. Exclude
  construction scratch and allocator overhead. Deploy one field per case.
- Draw separate uniform and near-surface streams with the existing sampler (surface
  noise SD half the feature parameter per axis, clipped to domain). Use base seed
  offsets 0/1000 for fitting, 2000/3000 for validation and 4000/5000 for final
  evaluation, uniform first. Use 5,000, 5,000 and 50,000 points **per regime**,
  respectively. Share points across candidates. Generate final samples and probe
  labels only after freezing all choices.
- Smoke only uses torus .060, seed 184300, depth three, 2,048 bytes and 250, 250,
  1,000 points per regime. No smoke result enters the analysis.

## Allocation and selection

For near fraction p, let L_i(p) = (1-p) U_i + p N_i, where U and N are the two
empirical MAEs of field i in scene units on the split in question. Generate nine
candidates by minimising fitting L at p = .1, .2, …, .9. Weight each stratum by
its mixture mass divided by its sample count. Use decoded q8 errors and the existing
exact tree knapsack with its usual byte and traversal ties.

All four selectors see the same nine fields and validation points. The two specialists
minimise validation L at .1 and .9. Nominal minimises it at .5. Robust minimises

    max over .1 ≤ p ≤ .9 of R_i(p), where R_i(p) = L_i(p) - min_j L_j(p).

This subtracts the difficulty common to candidates at each mix. A regime's higher
baseline alone cannot force the choice. R is a maximum of affine differences, hence
convex and maximised at an endpoint. Check both endpoints exactly. Break selector
ties by smaller field then lower fitting weight. This solves the continuous interval
on validation for this finite menu, up to floating point. The robust optimum over
all prunings and population risk are unknown.

## Evaluation and decision

Recompute the reference minimum over the same nine on final data only to score
regret. Average case-wise maxima with equal case weights. Require **strictly lower**
mean worst regret than nominal, mean near MAE at most 5% higher, mean weaker-side
probe recall at most two percentage points lower, and no loss of any passing larger
control versus nominal. These are practical tolerances. Report paired wins, ties
and losses, worst individual regressions and small-feature failures regardless.

Report absolute worst mixture MAE separately, midpoint MAE and regret under narrower
[.25,.75] and pure-regime [0,1] stresses without reselecting. Compute CVaR99
separately per regime (largest 500 absolute errors, 10 for smoke). Never interpolate
tail means. Record inside and outside strict-sign probe recalls, both required to
reach 95% for a pass. Keep candidate generation time, validation and selection time,
bytes and one warm scalar near-query batch per field after warmup, with checksum.
Exclude evidence I/O from timing. Independently decode saved fields, verify splits,
labels, predictions, fitting objectives, validation scores, selections and summaries.
Treat the paired cases as descriptive, with no topology or statistical guarantee.
