# Fixed-cap mixed allocation protocol

Frozen before the bounded evaluation. No tuning on its results. The
[tail](tail-study.md) and [fidelity](fidelity-study.md) experiments inform the ranges.

## Question and decision

Can a single mixed policy reduce near-surface MAE relative to pure tail allocation,
keep near-surface CVaR99 within 5% of pure tail and improve feature retention?
Test **balanced** first on equal-case means. Require strictly lower MAE, CVaR99 at most
1.05 times tail, strictly higher average weaker-side probe recall and no lost passing
larger control in any seed vs tail. The 5% is a practical tolerance, not a statistical test.
Show all policies and failures regardless of this decision. Also report how many of
the six small-feature cases pass both probe checks. A relative improvement need not
save every feature. Report uniform errors separately to expose displaced risk.

## Fixed inputs

- Same translated analytic scenes as the tail study, domain [-1,1]³, shift
  (0.017, -0.023, 0.011). Wall half-thickness .020/.060, torus radius .035/.100
  and sphere surface gap .060/.100. Second size in each pair is a larger control.
- Seeds 73101 and 73102 per pair of sizes. Each of the 12 cases uses one depth-five
  candidate tree, only q8 leaves and a 32,768 byte cap per field. Count the query
  object and every packed byte, excluding construction scratch and allocator overhead.
  No extra labels or deeper candidates.
- Use the existing sampler with 10,000 fitting points half uniform and half near surface
  (Gaussian noise SD feature/2 per coordinate). Evaluate on separate uniform (+10000)
  and near (+20000) streams of 50,000 each, shared across policies. Use the existing
  shifted feature probes only for evaluation. Keep both strict-sign recalls, inside and
  outside. Pass means both at least 95%. No topology or width inference.
- Smoke only uses torus .060, seed 73000, depth three, 2,048 bytes, 500 fitting points
  and 1,000 per evaluation distribution.

## Eight policies

Let e be absolute error from decoded q8 interpolation in scene units. W counts sign
mistakes (zero prediction is wrong, ignore |truth| <= 2e-9). For N fitting samples use

    a mean(e)/.01 + b [t + 100 mean(max(e-t,0))]/.03 + c (W/N)/.10

These fixed reference scales put hundredth-unit average error, three-hundredth-unit
tail error and ten percentage points of sign mistakes on equal footing. They are
round scales motivated by previous results. No fitted scaling or probe labels.

| Policy | a | b | c |
|---|---:|---:|---:|
| mean | 1 | 0 | 0 |
| tail | 0 | 1 | 0 |
| sign | 0 | 0 | 1 |
| half | .5 | .5 | 0 |
| light | .45 | .45 | .10 |
| balanced | .333… | .333… | .333… |
| guard | .25 | .25 | .50 |

The eighth policy, mse, minimises mean((e/2)²) and anchors the tail grid.
Use the tail study's nine equally spaced t from zero through mse fitting CVaR99
plus its nearest-rank p99, sorted and deduplicated. Use t=0 alone for b=0.
Minimise the additive part by exact tree knapsack at each t, then include the
constant b t/.03. Break exact ties by fewer bytes, then lower t, then existing
stable DP traversal order. Subject to floating point this solves only the stated
finite fitting problem. The bracket bounds fitting CVaR99 from above. Report actual
sorted tail errors too. No continuous optimum or held-out guarantee follows.

## Evaluation

Compute MAE and mean of the largest 500 errors per evaluation stream (10 for smoke).
For each case and for equal-case policy means separately, minimise near MAE,
near CVaR99, 1 minus the weaker probe recall and actual retained bytes. Dominance
requires no worse on every coordinate and strictly better on at least one, with
unrounded values and all exact ties retained. Also show the quality-only frontier
(first three axes) under the same hard cap. These empirical sets cover evaluated
policies only. Do not pool queries across cases or infer population effects.

Record warm scalar query costs outside dominance. After one warm batch per field,
rotate policy order over eight rounds on the same near queries, including checksum
accumulation. Report per-field median ns/query and dispersion, with no speed ranking
claim. Save buffers, samples, C++ predictions, search traces and timings. Independently
decode, check labels, bytes, selected losses and trace minima before summarising.
