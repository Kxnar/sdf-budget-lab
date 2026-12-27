# Sparse precision refinement plan

Freeze this before development measurements. Use the [NanoVDB protocol](nanovdb-plan.md),
including analytic torus, thin box, double sphere and sphere, feature 0.04, 32,768
fit points (half near), 32,768 volume and 32,768 near points, noise 0.02 and the
common active-stencil subset. Use 8, 16, 32, 64, 384, 512, 768 and 1,024 KiB.
Develop only on seeds 37/10037/20037 (fit/volume/near). Final seeds 0/10000/20000
match the published rows. This is an exploratory follow-up to known results.

- Leave the existing constructors, exact DP and packed format unchanged. Add opt-in
  candidates down to depth eight. At each of depths 5–7 split at most 4,096 occupied
  parents ranked by fitted residual near the surface or at high error. At most
  135,753 candidate nodes, no dense lattice beyond depth five. Keep exact pruning
  on this restricted tree per fixed encoding. Compare vertex interpolation with
  fitting a trilinear polynomial at internal Gauss points on development data.
  Choose the latter only if it reduces median near and band MAE without raising
  median whole-domain MAE. Freeze the option before final collection.
- For each shape and cap run the four original methods and two new packed methods
  together, retaining the original reports unchanged. Verify original prediction and
  point hashes. Report query time in both orders, mean and maximum absolute errors,
  actual bytes and build time including candidate generation, DP and packing per
  field, excluding common sample generation. Check the old and new paths against
  scalar decoding. Use one logical CPU, GCC Release, the shared lock, load below 2.5
  and resumable jobs limited to 60 s and 1 GiB address space each.
- Evaluate 384–1,024 KiB separately per encoding across 16 shape/cap pairs.
  Target median paired MAE at most 2× NanoVDB on each of near and band, lower
  query time in both orders on each workload and median volume MAE at most
  1.10× the original packed method. Publish every cell and flag regressions and
  misses. No tuning on the final run.
