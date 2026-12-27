# Matched packed and NanoVDB queries

Freeze the following choices before collecting results. This is an exploratory CPU
comparison at equal maximum retained bytes. No held-out study data or tuning.

- Compare fixed f32 and q8 packed fields from `47b9971` with NanoVDB float and
  Fp8 level sets from OpenVDB v13.0.0 (`7c03e1f084873cd1b3422c7ff7aec6ee681b3b38`).
  Keep NanoVDB optional. Build both with the same GCC Release flags, CGAL off.
- Use the analytic torus, sphere, double sphere and thin box on [-1,1]³ with
  feature 0.04. Keep the 8, 16, 32 and 64 KiB caps and add 384, 512, 768 and
  1,024 KiB because of NanoVDB's fixed internal node sizes. Report every no-fit.
- Fit the packed depth-five tree with 32,768 points (seed 0, half near, noise
  0.02), minimising squared error with PrecisionDP per encoding. Charge
  PackedField::bytes(). Report unused capacity, even if the tree saturates.
- For NanoVDB use origin (-1,-1,-1), spacing 2/N, N = 16, 20, …, 256. Activate
  analytic distances with magnitude below three voxels, flood fill the signed
  background, convert without dithering. Independently pick the largest fitting N
  per shape, encoding and cap after checking the entire menu. Count the complete
  grid buffer, one grid pointer, one accessor and one cached trilinear sampler.
  Exclude temporary builders, owning wrappers for the grid buffer, allocator
  overhead and common input/output arrays. Keep all sizes for audit.
- Share 32,768 uniform points (seed 10000) and 32,768 near-surface points (seed
  20000, noise 0.02) at every cap. Also compare on the uniform subset where all
  eight stencil voxels are active in every fitting NanoVDB grid for that cap.
  Report subset size. A narrow band supplies signed truncation values outside
  its support, so full-domain errors include clipping. Use the exact analytic
  distance even there. Report mean and maximum absolute error in domain units.
- Time warm serial world-space queries, including world-to-index conversion,
  reusing the NanoVDB read accessor and first-order cached sampler. Write each
  result to the same output array. Check predictions outside the timer. Use
  12 rounds, rotating method order and reversing each consecutive pair of
  rounds. Report median ns/query. No construction or batch API timings.
- Pin to one logical CPU, take the shared benchmark file lock and require
  one-minute load below 2.5 before and after each timed pass. Discard busy
  attempts and retry. Checkpoint by shape and cap, release the lock between
  short jobs and resume only matching configurations. Report both orders,
  load, query hashes and all cells. Use descriptive comparisons only.
