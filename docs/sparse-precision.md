# Sparse depth-eight precision fits

> **Follow-up.** The [fair comparison](fair-fit.md) fitted both sides on twelve
> fresh shapes. The shared-band advantage reversed, and the sparse fit broke
> surface topology in 21 of 96 mesh checks. Part of its near-surface advantage
> comes from queries outside NanoVDB’s narrow band.

At 384–1,024 KiB the sparse fit met the [predeclared targets](sparse-precision-plan.md)
on four analytic shapes. It had lower mean absolute error (MAE) than NanoVDB in
30/32 near-surface pairs and 17/32 shared-band pairs. Even the worst band MAE ratio
was 1.91, within the 2× target. **NanoVDB still had lower maximum band error in 28/32
pairs**, including every Fp8 pair. The allocator minimizes fitting squared error and
has no worst-case guarantee.

**Two limits on this comparison.** The fit gives each leaf its own coefficients, so
values can jump at cell faces. Check that before using the field for ray marching or
meshing. NanoVDB also stored plain distance samples at its voxels, while the sparse
field used fitted values. On the development points the fit cut mean error to about a
quarter of what vertex samples gave with the same candidate rule, so much of the gain
comes from the fit rather than from the storage format.

| Sparse / reference, median of 16 paired ratios | f32 | q8 |
| --- | ---: | ---: |
| Near MAE / NanoVDB | 0.400 | 0.170 |
| Band MAE / NanoVDB | 0.603 | 1.183 |
| Band maximum error / NanoVDB | 2.051 | 3.370 |
| Volume MAE / original packed | 0.316 | 0.292 |
| Near query time / NanoVDB | 0.466 | 0.531 |
| Near query time / original packed | 1.465 | 1.608 |

Pair f32 with float and q8 with Fp8 at the same shape and byte cap. Sparse queries
were faster than NanoVDB in all 96 comparisons in both orders, but slower than
the original packed field in 31/32 near-surface comparisons. For the 1 MiB torus,
q8 near MAE fell from 0.008747 to 0.000199. Volume MAE improved over the original
in all 32 pairs. NanoVDB truncates long distances, so the shared band tests only
uniform points with eight active corners in both grids. Neither grid fit 8–64 KiB.
The 1 MiB torus Fp8 grid reached the resolution search limit.

Median independent build times across the same 16 cells rose from 122 to 319 ms
for f32 and 75 to 257 ms for q8. Each is one build per cell including candidate
generation, DP and packing, excluding sample generation. NanoVDB grid construction
and conversion took medians of 6 ms (float) and 32 ms (Fp8), excluding the size sweep.
Build times are descriptive and include no repeats within a cell.

[All six methods](sparse-precision/cells.csv) · [Builds](sparse-precision/builds.csv) ·
[Query passes](sparse-precision/rounds.csv) · [Original study](cpu-benchmark.md#packed-fields-and-nanovdb-level-sets)

## Using the option

```cpp
auto tree = sdf::PrecisionTree::sparse(distance, fit, 8, 4096, sdf::LeafFit::gauss);
sdf::PrecisionDP dp(tree, cap, sdf::Encoding::q8);
sdf::PackedField field(tree, dp.allocate(cap));
```

The [frozen choice](sparse-precision-choice.md) changes both topology and leaf
coefficients. Use `LeafFit::vertices` for actual corner samples. The ordinary depth
0–5 constructor and exact allocator are unchanged. With depth 6–8 and a per-level
limit K of 1–4,096, there are at most 37,449 + 8K(depth − 5) nodes and eight oracle
calls per node. The run used 93,081–120,545 candidates. Two consecutive levels
hold the routed sample IDs. For N nodes and B four-byte budget units, a loose
bound for the existing DP is O(NB) storage and O(NB²) time. The study enforces a
60 s timeout and 1 GiB address-space limit per worker, independent of retained
bytes. These limits are external to the library.

Even 135,753 nodes at 36 bytes each fit below the four-byte-aligned 32-bit
offset limit. The unit-domain AVX2 shortcut skips two branch tests only when
all root children split. The precision test forces this topology and checks
depth-eight faces, neighbouring points, serial and batch results against scalar
decoding. The replay checks every original prediction hash.

## Repeat

Use the [pinned build](../scripts/cpu/nanovdb_study.py) and set `LOCK` to the
shared lock file. Linux with `prlimit`, Ryzen 7 5700U logical CPU 2, GCC 16.2.1
Release, x86-64-v3, contraction off, one-minute load 1.43–1.53. Development
uses independent seeds with no timings. The final run reuses the
[original grid sizes](nanovdb/sizes.csv) and checks the actual retained bytes.
The original rows remain in [their original file](nanovdb/cells.csv).

```sh
for study in develop sparse; do
  python scripts/cpu/nanovdb_study.py "runs/$study" --study "$study" \
    --exe build-nano/sdf_nanovdb_bench --cpu 2 --lock "$LOCK"
done
```
