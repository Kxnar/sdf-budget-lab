# Preserving the topology of a sampled surface

## Protocol fixed before the experiment

Target the source sampled at **128 cells per axis**, with the existing six
tetrahedra per cube and exact zeros outside. A match requires a closed
manifold and the same sorted list of Euler characteristics by component.
This tests the sampled mesh. It cannot establish the topology of the
continuous source. Use only the six built-in development shapes, in their
published poses, at 8, 32 and 128 KiB with the existing demo training seeds.

Test an optional encoder that can query the source once at every target
lattice node. Starting at the source signs, accept changes towards the
compressed signs only where the local surface stays a disk. Save the
remaining differences as a list of lattice indices. Decoding gets only
the field and this list. Count all bytes of the patch, including its header,
against the cap. Start with 64 bytes reserved, doubling until it fits
or half the cap is reserved. Count failure to fit as a loss. Keep the
unmodified reader and extraction API available.

Compare with the full-budget field at 128 and 256 cells and the source at
both resolutions. Report both same-grid comparisons and changes of the
reference itself. At 128 also test the reduced-budget field without its
patch and the simple alternative of storing **all** wrong signs, gap coded
on the same reduced field, even when that exceeds the cap. Use the same
mesher and normal computation throughout the compressed cases.

Require all 18 patched meshes to fit and match, fewer mismatches than
either plain resolution against its own source, and a smaller median
patch than storing all sign errors. Check that the median paired increase
in mean absolute source value at output vertices is at most 5% versus
the full-budget 128 grid. Report individual regressions, maximum errors,
and normal errors. A correct component count alone cannot rule out lost
geometry. No speedup claim is required. Report source sampling, encoding
and complete extraction costs separately on one CPU thread, including
all retries. Never include topology verification in extraction time.

## Additional control

During a first pass, the all-sign patch on the same field exceeded the
remaining space even on the knot at 128 KiB. Also let that control refit
with the same 64-byte doubling rule up to half the cap. Score it over
budget if the last attempt still fails. Keep the original all-sign
comparison and criteria unchanged.
