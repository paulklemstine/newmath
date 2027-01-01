# catalog-additions — standalone copies of the new Catalog-style Lean files

All files created during this project live under `~/newmath`; `~/lean/Catalog` is
read-only.  This project holds the three new Lean modules plus read-only copies of
the four Catalog modules they depend on:

New modules (originally drafted during rounds 10–12):

- `Algebra/WittenZetaB2Instance.lean` — B₂ `RootInvariants`, leading residue
  `Γ(1/4)²/(8√(2π))`, and the `K = 6` transfer.
- `Algebra/WittenZetaG2Instance.lean` — G₂ `RootInvariants`, leading residue
  `Γ(1/3)³/(2^(8/3)·3^(3/2)·π)`, and the `K = 120` transfer.
- `Computation/BerggrenB2Spine.lean` — all-`n` B₂ spine conic alternation,
  completeness, hypotenuse recurrence, and Pythagorean identities.

Dependency copies (copied unchanged from `~/lean/Catalog` so that this project
is self-contained; they are not new work):

- `Algebra/WittenZetaLeadingResidue.lean`
- `Algebra/BerggrenPellComplete.lean`
- `Computation/BerggrenHyperbolicGeodesics.lean`
- `Computation/BerggrenPellClassification.lean`

Build:

```bash
cd ~/newmath/lean/catalog-additions
lake build Algebra.WittenZetaB2Instance Algebra.WittenZetaG2Instance Computation.BerggrenB2Spine
```

(or simply `lake build`).
