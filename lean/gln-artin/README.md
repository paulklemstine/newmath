# gln-artin

Standalone Lean 4.34.1 project linking global class field theory (the `gln` development,
vendored read-only under `ForMathlib/`) to the abstract `RationalScale.ArtinTransport`
interface, formal ideal-pair L-series recovery, and concrete number fields.

## Build and axiom audit

From this directory:

```bash
lake build
lake env lean scripts/check_axioms.lean
```

Mathlib is consumed read-only by path from `/tmp/opencode/openai384-build/.lake/packages/mathlib`
(rev `d13f23b723b8a846827a245b89c10fc7d3f11612`, Lean `v4.34.1`). No file outside this
project is modified. The 78 declarations checked by `scripts/check_axioms.lean` depend only
on the standard axioms `[propext, Classical.choice, Quot.sound]`; the new `GlnArtin/` files
contain no `sorry`, `admit`, `axiom`, or `native_decide`.

## Modules

- `GlnArtin/Hilbert.lean` (Round 22): `NoRealEmbeddings`, the ideal-class-group quotient
  iso, `exists_isHilbertClassField_of_noRealEmbeddings` and
  `exists_artinTransport_of_noRealEmbeddings`.
- `GlnArtin/Concrete.lean` (Round 22): `Quad5 = AdjoinRoot (X²+5)`,
  `Quad23 = AdjoinRoot (X²+23)`, `CyclotomicField 3 ℚ`, and their Hilbert/Artin instances.
- `GlnArtin/RayClass.lean` (Round 23):
  - unconditional `exists_isHilbertClassField` / `exists_artinTransport` for **every**
    number field, using `H = principalIdealHom.range` at modulus `⊤`;
  - ray class field datum `IsRayClassFieldDatum`, existence for every `m ≠ ⊥`,
    `exists_artinTransport_rayClass`, finite ray class group, formal ray-class transport
    and ideal-pair recovery;
  - abstract analytic interface `RayClassAnalyticInterface` with
    `rayClass_analytic_recovery`.
- `GlnArtin/RealQuadratic.lean` (Round 23): `Quad2 = ℚ(√2)`, `RealQuad5 = ℚ(√5)`,
  real embeddings proving `¬ NoRealEmbeddings`, unconditional Hilbert/Artin instances,
  narrow modulus-`⊤` ray class fields, and the conditional narrow-to-wide upgrade
  `isHilbertClassField_of_rayIdeals_top_eq`.
- `GlnArtin/Arithmetic.lean` (Round 23):
  - unconditional arithmetic for `ℚ(ζ₃)`: `discr = -3`, degree `2`, PID via Mathlib's
    `three_pid`, class number `1`, self Hilbert class field and trivial Artin transport;
  - degrees of `Quad5`/`Quad23` and conditional class-number 2/3 theorems and Hilbert
    degree 2/3 theorems from named Minkowski/nonprincipality inputs;
  - formal recovery specialized to `ZMod 2`, `ZMod 3`, and the three concrete fields;
  - concrete nonempty modulus `(2)` ray class fields for `ℚ`, `Quad5`, `Quad2`.
- `GlnArtin/CatalogBridge.lean` (Round 23): Catalog-style `classToGalois` /
  `galoisToClass` / `unramifiedGL1Correspondence`, `finrank = 1 ↔ PID`, and compatibility
  with `RationalScale.ArtinTransport.transportChar`.

## Honest limitations

The class numbers of `ℚ(√-5)` and `ℚ(√-23)` are **not** proved here: only conditional
theorems from named `Quad5ClassNumberInputs` / `Quad23ClassNumberInputs` are given. Their
rings of integers, explicit nonprincipal ideals, and Minkowski bounds remain to be
formalized; `AdjoinRoot (X²+23)` is the order `ℤ[√-23]`, not the maximal order
`ℤ[(1+√-23)/2]`. The analytic interface is a conditional Dirichlet-coefficient structure,
not Hecke analytic continuation; Chebotarev/Frobenius compatibility with the Artin map is
not yet formalized. For real fields, narrow (`rayIdeals ⊤`) and wide (principal ideals)
groups are distinguished; equality is only proved for totally imaginary fields, and no
regulator/unit computation is asserted.
