# Round 22 — Lean: global class field theory hooked to `ArtinTransport` / Hilbert class fields

**Date:** 2026-12-30. **Scope:** new standalone project `~/newmath/lean/gln-artin/`
only; `~/lean`, `/tmp/opencode/gln`, `/tmp/opencode/openai384-build` and existing
`~/newmath/lean/rational-scale` sources were read-only and not modified.
**Build:** `lake build` exit 0 (9009 jobs), Lean `v4.34.1`. **Axioms:** 19 checked
declarations, all depending only on `[propext, Classical.choice, Quot.sound]`; no
`sorry`/`admit`/`axiom`/`native_decide` in new compiled files.

## 0. Verdict

The Round-21 toolchain blocker is resolved. `gln` uses Lean `v4.34.1` and Mathlib rev
`d13f23b723b8a846827a245b89c10fc7d3f11612`, exactly matching the built Mathlib cache at
`/tmp/opencode/openai384-build/.lake/packages/mathlib`. A new standalone project
`~/newmath/lean/gln-artin/` on `v4.34.1` compiles the 68-module transitive closure of
`ClassFieldTheory.existence_theorem`, `ClassFieldTheory.artin_reciprocity`, and
`ClassFieldTheory.chebotarev`. On top of it:

1. We prove **global CFT ⇒ Hilbert class field** for every number field with no real
   embedding: `exists_isHilbertClassField_of_noRealEmbeddings`.
2. We instantiate the abstract bridge: `exists_artinTransport_of_noRealEmbeddings`
   gives `Nonempty (RationalScale.ArtinTransport
   (Additive (ClassGroup (𝓞 K))) (L ≃ₐ[K] L))` from the actual global existence theorem.
3. We construct concrete totally imaginary number fields with no-real-embedding proofs:
   `ℚ(√-5) = AdjoinRoot (X²+5)`, `ℚ(√-23) = AdjoinRoot (X²+23)`, and
   `ℚ(ζ₃) = CyclotomicField 3 ℚ`, and derive Hilbert class fields and Artin transports
   for all three.

Caveat: class numbers `2` and `3` of `ℚ(√-5)`, `ℚ(√-23)` and explicit identifications
`K(i)`, `splitting field of x³-x-1` are not formalized; `L` is existential by global CFT.

## 1. Toolchain and import audit

- `gln/lean-toolchain`: `leanprover/lean4:v4.34.1`; `lakefile.toml` pins Mathlib rev
  `d13f23b723b8a846827a245b89c10fc7d3f11612`.
- `/tmp/opencode/openai384-build`: `v4.34.1`, same Mathlib rev, Mathlib oleans built.
  A minimal `import Mathlib` smoke test compiled in the new project.
- `~/newmath/lean/gln-artin/lakefile.toml` requires Mathlib by path to the cached copy,
  with gln-style options (`autoImplicit = false`, `maxHeartbeats = 4000000`,
  `maxSynthPendingDepth = 3`, `--tstack=400000`).
- Transitive closure of the three CFT targets: **68 local `ForMathlib` modules**
  (ClassFieldTheory Existence/Reciprocity/Chebotarev, Frobenius, RayGroups,
  RayClassGroup, IdealGroup, FractionalIdeals, NormGroup, plus supporting NumberField,
  LSeries, GroupTheory, ArtinLemma). All were copied preserving relative paths,
  unmodified in source, and compiled as `ForMathlib.*`; only deprecation warnings.
- Round-21 `rational-scale` algebra files were copied to `RationalScale.*` and compiled
  on `v4.34.1`. Two API-port fixes were needed in the copies: the self Hilbert-class-field
  unramified proof uses `Algebra.FormallyUnramified.of_isLocalization`, and the type-tag
  equivalence uses `MulEquiv.multiplicativeAdditive`. The unrelated `PGLHeightZeta.lean`
  (contains `sorry`/failing goals) was excluded from the new project.
- `gln` itself remains unbuilt (no `.lake` in `/tmp/opencode/gln`); Mathlib cache read-only.

## 2. New Lean files and main statements

### `GlnArtin/Hilbert.lean` (169 lines)

- `def NoRealEmbeddings (K : Type) [Field K] : Prop := ∀ φ : K →+* ℝ, False`.
- `rayIdeals_top_eq_principalRange (hK : NoRealEmbeddings K)`:
  `ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) = (principalIdealHom K).range`.
  Forward inclusion is by definition; reverse uses `exists_eq_coe_div_coe` to write
  `x : Kˣ` as `a / b` with `a b : 𝓞 K`, `b ≠ 0`, vacuous total positivity
  (`(hK φ).elim`), and `principalIdeal_coe_div_coe`.
- `idealClassEquiv (K : Type) [Field K] [NumberField K] :
  ClassFieldTheory.IdealGroup K ⧸ (principalIdealHom K).range ≃* ClassGroup (𝓞 K)`.
  Uses `toFractionalIdeal_bijective`, `coe_toFractionalIdeal_principalIdeal`,
  `QuotientGroup.congr`, and `ClassGroup.equiv (R := 𝓞 K) K`.
- `quotientRayIdealsEquivClassGroup (hK : NoRealEmbeddings K)`:
  `IdealGroup K ⧸ rayIdeals ⊤ ≃* ClassGroup (𝓞 K)`.
- `exists_isHilbertClassField_of_noRealEmbeddings (hK : NoRealEmbeddings K)`:
  `∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
    Nonempty (RationalScale.HilbertClassField.IsHilbertClassField K L)`.
  Proof applies `ClassFieldTheory.existence_theorem K ⊤ (rayIdeals ⊤)` (`⊤ ≠ ⊥`,
  `le_rfl`, `rayIdeals_le_coprimeIdeals`), proves `coprimeIdeals ⊤ = ⊤`, hence
  `(artinMap L).range = ⊤` and `(artinMap L).ker = rayIdeals ⊤`; obtains
  `(L ≃ₐ[K] L) ≃* IdealGroup K / rayIdeals ⊤ ≃* ClassGroup (𝓞 K)`; proves unramified
  at every prime `Q` of `𝓞 L` (zero prime by `Algebra.isUnramifiedAt_bot`, nonzero by
  transporting `IsUnramifiedIn` along `w.under (𝓞 K)`).
- `exists_artinTransport_of_noRealEmbeddings (hK : NoRealEmbeddings K)`:
  same existential with `Nonempty (RationalScale.ArtinTransport
  (Additive (ClassGroup (𝓞 K))) (L ≃ₐ[K] L))`, via `RationalScale.hilbertTransport`.
  All transported character/L-series/orthogonality/recovery theorems of
  `RationalScale.ArtinTransport` then apply.

### `GlnArtin/Concrete.lean` (143 lines)

- `noRealEmbeddings_of_isTotallyComplex`: compose a hypothetical `K →+* ℝ` with
  `algebraMap ℝ ℂ`; contradict `IsTotallyComplex.complexEmbedding_not_isReal`.
- `irreducible_X_sq_add_C (d > 0)`: degree-two criterion plus `nlinarith [sq_nonneg x]`.
- `noRealEmbeddings_adjoinRoot_X_sq_add`: `AdjoinRoot.eval₂_root` under a hypothetical
  `φ : AdjoinRoot (X²+C d) →+* ℝ`, using `Polynomial.hom_eval₂` and `0 < d`.
- `Quad5 := AdjoinRoot (X²+5)`, `Quad23 := AdjoinRoot (X²+23)`, with global
  `Fact (Irreducible …)` instances and Mathlib `Field`/`NumberField` instances;
  `noRealEmbeddings_quad5`, `noRealEmbeddings_quad23`.
- `isTotallyComplex_cyclotomic3` via
  `IsCyclotomicExtension.Rat.isTotallyComplex (K := CyclotomicField 3 ℚ) (n := 3)`,
  and `noRealEmbeddings_cyclotomic3`.
- For each of `Quad5`, `Quad23`, `CyclotomicField 3 ℚ`: `exists_isHilbertClassField_…`
  and `exists_artinTransport_…`. `Quad5`/`Quad23` are fields with root squared `-5`/`-23`.

### Top-level

- `GlnArtin.lean`: imports `GlnArtin.Hilbert` and `GlnArtin.Concrete`.
- `scripts/check_axioms.lean`: prints axioms for the three gln CFT theorems and all 16
  new wrapper/concrete declarations.

## 3. Build and axioms

From `~/newmath/lean/gln-artin/`:

```
$ lake build
Build completed successfully (9009 jobs).
$ lake env lean scripts/check_axioms.lean
'ClassFieldTheory.existence_theorem' depends on axioms: [propext, Classical.choice, Quot.sound]
'ClassFieldTheory.artin_reciprocity' depends on axioms: [propext, Classical.choice, Quot.sound]
'ClassFieldTheory.chebotarev' depends on axioms: [propext, Classical.choice, Quot.sound]
... all 19 checked declarations have exactly this standard set.
```

Grep over `GlnArtin/`, `RationalScale/`, `ForMathlib/` (excluding `.lake`) finds no
`sorry`, `axiom`, or `native_decide`.

## 4. Limitations / blockers

1. **Real places not covered.** `rayIdeals` enforces total positivity, so
   `rayIdeals ⊤ = principal ideals` uses `NoRealEmbeddings`; this gives the wide Hilbert
   class field only for totally imaginary fields. Totally real/mixed fields need an
   infinity-modulus/sign quotient (wide vs narrow class group).
2. **Universe restriction.** gln CFT files use `K : Type` (universe 0); the wrapper is
   consequently not universe-polymorphic. Mathlib's concrete number fields live in
   `Type`.
3. **Class-group computations absent.** We did not prove
   `classNumber Quad5 = 2`, `classNumber Quad23 = 3`, or exhibit explicit ideals; the
   produced Hilbert class fields remain existential `L`.
4. **Artin reciprocity / Chebotarev compiled but not yet connected.** We compiled and
   axiom-checked both, but the wrapper currently uses only `existence_theorem`; no
   Frobenius-class/density theorem is proved for the constructed `artin` isomorphism.
5. **Analytic L-functions untouched.** No Hecke/Dedekind analytic continuation, Euler
   product, or analytic Artin L-function identification; `FormalLSeries` remains
   coefficient algebra and `hconv` for actual ideals is still a hypothesis.
## 5. Exact next steps

1. **Frobenius ↔ Artin and Chebotarev.** For `NoRealEmbeddings K` and
   `h : IsHilbertClassField K L`, prove `IsFrobeniusAbove v σ ↔ σ = artinMap L (ofPrime v)`
   translated through `h.artin`, using `artin_reciprocity` and the wrapper quotient iso.
   Then apply `ClassFieldTheory.chebotarev`, rewriting the conjugacy-class ratio as
   `1 / Fintype.card (ClassGroup (𝓞 K))`, and connect to `ArtinTransport` orthogonality.
2. **Class group computations.** For `Quad5`/`Quad23`, prove nonprincipality of explicit
   ideals (e.g. `(2, 1+√-5)`) and Minkowski upper bounds, obtaining
   `Fintype.card (ClassGroup (𝓞 Quad5)) = 2`, `= 3` for `Quad23`; then
   `IsHilbertClassField.finrank_eq_classNumber` gives `[L : Quad5] = 2`,
   `[L : Quad23] = 3`, identifying `L` with `AdjoinRoot (X²+1)` and the splitting
   field of `X³-X-1`.
3. **Real places.** Extend the wrapper's `rayIdeals` quotient by signs (or descend from
   a totally imaginary quadratic extension) to obtain `IsHilbertClassField` for
   arbitrary number fields.
4. **Analytic bridge.** Vendor the closure of `ForMathlib/LFunction/Hecke/Theorems.lean`
   (`heckeL_eq_lSeries`, `heckeE_eq`) into `GlnArtin`, match `ArtinTransport.classL`
   coefficients with Hecke/ray-class coefficients, and keep the analytic identity
   separate from coefficient algebra.
