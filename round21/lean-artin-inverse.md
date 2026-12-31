# Round 21 — Lean: formal L-series inverse and abstract Artin/Hilbert transport

**Date:** 2026-12-30. **Scope:** extended `~/newmath/lean/rational-scale/` only;
`~/lean` and external repos were read-only and untouched.
**Build:** `lake build` exit 0 (8041 jobs). **Axioms:** 146 checked declarations,
all using only subsets of `[propext, Classical.choice, Quot.sound]`; no
`sorry`/`admit`/`axiom`/`native_decide` in new files.

## 0. Verdict

The algebraic/formal core of the Round-17 number-field ideal-pair inverse and
its Hilbert-class-field/Artin transport now compiles under
`~/newmath/lean/rational-scale/`:

1. **Formal Dirichlet algebra** (`FormalDirichlet.lean`): unit, commutativity,
   associativity, explicit recursive inverse `dirInv g` when `g 1 ≠ 0`,
   quotient `dirQuot`, uniqueness on positive coefficients, `powScale`
   injectivity for `c > 0`.
2. **Formal L-series inverse** (`FormalLSeries.lean`): on any finite abelian
   group `G`, given `hconv : idealPairQ zeta k = idealPairR zeta P k` and
   normalisation at `n = 1`, proves `powScale 4 (Lhat χ) = Q̂(χ) / P̂(χ)`,
   `Lhat χ m = (Q̂(χ)/P̂(χ))(m⁴)`, uniqueness, converse
   `P̂(χ) = Q̂(χ)/Lhat(χ;4·)`, and `P_0` recovery
   `P_0(n) = |G|⁻¹ ∑_χ (Q̂(χ)/Lhat(χ;4·))(n)`.
3. **Abstract Artin transport** (`ArtinTransport.lean`): structure with
   `artin : Gal ≃* Multiplicative C`, character equivalence
   `AddChar C ℂ ≃ (Gal →* ℂ)`, L-series transport `galoisL_transportChar`,
   character orthogonality/recovery on both sides, transported formal
   inversion/`P_0` formulas.
4. **Concrete instances** (`HilbertClassField.lean`, `ConcreteArtin.lean`,
   `ModelExample.lean`): copied Catalog's Mathlib-only Hilbert class field
   file; built `hilbertTransport` from any `IsHilbertClassField K H`;
   instantiated at `K = H = ℚ` and for `C₂`/`C₃` (`ZMod 2`/`ZMod 3`); discharged
   `hconv` for an explicit unit-ideal model on every finite abelian group.

Remaining gaps: actual ideal-gcd decomposition (`hconv`), existence of Hilbert
class fields (global CFT), analytic L-functions/convergence, and construction of
actual `ℚ(√-5)`/`ℚ(√-23)` fields; `C₂`/`C₃` are finite-group surrogates.

## 1. Files under `~/newmath/lean/rational-scale/`

New modules: `FormalDirichlet.lean` (383 lines), `FormalLSeries.lean` (269),
`ArtinTransport.lean` (280), `HilbertClassField.lean` (158, copied from
`~/lean/Catalog/Pythagorean/NumberTheory/HilbertClassField.lean`, namespace
`RationalScale.HilbertClassField`), `ConcreteArtin.lean` (190),
`ModelExample.lean` (216). Updated `RationalScale.lean`, `README.md`,
`scripts/check_axioms.lean`.

## 2. Main formalized statements

- **`FormalDirichlet.lean`:** `dirOne` (`δ_{n=1}`),
  `dirConv_one_left/right` (+ positive-`n` versions), `dirConv_eq_antidiagonal`,
  `dirConv_comm`, `dirConv_assoc` (via Mathlib `ArithmeticFunction ℂ`).
  `dirInv g` is recursive on `n` (termination `n/d < n` for `d>1`), with
  `dirConv_dirInv`/`dirInv_dirConv` two-sided inversion when `g 1 ≠ 0`;
  `dirQuot f g := dirConv f (dirInv g)` with `dirConv_dirQuot_apply` and
  `dirQuot_unique_apply`; `powScale_injective`.
- **`FormalLSeries.lean`:** `formalLhat zeta χ = twisted zeta χ`, `formalQhat`,
  `formalPhat`; `coeffNormalized` (`a 0 1 = 1`, `a k 1 = 0` for `k ≠ 0`),
  `coeffZeroAtZero`. Theorems:
  `formalL_factorization` (`dirConv (powScale 4 (formalLhat zeta χ))
  (formalPhat P χ) = formalQhat zeta χ`); `formalL_recovered` (`powScale 4
  (formalLhat zeta χ) n = dirQuot ... n` for `n ≠ 0`);
  `formalL_recovery_at_pow` (`Lhat χ m = dirQuot ... (m^4)` for `m ≠ 0`);
  `formalL_recovery_all` (`m = 0` under `coeffZeroAtZero`); `formalL_unique`;
  `formalP_recovered`; `formalP0_recovery`:
  `P 0 n = |G|⁻¹ ∑_χ dirQuot (formalQhat zeta χ)
  (powScale 4 (formalLhat zeta χ)) n`.
- **`ArtinTransport.lean`:** `ArtinTransport C Gal` with
  `artin : Gal ≃* Multiplicative C`; `transportChar`, `pullbackChar`, inverse
  laws, `transportCharEquiv`, `transportChar_bijective`, `card_eq`, `classL`,
  `galoisL`, `galoisL_transportChar`, `classL_pullbackChar`,
  `classL_orthogonality`, `classL_recovery`, `galoisL_orthogonality`,
  `galoisL_recovery`, `artin_formalL_recovery`, `artin_P0_recovery`.
- **`HilbertClassField.lean` / `ConcreteArtin.lean`:** copied
  `IsHilbertClassField K H` (`finiteDimensional`, `galois`, `unramified`,
  `artin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)`) with `finrank_eq_classNumber`,
  `mul_comm`, `self`, `ratIsHilbertClassField`, `rat_finrank_eq_one`.
  Defined `hilbertTransport h : ArtinTransport (Additive (ClassGroup (𝓞 K)))
  (H ≃ₐ[K] H)`; proved `hilbertTransport_card`,
  `hilbertTransport_card_finrank`, `hilbert_transportChar_apply`, and concrete
  `hilbert_galoisL_transportChar`, `hilbert_galoisL_recovery`,
  `hilbert_artin_formalL_recovery`, `hilbert_artin_P0_recovery`.
  Unconditional: `ratHilbertTransport` (`ratHilbertTransport_card : card = 1`)
  and `c2Transport`/`c3Transport` on `ZMod 2`/`ZMod 3`.
- **`ModelExample.lean`:** `unitZeta G` (`ζ_0(1)=1`, else `0`);
  `unitZeta_idealPairQ`, `unitZeta_idealPairR`,
  `unitZeta_idealPair_convolution`, unconditional
  `unitZeta_formalL_recovery`, `unitZeta_formalP0_recovery`,
  `c2_unitZeta_formalL_recovery`, `c3_unitZeta_formalL_recovery`.

## 3. Build and axioms

From `~/newmath/lean/rational-scale/`:

```
$ lake build
Build completed successfully (8041 jobs).
$ lake env lean scripts/check_axioms.lean
# exit 0; 146 declarations, 0 outside [propext, Classical.choice, Quot.sound].
```

## 4. Limitations (honest)

- `hconv` (`Q_k = ∑_l ζ_l(4s) P_{k-l}` at coefficient level) remains a
  hypothesis in `FormalLSeries`; only `ModelExample` discharges it, not actual
  ideals of `𝓞 K`. An ideal proof needs gcd decomposition
  `M = gcd(M,N)·M'`, coprime residuals, norm multiplicativity, and finite
  ideal-count coefficients. Mathlib has `Ideal.absNorm` multiplicativity,
  `Ideal.gcd_eq_sup`, `Ideal.finite_setOf_absNorm_eq`, but the residual
  coprime decomposition and cardinality bijection were not formalized.
- Artin transport is conditional on `h : IsHilbertClassField K H`; the bundled
  Catalog interface does not construct `H` or prove Artin reciprocity. Global
  CFT existence is not proved/imported.
- No analytic Dirichlet series, convergence, Euler products, continuation,
  Gamma/discriminant factors, regulator/class-number formula, or theta/newform
  realization; statements are formal coefficient identities. `C₂`/`C₃` are
  finite abelian models, not `ℚ(√-5)`/`ℚ(√-23)`, their class groups, or explicit
  Hilbert class fields. `HilbertClassField.lean` imports full Mathlib and
  compiled against read-only Catalog Mathlib oleans (Lean v4.28.0).

## 5. Exact next steps to hook to `gln` / Catalog full CFT

1. **Toolchain bridge.** `gln` (`/tmp/opencode/gln`) uses Lean `v4.34.1` and
   local `ForMathlib`; incompatible with our v4.28.0. Create a new standalone
   project on v4.34.1 (reuse Round-13 Mathlib cache) and vendor only the closure
   of `ForMathlib/NumberTheory/ClassFieldTheory/Existence/ExistenceTheorem.lean`
   (`ClassFieldTheory.existence_theorem`),
   `Reciprocity/ArtinReciprocity.lean` (`ClassFieldTheory.artin_reciprocity`),
   `Chebotarev.lean`, `RayGroups.lean`, `RayClassGroup.lean`, `NormGroup.lean`,
   `IdealGroup.lean`, `Frobenius/Defs.lean`. (No textual `sorry`/`axiom` in the
   Round-20 audit, but unbuilt.)
2. **Construct `IsHilbertClassField` for totally imaginary `K` first.** In gln,
   `existence_theorem` takes `m ≠ ⊥`, `rayIdeals m ≤ H ≤ coprimeIdeals m` and
   returns abelian Galois `L/K` unramified outside `m`, with `artinMap L`
   surjective and `(artinMap L).ker ⊓ coprimeIdeals m = H`. For imaginary
   quadratic `K`, `m = 1`: `IsTotallyPositive` is vacuous, so `rayIdeals 1` =
   principal fractional ideals; `coprimeIdeals 1 = ⊤` (proved in
   `RayGroups.lean`); choosing `H = rayIdeals 1` gives
   `ker (artinMap L) = principal ideals` and
   `Gal(L/K) ≃* IdealGroup/rayIdeals 1 ≃* ClassGroup (𝓞 K)`. Unramified outside
   `1` is finite-unramified, filling the four fields of
   `IsHilbertClassField`. **Real-place caveat:** gln's `rayIdeals` always
   imposes total positivity, so for real places `m = 1` gives narrow
   ray/class groups; the wide `ClassGroup` needs a sign/real-place quotient (or
   restrict this direct argument to totally imaginary fields such as
   `D = -20, -23`).
3. **Artin/Frobenius and analytic link.** Use `artin_reciprocity` for
   `IsFrobeniusAbove v σ ↔ σ = artinMap L (ofPrime v)`, `chebotarev` for
   density, and `ForMathlib/LFunction/Hecke/Theorems.lean` (`heckeL_eq_lSeries`,
   `heckeE_eq`) for analytic Hecke L-functions; the missing bridge is
   identifying class-character coefficients with Hecke/Artin L coefficients for
   one-dimensional characters.
4. **Actual ideal-pair arithmetic.** Formalize for nonzero ideals `M,N`:
   `G = gcd M N = M ⊔ N`, `M'=M/G`, `N'=N/G` coprime, norm identity
   `N(M)^3 N(N) = N(G)^4 N(M')^3 N(N')`, and the corresponding `Nat.card`
   coefficient bijection; this removes `hconv` for actual number fields.
5. **Catalog alignment.** The copied interface matches
   `Catalog.Pythagorean.NumberTheory.HilbertClassField.IsHilbertClassField`;
   once gln existence is built, instantiate `hilbertTransport` unchanged.
   Optionally copy `Catalog/Algebra/HilbertClassFieldLanglands.lean` /
   `HilbertClassFieldDescent.lean` to align `IdealClassCharacter`,
   `unramifiedGL1Correspondence`, `character_descent`.
