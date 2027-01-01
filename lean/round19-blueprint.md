# Round 19 formalization blueprint: Hilbert class field / Artin transport ↔ recovered L-functions

**Status:** proposal only. No files under `~/lean` or `~/newmath/lean` were modified in
Round 19 except this blueprint. All catalog references below were read from
`/home/raver1975/lean/docs/Catalog` (read-only).

## 1. Existing catalog interfaces (read-only)

The following declarations already exist and should be imported, not re-proved:

- `Catalog.Novelty.HilbertClassFieldReciprocity`
  - `finrank_eq_classNumber` : given an Artin reciprocity isomorphism
    `e : (H ≃ₐ[K] H) ≃* ClassGroup (RingOfIntegers K)`, one has
    `Module.finrank K H = classNumber K`.
  - `finrank_one_of_classNumber_one`.
- `Catalog.Algebra.HilbertClassFieldLanglands` (same statements also under
  `Catalog.NumberTheory.HilbertClassFieldLanglands`)
  - `IdealClassCharacter K := ClassGroup (RingOfIntegers K) →* ℂˣ`.
  - `HilbertGaloisCharacter K H := (H ≃ₐ[K] H) →* ℂˣ`.
  - `classToGalois e χ := χ.comp e.toMonoidHom` and inverse
    `galoisToClass e ρ := ρ.comp e.symm.toMonoidHom` with both inverse laws.
  - `unramifiedGL1Correspondence e : IdealClassCharacter K ≃* HilbertGaloisCharacter K H`.
  - `finrank_one_iff_ringOfIntegers_pid`.
- `Catalog.NumberTheory.HilbertClassFieldDescent`
  - `character_descent`, `galoisEquivQuotient`, `classFieldGL1Correspondence` for
    class fields of subgroups `S ≤ Cl(K)`.
- `Catalog.Algebra.IdealClassGroupBridge`
  - `classNumber_one_iff_pid` and basic ideal/class-group API.
- `~/newmath/lean/rational-scale/RationalScale/NumberFieldClassGroup.lean`
  - `dirConv`, `powScale`, `twisted`, `idealPairQ`, `idealPairR`,
    `twisted_idealPairR`, `idealPair_convolution_iff_twisted`,
    `numberField_classGroup_inversion`.

Missing from Mathlib/Catalog (must stay as interfaces or future work):
analytic Dirichlet series convergence, Hecke/Artin `L`-functions as meromorphic
functions, Euler products over prime ideals, functional equations, and Perron
inversion. The family-384 ERH theorem is in a separate project; it is not linked
to the Catalog class-group API.

## 2. Proposed module A: `RationalScale.NumberFieldArtinTransport`

**Imports:** `RationalScale.NumberFieldClassGroup`, and (in a Catalog-enabled
project) `Algebra.HilbertClassFieldLanglands`.

Keep the existing finite-group abstraction: `G : Type*` with `[AddCommGroup G]
[Fintype G] [DecidableEq G]`, and `zeta : G → ℕ → ℂ` the partial-zeta
coefficients. For an additive character `χ : AddChar G ℂ`, the formal
class-group `L`-coefficient sequence is already `twisted zeta χ`.

Proposed new declarations (specifications, not compiled here):

```lean
-- Artin transport at the finite-group level.
variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

/-- A multiplicative transport from additive class-group characters to
one-dimensional Galois characters (or any monoid of multiplicative weights). -/
structure ArtinTransport (G : Type*) [AddCommGroup G] (M : Type*) [CommMonoid M] where
  toHom : AddChar G ℂ →* M
  injective : Function.Injective toHom
  inverse : M → AddChar G ℂ
  inverse_left : ∀ χ, inverse (toHom χ) = χ
  inverse_right : ∀ ρ, toHom (inverse ρ) = ρ

/-- Artin-series coefficient attached to a one-dimensional character `ρ`,
defined on the class group by pulling back along `transport.toHom`. -/
def artinCoeff (T : ArtinTransport G M) (ζ : G → ℕ → ℂ) (ρ : M) : ℕ → ℂ :=
  twisted ζ (T.inverse ρ)

/-- Formal Artin/Hecke coefficient identity: the Artin series attached to a
transported character is the twisted partial-zeta series. -/
theorem artinCoeff_toHom (T : ArtinTransport G M) (ζ : G → ℕ → ℂ) (χ : AddChar G ℂ) :
    artinCoeff T ζ (T.toHom χ) = twisted ζ χ := by
  simp [artinCoeff, T.inverse_left]
```

For the actual number field instance, instantiate `G` with
`ClassGroup (RingOfIntegers K)` (written additively in the existing API) and
`M` with `HilbertGaloisCharacter K H`; the `toHom` map is the inverse of
`classToGalois e` (or the forward map according to the chosen convention),
using `unramifiedGL1Correspondence e`. The only new proof obligation beyond the
Catalog inverse laws is that this map is a group homomorphism, which is
immediate from the `MulEquiv` structure.

### Recovered L-functions from pair data

Given the Round-17/18 coefficient identity
`Q = idealPairR ζ P` and `Q = idealPairQ ζ`, the existing theorem
`numberField_classGroup_inversion` gives
`P_k(n) = 1/|G| ∑_χ χ(-k) (fourier Q χ n) / (fourier (idealPairQ ζ) χ n)`
in the formal quotient sense. The proposed target is the exact formal
Dirichlet-series identity (division is by a series with constant term `1`,
hence invertible in `ℂ⟦X⟧` after introducing a norm variable), not an analytic
value statement:

- `recovered_L_series χ = Qhat_series χ / (powScale 4 (zetaSeries χ))` is the
  unique formal series with constant term `1` whose coefficients are the
  `L_K(n,χ)` coefficients.
- `artinTransport_recovered`: the `χ`-indexed family of recovered formal series
  is carried by `classToGalois e` to the Artin series of the corresponding
  one-dimensional Galois characters `ρ_χ`.

This uses only finite Fourier inversion, `powScale`, and formal power-series
inversion; no analysis. It packages the mathematical dictionary
`L_K(s,χ) = L(s,ρ_χ)` at the level of coefficients/formal Dirichlet series.

## 3. Interface for the analytic statements (future, not in Mathlib)

The analytic statements of Round 18/19 should be isolated as a structure
`HeckeArtinLData K H e` containing, for each `χ : IdealClassCharacter K`:

- a meromorphic function `L χ : ℂ → ℂ` with continuation and Euler product;
- the agreement `L χ s = ∑_k χ k * partialZeta k s` on `1 < Re s`;
- the identification with the Artin `L`-function of `classToGalois e χ`
  (unramified at finite primes, conductor one);
- the functional equation and zero location
  `∀ s, 0 < s.re → s.re < 1 → L χ s = 0 → s.re = 1/2` (this is the interface
  where the family-384 ERH theorem would connect once a common number-field
  `L`-function API exists);
- the scaling/pole identity `Phat χ = Qhat χ (4s) / L χ (4s)` and the formal
  residue formulas `Res_{s=1} P_0 = κ_K h^{-2} ∑χ L χ 3 / L χ 4`,
  `Res_{s=1/3} P_0 = κ_K (3h^2)^{-1} ∑χ L χ (1/3) / L χ (4/3)`.

This interface keeps the analytic assumptions explicit and avoids pretending
that Mathlib currently has Hecke `L`-functions or Perron inversion. In
particular the blueprint does **not** claim a Lean proof of the unweighted
`X^{1/2+ε}` theorem or of any vertical-growth statement.

## 4. Suggested small standalone file layout (when a Catalog-enabled build is desired)

1. `RationalScale/ArtinTransport.lean` — `ArtinTransport` structure and
   `artinCoeff_toHom` (pure finite-group algebra; compiles with Mathlib only).
2. `RationalScale/NumberFieldRecovery.lean` — formal power-series recovery of
   `L_K(n,χ)` from `Q_k(n),P_k(n)`, using existing
   `NumberFieldClassGroup.lean`; pure algebra.
3. `Round19CatalogLink.lean` — optional bridge in a project that requires
   `/home/raver1975/lean/Catalog` read-only, instantiating `ArtinTransport` with
   `HilbertClassFieldLanglands.unramifiedGL1Correspondence` and citing
   `HilbertClassFieldLanglands.classToGalois` / `galoisToClass`.
4. `Round19AnalyticInterface.lean` — only a structure of analytic hypotheses
   (no proofs), documenting the exact inputs needed from analysis/384.
