# Round 23 — Lean: ray class fields, unconditional Hilbert fields, real quadratic caveat, arithmetic bridge

**Date:** 2026-12-31. **Scope:** writes only under `~/newmath/lean/gln-artin/` and this report;
`~/lean`, `/tmp/opencode/gln` and the Mathlib cache were read-only and unmodified.
**Build:** `lake build` exit 0 (9013 jobs), Lean `v4.34.1`. **Axioms:** 78 declarations checked
by `scripts/check_axioms.lean`, all `[propext, Classical.choice, Quot.sound]`; no
`sorry`/`admit`/`axiom`/`native_decide` in `GlnArtin/*.lean`.
## 0. Verdict

Round 22 obtained Hilbert class fields and `ArtinTransport` only for `NoRealEmbeddings` fields
and only existentially. Round 23 advances four fronts:

1. **Unconditional wide Hilbert class fields for every number field.** The key observation is
   that `ClassFieldTheory.existence_theorem` accepts any subgroup
   `rayIdeals m ≤ H ≤ coprimeIdeals m`. With `m = ⊤` and `H = (principalIdealHom K).range`,
   `artinMap.ker = principalIdealHom.range`, hence `Gal(L/K) ≃* ClassGroup (𝓞 K)` and
   unramifiedness everywhere, with no real-place or narrow-class-group hypothesis. Proved:
   `GlnArtin.exists_isHilbertClassField`, `GlnArtin.exists_artinTransport`.
2. **Ray class fields for every nonempty modulus.** Taking `H = rayIdeals m` gives a finite
   abelian extension unramified outside `m` with `Gal(L/K) ≃* RayClassGroup m`. We add
   `IsRayClassFieldDatum`, `exists_isRayClassField`, `exists_artinTransport_rayClass`,
   finiteness of `RayClassGroup m`, transport/formal recovery
   (`rayClass_galoisL_transportChar`, `rayClass_artin_formalL_recovery`), an abstract analytic
   interface `RayClassAnalyticInterface` with `rayClass_analytic_recovery`, and concrete
   nonempty modulus `(2)` ray class fields over `ℚ`, `Quad5`, `Quad2`.
3. **Real quadratic fields and unit/sign caveat.** For `Quad2 = AdjoinRoot (X²-2)` and
   `RealQuad5 = AdjoinRoot (X²-5)` we construct real embeddings via evaluation at `√2`, `√5`
   and prove `¬ NoRealEmbeddings`, yet unconditional Hilbert class fields and Artin transports
   exist by point 1. The modulus-`⊤` ray class field is instead the **narrow** class field
   (`exists_narrowRayClassField`); the conditional narrow→wide upgrade
   `isHilbertClassField_of_rayIdeals_top_eq` requires
   `rayIdeals ⊤ = principalIdealHom.range`. Equality is proved for totally imaginary fields
   (`isHilbertClassField_of_noRealEmbeddings`) but not for `ℚ(√2)`/`ℚ(√5)`.
4. **Arithmetic identifications and Catalog bridge.** For `K = ℚ(ζ₃)` we prove unconditionally
   `discr K = -3`, `finrank ℚ K = 2`, `IsPrincipalIdealRing (𝓞 K)` via Mathlib `three_pid`,
   `classNumber K = 1`, the self Hilbert class field datum, and that every Hilbert class field
   of `K` has relative degree `1`. For `Quad5`/`Quad23` we prove degree `2` and conditional
   class-number 2/3 and Hilbert-degree 2/3 theorems from named Minkowski/nonprincipality
   inputs. Formal recovery is specialized to `ZMod 2`, `ZMod 3` and the three fields.
   `GlnArtin/CatalogBridge.lean` restates the Round-19 Catalog character transport and proves
   its compatibility with `ArtinTransport.transportChar`.
## 1. New files and main declarations
### `GlnArtin/RayClass.lean` (332 lines)

- `rayIdeals_le_principalRange (m)` : `rayIdeals m ≤ (principalIdealHom K).range`.
- `exists_isHilbertClassField (K)` : global CFT with `m = ⊤`, `H = principalIdealHom.range`;
  uses `coprimeIdeals ⊤ = ⊤`, `idealClassEquiv`, and transports unramifiedness through each
  nonzero prime `w`. `exists_artinTransport (K)` converts it via `hilbertTransport`.
- `structure IsRayClassFieldDatum K H m` (`abelian`, `unramified` outside `m`,
  `artin : (H ≃ₐ[K] H) ≃* RayClassGroup m`); `rayClassTransport`.
- `exists_isRayClassField`, `exists_artinTransport_rayClass`: existence theorem at
  `H = rayIdeals m`; let `f = artinMap.comp (coprimeIdeals m).subtype`, prove
  `f.ker = (rayIdeals m).subgroupOf (coprimeIdeals m)`, and combine quotient isomorphisms.
- `finite_rayClassGroup`, `rayClassGroupFintype`, `rayClassAdditiveFintype`, typeclass
  `NonzeroModulus`, instances: from `relIndex_rayIdeals_ne_zero` and
  `Subgroup.isFiniteRelIndex_iff_relIndex_ne_zero`.
- `rayClass_galoisL_transportChar`, `rayClass_artin_formalL_recovery`:
  `galoisL (rayClassTransport h) zeta (transportChar ... χ) = classL zeta χ`, and formal
  `Lhat χ n = (Q̂(χ)/P̂(χ))(n^4)` agrees with the transported Galois-side coefficient.
- `structure RayClassAnalyticInterface G` (`L`, `coeff`, `hasSum_dirichlet` on `Re s > 1`);
  `rayClass_analytic_recovery` connects `I.coeff χ` to the formal quotient and `galoisL` when
  `I.coeff χ = classL zeta χ`.
### `GlnArtin/RealQuadratic.lean` (249 lines)

- `irreducible_X_sq_sub_two`, `irreducible_X_sq_sub_five` (rational-root criterion plus
  `¬ IsSquare (2/5 : ℚ)` by `norm_num`), `Quad2`, `RealQuad5`.
- `realEmbedding_quad2`, `realEmbedding_realQuad5` via `AdjoinRoot.lift` and `Real.sqrt`;
  `not_noRealEmbeddings_quad2`, `not_noRealEmbeddings_realQuad5`.
- `finrank_quad2`, `finrank_realQuad5 : finrank ℚ _ = 2`.
- Unconditional `exists_isHilbertClassField_quad2/_realQuad5`,
  `exists_artinTransport_quad2/_realQuad5`, and `exists_narrowRayClassField` at modulus `⊤`
  with specializations to both fields.
- `isHilbertClassField_of_rayIdeals_top_eq`: from `IsRayClassFieldDatum K H ⊤` and
  `rayIdeals ⊤ = principalIdealHom.range`, build the Hilbert datum via
  `coprimeIdeals ⊤ = ⊤`, `QuotientGroup.congr`, quotient equality, `idealClassEquiv`.
  `isHilbertClassField_of_noRealEmbeddings` discharges the equality for totally imaginary `K`.
### `GlnArtin/Arithmetic.lean` (341 lines)

- `discr_cyclotomic3 : discr = -3`, `finrank_cyclotomic3 : finrank = 2`,
  `isPrincipalIdealRing_cyclotomic3`, `classNumber_cyclotomic3 : classNumber = 1`;
  `isHilbertClassField_self_cyclotomic3`, `cyclotomic3HilbertTransport`,
  `finrank_self_cyclotomic3`, `card_galois_self_cyclotomic3`,
  `hilbertClassField_cyclotomic3_finrank_one`.
- `finrank_quad5`, `finrank_quad23 : finrank ℚ _ = 2`.
- `structure ClassNumberData K N`, `finrank_of_classNumberData`; generic
  `classNumber_eq_two_of_ne_one_le_two`, `classNumber_eq_three_of_bounds`.
- Named inputs `Quad5ClassNumberInputs : Prop := classNumber Quad5 ≠ 1 ∧ classNumber Quad5 ≤ 2`
  and `Quad23ClassNumberInputs : Prop := classNumber Quad23 ≠ 1 ∧ classNumber Quad23 ≠ 2 ∧
  classNumber Quad23 ≤ 3`.
- Conditional theorems `classNumber_quad5_eq_two`, `classNumber_quad23_eq_three`,
  `exists_isHilbertClassField_quad5_finrank_two`,
  `exists_isHilbertClassField_quad23_finrank_three`, `card_classGroup_quad5_eq_two`,
  `card_classGroup_quad23_eq_three`.
- `hilbert_artin_formalL_recovery_quad5/_quad23/_cyclotomic3` and
  `c2_artin_formalL_recovery`, `c3_artin_formalL_recovery`.
- `modulusTwo`, `modulusTwo_ne_bot`, `exists_isRayClassField_modulusTwo`,
  `exists_artinTransport_rayClass_modulusTwo`, specializations over `ℚ`, `Quad5`, `Quad2`.
### `GlnArtin/CatalogBridge.lean` (115 lines)

- Catalog-style `IdealClassCharacter`, `HilbertGaloisCharacter`, `classToGalois`,
  `galoisToClass`, inverse laws `classToGalois_galoisToClass` /
  `galoisToClass_classToGalois`, and `unramifiedGL1Correspondence`.
- `hilbert_finrank_one_iff_pid : finrank K H = 1 ↔ IsPrincipalIdealRing (𝓞 K)`.
- `addCharToIdealClassCharacter`, `classToGalois_addChar_transportChar`: the Catalog
  transport agrees with `ArtinTransport.transportChar (hilbertTransport hH)` after forgetting
  the unit wrapper; `transportChar_bijective_and_catalog`, `catalog_bridge_finrank_eq`.
## 2. Build, axioms and checks

From `~/newmath/lean/gln-artin/`:

```text
$ lake build
Build completed successfully (9013 jobs).
$ lake env lean scripts/check_axioms.lean > /tmp/opencode/axioms23.txt
# exit 0; 78 lines, all exactly:
# '...' depends on axioms: [propext, Classical.choice, Quot.sound]
$ grep -rnE '\b(sorry|admit|axiom|native_decide)\b' GlnArtin/
# no matches in new files
```

`GlnArtin.lean` imports `Hilbert`, `Concrete`, `RayClass`, `RealQuadratic`, `Arithmetic`,
`CatalogBridge`; `scripts/check_axioms.lean` checks the 3 gln CFT inputs, all 16 Round-22
declarations and 59 Round-23 declarations. `README.md` in the project was created/updated.
## 3. Limitations / exact open inputs

1. **Class numbers of `ℚ(√-5)` and `ℚ(√-23)` are conditional.** Not proved here; exact missing
   inputs are `Quad5ClassNumberInputs`/`Quad23ClassNumberInputs` (nonprincipality, Minkowski
   upper bounds, exclusion of `2` for `-23`). Still needed: identify the maximal order
   (`AdjoinRoot (X²+23)` is the nonmaximal order `ℤ[√-23]`, unlike `𝓞 Quad23 =
   ℤ[(1+√-23)/2]`), exhibit explicit nonprincipal prime ideals, formalize the Minkowski
   enumeration. Only conditional Hilbert degree 2/3 results are proved.
2. **Narrow/wide equality not proved for real quadratic fields.** Ordinary Hilbert fields now
   exist unconditionally (point 1), but the narrow→wide equality
   `rayIdeals ⊤ = principalIdealHom.range` is proved only for `NoRealEmbeddings` fields. No
   unit-signature, fundamental-unit or regulator computation is formalized.
3. **Analytic interface is conditional.** `RayClassAnalyticInterface` records the Dirichlet
   series identity on `Re s > 1` for a candidate analytic function; no Hecke continuation,
   Euler product or functional equation is proved, and gln `HeckeL` was not vendored.
4. **Chebotarev/Frobenius not connected.** `artin_reciprocity` and `chebotarev` are compiled
   and axiom-checked, but the wrapper does not yet prove
   `IsFrobeniusAbove v σ ↔ σ = artinMap L (ofPrime v)` for the constructed data or derive
   Chebotarev density for `transportChar`.
5. **Universe restriction.** gln CFT uses `K : Type` (universe 0); all wrappers are likewise
   restricted to `Type`. Catalog statements from `~/lean` (different toolchain) were restated
   and proved locally, not imported.
## 4. Next steps

1. Discharge `Quad5ClassNumberInputs` / `Quad23ClassNumberInputs` by formalizing the rings of
   integers, nonprincipal ideals and Minkowski bounds; then identify the degree-2/3 Hilbert
   class fields explicitly (`Quad5(i)`, splitting field of `X³-X-1`).
2. Connect `isFrobeniusAbove` with `rayClassTransport`/`hilbertTransport` via
   `artin_reciprocity`, then apply `chebotarev` to the class-group proportion `1/|Cl|` and the
   `ArtinTransport` orthogonality/recovery theorems.
3. Match `RayClassAnalyticInterface` to gln Hecke L-function coefficients
   (`heckeL_eq_lSeries`) to obtain an actual analytic equality rather than a conditional bridge.
4. For real quadratic fields, prove the narrow/wide kernel is the sign group
   `Kˣ/(Kˣ_+ · 𝓞_Kˣ)` (or exhibit a field with `rayIdeals ⊤ ≠ principalRange`) and formalize
   the regulator caveat.
