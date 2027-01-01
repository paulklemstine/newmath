# Round 20 — Catalog / AI-lab formalization audit

**Date:** 2026-12-30. **Read-only:** no file under `/home/raver1975/lean` was written.
**Scope:** `/home/raver1975/lean/Catalog` (same audited files in `docs/Catalog`; project
source root `~/lean/Catalog`, toolchain `leanprover/lean4:v4.28.0`). Scripts are under
`~/newmath/experiments/round20_*`; compilation was tested in a new standalone copy,
`~/newmath/lean/audit-catalog/` (same Mathlib path/rev as `rational-scale`).

## 0. Bottom line
* **Genuinely importable and kernel-checked in our audit copy:** `Algebra/WittenZetaLeadingResidue`,
  `Algebra/PGLQuotient/HeightZeta{RankTwo,General}` (+8-module chain), all six
  `Algebra/ReciprocalZeroHarmonics/*`, `Novelty/FunctionalEquationPrimitivity{,Deep}`,
  `Applications/Langlands/{IdeleClassGroup,EisensteinPole}`, `Applications/BSD/*`,
  `Applications/WeilDualitySign/*`, `Combinatorics/Elliptic{PointCount,SecondMoment}`,
  `Novelty/CyclotomicGL1Langlands`, `Novelty/SiegelWeilE8Theta*`,
  `Computation/BerggrenZeta{Seeds,Silver,Abscissa,Counting,Legs,Tauberian}`,
  `Applications/NahmSums/*`, `Algebra/SublevelZeroEqDivisors/*`,
  `Pythagorean/NumberTheory/HilbertClassField` (bundled `IsHilbertClassField`),
  `Novelty/HilbertClassFieldReciprocity` + `Algebra/IdealClassGroupBridge` +
  `Algebra/HilbertClassFieldLanglands`, and the `Catalog/NumberTheory/HilbertClassField*` chain
  kept under a `Catalog/` module prefix. Checked theorems use only
  `[propext, Classical.choice, Quot.sound]`.
* **Broken/stale:** the Möbius/oriented-zeta chain (`NumberTheory/Zeta`, `OrientedZeta`,
  `SpectralZeta`, `Factorization`, `OrientedDouble`, `Structure`, `DoubleCover`, `Obstruction`):
  `NumberTheory/Basic.lean` was overwritten by `QKummer` and no longer defines `Mobius.MInt`/
  `toZ`/`equivZ`; `Factorization` fails with auto-implicit `MInt` and `OfNat MInt 0`. Its
  `Catalog.` imports are also stale for the Lake source root.
* **Nonstandard axioms:** `Algebra/BerggrenPellComplete.lean` compiles but has **32
  `native_decide`** proofs; `#print axioms B2iter_1` gives
  `[Lean.ofReduceBool, Lean.trustCompiler]`. Avoid or replace by the clean `Computation/BerggrenZeta*`.
* **No genuine Catalog formalization yet for:** analytic zeta/Dedekind/Hecke `L`-functions,
  analytic Hecke/theta modular forms, algebraic-curve Jacobian/zeta, analytic explicit formula/
  Perron/Mellin inversion, or MZV/periods. Only finite/algebraic surrogates and graph-zeta analogues.

## 1. File/trust audit table (compiled in audit copy unless noted)
| File(s) (relative to `~/lean/Catalog`) | Status / axioms | Content & caveats |
|---|---|---|
| `NumberTheory/Zeta.lean`, `OrientedZeta`, `SpectralZeta` | **BROKEN** | No `sorry`, but `Factorization` fails because `MInt` is undefined in current `Basic.lean`; stale `Catalog.NumberTheory.*` imports. Unusable. |
| `Algebra/WittenZetaLeadingResidue.lean` | Built in Catalog + audit; standard | `RootInvariants`, `criticalExponent`, `gammaQuotient`, `universalLeadingResidue`, `HasLeadingResidueAt f s₀ R := Tendsto (fun s ↦ (s-s₀)*f s) (𝓝[>] s₀) (𝓝 R)`, `ordinary_residue_from_normalized`. Algebraic/real-analysis transfer only; no Witten series. |
| `Novelty/FunctionalEquationPrimitivity.lean` | Built; standard | Mathlib-only; `completedLFunction_central`, `rootNumber_reciprocity`, `completedLFunction_self_dual`, Gauss-sum primitivity criteria; identity-form reciprocity. |
| `Novelty/FunctionalEquationPrimitivityDeep.lean` | Built + audit; standard | Mathlib-only; prime `p`; `rootNumber_mul_rootNumber_inv : W χ * W χ⁻¹ = 1`, `rootNumber_ne_zero`, `completedLFunction_inv_eq`; genuine functional-equation upgrade. |
| `Applications/Langlands/EisensteinPole.lean` | Audit built; standard | `FrankeSL2Z.eisenstein_arithmetic_factor_residue : Tendsto (fun s => (s-1)*ζ(2s-1)) (𝓝[≠] 1) (𝓝 (1/2))`; `..._blows_up`. |
| `Applications/Langlands/IdeleClassGroup.lean` | Audit built; standard | Mathlib-only; `IdeleGroup`, `principalIdeles`, `IdeleClassGroupType`, `heckeCharEquiv : (C_K →* ℂˣ) ≃ {f : I_K →* ℂˣ // principalIdeles ≤ ker f}`. |
| `Algebra/HilbertClassFieldLanglands.lean` | Audit built; standard | Imports `Novelty.HilbertClassFieldReciprocity`, `Algebra.IdealClassGroupBridge`; `IdealClassCharacter`, `HilbertGaloisCharacter`, `classToGalois`, `galoisToClass`, inverse laws, `unramifiedGL1Correspondence`, `finrank_one_iff_ringOfIntegers_pid`; conditional on `e : Gal(H/K) ≃* Cl(𝒪_K)`. |
| `Catalog/NumberTheory/HilbertClassField{Intermediate,Descent}.lean` | Audit built under `Catalog/`; standard | `intermediate_isGalois`, `intermediate_degree_factorization`, `galoisEquivQuotient`, `artinImage`, `finrank_eq_index`, `character_descent`, `eq_bot_or_eq_top_of_classNumber_prime`, `classField`, `classFieldGL1Correspondence`. Unprefixed `Algebra/HilbertClassFieldIntermediate/Descent` fail (`NumberTheory.*` imports); `Algebra/HilbertClassFieldLanglands` builds. |
| `Pythagorean/NumberTheory/HilbertClassField.lean` | Audit built; standard | Mathlib-only bundled `IsHilbertClassField` (`finiteDimensional`, `galois`, `unramified`, `artin : Gal ≃* Cl(𝒪_K)`); `finrank_eq_classNumber`, `mul_comm`, `bijective_algebraMap_iff`, `IsHilbertClassField.self`, `ratIsHilbertClassField`; non-vacuous over ℚ/PID. |
| `Algebra/ReciprocalZeroHarmonics/{Core,Convergence,WindowDichotomy,PrimeChords,Rationality,GraphOperations}.lean` | All audit built; standard | Core: `harmonicSum`, `harmonicSum_eq_neg_deriv_div`, `ConjSymm`, `windowSum_real`, `criticalZero_pair_inv`, `pairedOrdinates`, `harmonicSum_pairedOrdinates_pos`. Convergence: `summable_renormalized_of_rvm`, `tendsto_pairedHarmonic`, `tail_bound_of_separated`, `not_summable_unpaired` (conditional on abstract ordinate lower bound `g n ≥ a(n+1)/log(n+2)`). Window: `windowSum_pairedOrdinates_eq_zero_iff`. Rationality/Graph use clean `Novelty.IharaZeta`. |
| `Algebra/PGLQuotient/HeightZetaRankTwo.lean` + `HeightZetaGeneral.lean` (8-file chain) | Audit built; standard | `heightZeta q d s`, `heightZeta_rank_two` (`s<2` rational formula), `heightZeta_rational_general` (rank `d`, rational in `q^{s/d}`), `heightZeta_unbounded_general`, `vertexVolume_rank_two`. Pure Mathlib+Catalog; combinatorial quotient, not Dedekind zeta. |
| `Computation/BerggrenZeta{Seeds,Silver,Abscissa,Counting,Legs,Tauberian}.lean` | All audit built; standard | Mathlib-only chain. `step/node/IsSeed/hyp/tri`, `node_injective`, `card_layer`, `seed_complete`, `nodeEquiv : List (Fin 3) ≃ {p // IsSeed p}`; `summable_zterm_iff : Summable (zterm s) ↔ 1 < s`, `zetaAbscissa_eq_one`; `N_theta : H ≥ 512 → H/50 ≤ N(H) ≤ 2H`; `abscissae_agree`; `hsum_unbounded`, `abscissa_ge_one_of_counting`. No analytic continuation/poles. |
| `Algebra/BerggrenPellComplete.lean` | Audit built; **nonstandard** | 32 `native_decide`; `B2iter_1` depends on `[Lean.ofReduceBool, Lean.trustCompiler]`. Finite B₂/Pell tables only. |
| `Applications/NahmSums/{Discriminant,DiscriminantSet,QPochhammer}.lean` | Audit built; standard | Mathlib-only; `NahmRank4.disc`, `det_congr`, `disc_invariant`, `realizable`, `target_characterization`, `qPoch`, `qPoch_natDegree`. Elementary algebra only; no Nahm q-series/modularity. |
| `Novelty/SiegelWeilE8Theta{,Deepening,Moebius}.lean` | Audit built; standard | Mathlib-only arithmetic: `rE8 n = 240*sigma 3 n`, `sigma_hecke_identity`, `sigma_hecke_Tp`, `rE8_hecke_Tp`, Möbius inversion, eigenform defect. No analytic theta/modular form. |
| `Novelty/{EichlerShimuraGL2,DeligneBoundGL2,ZetaModularity,GraphZetaGlobalRH,IharaZetaRamanujanRH,IharaZeta}.lean` | Audit built; standard | Local Euler-factor functional equations, Frobenius pair, graph-Ihara RH iff Ramanujan bound; finite/algebraic statements. `IharaZeta` clean (`native_decide` only in docstring). |
| `Applications/BSD/{FrobeniusTrace,FunctionalEquation,RankComputability}.lean`, `Applications/WeilDualitySign/{EigenvalueModel,CentralParity,AnalyticBridge,Structure,Witnesses}.lean` | Audit built; standard | `analyticRank_parity` from functional equation + root sign, `modelL`, `DualEigensystem.charPoly_functional_equation`, `rootSign`; model/conditional analytic-rank parity, not BSD. |
| `Combinatorics/{EllipticPointCount,EllipticSecondMoment}.lean` | Audit built; standard | Mathlib-only; finite-field elliptic curve `cardPoints`, `frobTrace`, `charSum`, `frobTrace_eq_neg_charSum`, `second_moment_frobTrace`, `sum_cardPoints_family`; usable curve point-count algebra. |
| `Novelty/CyclotomicGL1Langlands.lean` | Audit built; standard | Mathlib-only; `frobeniusIso : (ZMod n)ˣ ≃* Gal(ℚ(ζₙ)/ℚ)`, `dirichletToGalois`, `correspondence : DirichletCharacter n ≃* CyclotomicGaloisCharacter n`. |
| `Algebra/ClassGroupResidueDial*.lean`, `ClassGroupDial{Boundary,Tensor}.lean`, `Algebra/SublevelZeroEqDivisors/...` | Audit built; standard | `ResidueDial`, `dial20`, `dial84`, `dial20_84`, `dial_fails_at_23`; `sublevel_zero_eq_divisors` (32 lines, trivial). Finite computational lemmas. |
| `Novelty/GraphZetaGlobalRH`, `Bridges/PerronTheorem` | Source clean / audit built | `Bridges/PerronTheorem` is tropical/max-plus, not analytic Perron. `Speculative/AutoResearch/PerronTheorem.lean:112` has `sorry`. |
| `Shared/FourierFiniteAbelian.lean` | Source clean; Mathlib-only | `dft`, `idft`, `conv`, `dft_inversion`, `dft_conv`, `parseval`, `uncertainty`. `NumberTheory/Fourier{Additive,Cyclic}`, `FourierGroupAlgebra`, `FourierSubgroupDuality` use stale `Catalog.Shared.*` imports. |
| `NumberTheory/{CyclicClassGroupDescent,ClassFieldTransfer,ElementaryAbelianClassField,KleinFourClassField}.lean` | Source clean; **import-broken as located** | Import `Catalog.NumberTheory.HilbertClassFieldDescent` (and `Catalog.NumberTheory.SubspaceCounting`); need `Catalog/` layout or import rewrite. `Speculative/AutoResearch/KleinFourClassField` has actual `sorry`s. |
| `Novelty/{GaussianRigidCM,EisensteinRepresentation,QuadraticHecke}.lean` | Source clean | Not fully compiled: `QuadraticHecke` needs `Bridges/NumberTheoryBridge` (one `native_decide`); CM files need longer `RigidCY3*` chain. Useful CM prime-representation lemmas if deps copied. |

## 2. Corrections to earlier rounds (especially Round 12 leads)
1. **`NumberTheory/Zeta.lean`, `SpectralZeta.lean`, `OrientedZeta.lean` are not usable.**
   `NumberTheory/Basic.lean` is now `QKummer`; `MInt`/`toZ`/`equivZ` are absent everywhere in
   Catalog, `docs/Catalog`, and `Catalog_backup_dedup`; `Factorization` and dependents fail.
   `berggren-zeta/OrientedArea.lean` correctly re-implements the algebraic identity locally.
2. **`FunctionalEquationPrimitivity` survives; `Deep` is the useful upgrade.** Both are
   Mathlib-only, compiled, standard; shallow reciprocity is identity-form
   `Wχ·Wχ⁻¹·Λ = Λ`, `Deep` gives genuine `Wχ·Wχ⁻¹ = 1` for prime modulus and nontrivial χ.
3. **`WittenZetaLeadingResidue` is formal algebra/transfer, not a Witten zeta theorem.**
   `HasLeadingResidueAt` is an interface; no series convergence/continuation or actual
   leading-residue proof is present. `catalog-additions` B₂/G₂ instances are conditional on it.
4. **`ReciprocalZeroHarmonics` is clean and stronger than the Round 12 note.** All six files
   compile. `Convergence` takes the Riemann–von Mangoldt-type lower bound as hypothesis; it does
   not prove it for ζ. `Rationality`/`GraphOperations` use clean `Novelty.IharaZeta`.
5. **`BerggrenPellComplete` is not standard-axiom clean.** It has 32 `native_decide`; theorem
   `B2iter_1` depends on `Lean.ofReduceBool`/`Lean.trustCompiler`. Use `Computation/BerggrenZeta*`.
6. **Hilbert class field imports are path-sensitive.** Round 19's cited
   `Catalog.NumberTheory.HilbertClassField*` compile under a `Catalog/` module prefix (verified)
   but are not built in `~/lean/Catalog/.lake`; unprefixed `Algebra/HilbertClassFieldIntermediate/
   Descent` have mismatched `NumberTheory.*` imports. `Pythagorean/NumberTheory/HilbertClassField`
   is the clean self-contained bundled interface.
7. **No analytic Perron/explicit formula was found in Catalog.** `Bridges/PerronTheorem` is
   max-plus; `Speculative/AutoResearch/PerronTheorem` has `sorry`; the `gln` `ExplicitFormula`/
   `Perron` files cited in Round 12 are absent. No MZV/double-shuffle/period files exist.

## 3. Importable declarations by target area (exact names/types)
Paths are relative to `~/lean/Catalog` unless prefixed `Catalog/` for prefix-layout copies.
**Copying is feasible for all listed clean files:** copy the file plus its local import closure
into a new standalone project preserving relative module paths; Mathlib-only files need only
`require mathlib` (path `~/lean/Catalog/.lake/packages/mathlib`). For files with `Catalog.*`
imports, either copy under `<newProject>/Catalog/...` with `[[lean_lib]] name="Catalog"`
(verified), or rewrite imports locally.

* **Finite abelian groups / Dirichlet convolution.**
  `Shared/FourierFiniteAbelian.lean` (Mathlib only): `dft`, `idft`, `conv`, `dft_inversion :
  idft (dft f) = f`, `dft_conv`, `parseval`, `uncertainty`.
  `Algebra/SubgroupCountFiniteAbelian.lean` (Mathlib only): `card_subgroup_prod_of_coprime`,
  `card_subgroup_cyclic`. Our `rational-scale` already proves the needed general finite-abelian
  convolution/Fourier inversion (`gconv`, `fourier_gconv`, `fourier_inversion`,
  `seed_character_inversion_general`) and `NumberFieldClassGroup` (`dirConv`, `powScale`,
  `twisted`, `idealPairQ/R`, `twisted_idealPairR`, `numberField_classGroup_inversion`).
* **Zeta functional equation / L-functions.**
  `Novelty/FunctionalEquationPrimitivityDeep.lean`: `rootNumber_mul_rootNumber_inv :
  rootNumber χ * rootNumber χ⁻¹ = 1` (prime p, χ ≠ 1), `rootNumber_ne_zero`,
  `rootNumber_inv_eq_inv`, `rootNumber_sq_self_dual`, `completedLFunction_inv_eq`.
  `Novelty/FunctionalEquationPrimitivity.lean`: `completedLFunction_central`,
  `rootNumber_reciprocity`, `isPrimitive_inv`. `Applications/Langlands/EisensteinPole.lean`:
  residue `1/2` of `ζ(2s-1)` at `s=1`. `Applications/BSD/FunctionalEquation.lean`:
  `analyticRank_parity` (functional equation + analyticity at 1), `modelL_functional_equation`,
  `bsd_algebraic_rank_parity`. `Applications/WeilDualitySign/EigenvalueModel.lean`:
  `DualEigensystem`, `charPoly_functional_equation`, `rootSign_eq`,
  `functional_equation_of_no_neg_fixed`.
* **Hecke / theta / modular forms.**
  No analytic modular forms/theta series. Arithmetic surrogates:
  `Novelty/SiegelWeilE8ThetaDeepening.lean` (`sigma_hecke_identity`, `sigma_hecke_Tp`,
  `rE8_hecke_Tp`, `rE8_ge`); `SiegelWeilE8ThetaMoebius.lean` (`rE8_moebius_inversion`,
  `rE8_hecke_correction`); `Novelty/EichlerShimuraGL2.lean` (`eichlerShimura`,
  `heckePoly_factor`, `eulerFactor_factor`, `frobMatrix_eichlerShimura`);
  `Novelty/DeligneBoundGL2`/`ZetaModularity` (local functional equation/Weil bound).
  `Applications/Langlands/IdeleClassGroup.lean`: `heckeCharEquiv`;
  `Novelty/CyclotomicGL1Langlands.lean`: `correspondence` for ℚ(ζₙ).
* **Hilbert class field / Artin transport.**
  `Pythagorean/NumberTheory/HilbertClassField.lean` (Mathlib only): `IsHilbertClassField` with
  `artin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)`, `finrank_eq_classNumber`, `mul_comm`,
  `bijective_algebraMap_iff`, `IsHilbertClassField.self`, `ratIsHilbertClassField`,
  `rat_finrank_eq_one`. `Novelty/HilbertClassFieldReciprocity.lean`:
  `finrank_eq_classNumber`, `finrank_one_of_classNumber_one`, `witnessRat`.
  `Algebra/IdealClassGroupBridge.lean`: `subsingleton_classGroup_iff_isPrincipalIdealRing`,
  `classNumber_one_iff_pid`, `classGroup_trivial_iff_all_nonzero_ideals_principal`.
  `Algebra/HilbertClassFieldLanglands.lean`: `IdealClassCharacter`, `HilbertGaloisCharacter`,
  `classToGalois`, `galoisToClass`, `unramifiedGL1Correspondence`, inverse lemmas.
  `Catalog/NumberTheory/HilbertClassFieldDescent.lean`: `artinImage`, `galoisEquivQuotient`,
  `finrank_eq_index`, `finrank_top_eq_card`, `character_descent`, `intermediateFieldOrderIso`,
  `classField`, `classFieldGL1Correspondence`. All conditional on `e`/`h`; none constructs `H`.
* **Jacobian / function-field zeta.**
  `Combinatorics/EllipticPointCount.lean`: `cardPoints`, `frobTrace`, `charSum`,
  `frobTrace_eq_neg_charSum`, `charSum_twist`, `cardPoints_add_twist`, `sum_frobTrace`.
  `Combinatorics/EllipticSecondMoment.lean`: `second_moment_charSum`, `second_moment_frobTrace`,
  `sum_cardPoints_family`. `Applications/BSD/FrobeniusTrace.lean`: `traceSeq`, `pointCount`,
  `power_sum_recurrence`, `traceSeq_norm_le`. `Novelty/IharaZeta`/`IharaZetaRamanujanRH`/
  `GraphZetaGlobalRH`: graph/local-factor functional equation and RH/Ramanujan equivalence.
  `Combinatorics/Jacobian.lean` is a **graph** Jacobian (`TropicalRR.Jac`, chip-firing), not an
  algebraic-curve Jacobian; no curve `Jac(C)(F_q)`/Riemann–Roch formalization found.
* **Explicit formula / Perron / MZV / periods.** **None usable in Catalog.** No analytic
  Mellin/Perron contour theorem (`PerronTheorem` is tropical); no MZV/double-shuffle/period files.

## 4. External AI-lab module (family 384)
Per Round 13 (`round13/erh-384-check.md`), the genuine solution is at
`/tmp/opencode/openai-math-full/lean` (Lean `v4.34.1`, Mathlib rev `d13f23b7...`; separate from
Catalog v4.28.0). Verified: `OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis`,
`generalized_riemann_hypothesis`, `extended_riemann_hypothesis`, `exists_heckeLFunction`,
`exists_artinLFunction`, `dedekindZeta_criticalLine`, all with `[propext, Classical.choice,
Quot.sound]`. Usable as external RH/GRH/ERH input, but **not directly importable** into
Catalog/rational-scale (Lean/Mathlib version mismatch); port or keep as separate dependency.
`ComparatorChallenges/*.lean` contain deliberate `sorry` placeholders, not proofs.

## 5. New standalone Lean files already created under `~/newmath/lean/`
* `rational-scale/` — `RationalScale/{Seed,Values,Tuples,GroupRing,GroupRingGeneral,
  NumberFieldClassGroup,ClassGroupApplications,FunctionField}.lean`; README: 95 axiom-checked
  theorems, all standard, no `sorry`. **Keep/import:** general finite-abelian convolution/Fourier
  inversion, formal Dirichlet convolution/ideal-pair character factorization, ray/function-field
  wrappers, symbolic quadratic function-field reconstruction. Gaps: no analysis (convergence,
  Euler products, continuation), no Artin-transport files yet, ideal-gcd identity is a hypothesis,
  ray groups/curves are abstract finite abelian groups only.
* `berggren-zeta/` — 7 modules; `BerggrenZeta.berggren_closed_form` for `Re s > 1`:
  `∑ f(s,n) = ζ(s) L(s,χ₄) / ((1+2^{-s}) ζ(2s))`; `Zarith_closed_form`; `OrientedArea` has
  self-contained `spectralZetaC` identities and quarter-period zero. No `sorry`/native. Gaps:
  tree-combinatorial bijection `Z(s)=Zarith s` (fill from `Computation.BerggrenZetaSeeds`
  `nodeEquiv`), continuation beyond `Re>1`, poles/residues, legs/class-group/Witten area.
* `catalog-additions/` — new `Algebra/WittenZetaB2Instance.lean`,
  `Algebra/WittenZetaG2Instance.lean`, `Computation/BerggrenB2Spine.lean` plus copied deps.
  B₂/G₂ residues and `B2hyp_recurrence`/`B2iter_pyth` are useful, but copied
  `Algebra/BerggrenPellComplete.lean` has 32 `native_decide`; replace with
  `Computation/BerggrenZeta*` or rewrite finite checks with `decide`/`norm_num` for strict axioms.

## 6. Proposed three-project formalization roadmap (all under `~/newmath/lean/`)
1. **`rational-scale/` extension — Artin transport + formal number-field recovery (low–medium,
   1–2 weeks).** Copy `Pythagorean/NumberTheory/HilbertClassField.lean`,
   `Novelty/HilbertClassFieldReciprocity.lean`, `Algebra/IdealClassGroupBridge.lean`,
   `Algebra/HilbertClassFieldLanglands.lean`, and (prefix layout) `Catalog/NumberTheory/
   HilbertClassFieldDescent.lean`. Add `ArtinTransport`/`NumberFieldRecovery`: use
   `unramifiedGL1Correspondence`, `ArtinTransport`, `classNumber_one_iff_pid`,
   `idealPair_convolution_iff_twisted`, `numberField_classGroup_inversion`; prove formal
   `ℂ⟦X⟧` series inversion `Qhat = powScale 4 zeta * Phat` and instantiate transport via
   Hilbert files. No analytic assumptions proved; expose `HeckeArtinLData` interface.
2. **`berggren-zeta/` extension — tree/combinatorics bridge + height/Witten interface
   (low–medium, 1–2 weeks).** Copy unchanged `Computation/BerggrenZeta{Seeds,Silver,Abscissa,
   Counting,Legs,Tauberian}`; use `nodeEquiv`, `seed_complete`, `pt_of_seed`,
   `summable_zterm_iff`, `N_theta`; prove `treeZeta s = Zarith s` for `Re s > 1`. Add
   `Algebra/WittenZetaLeadingResidue` + clean B₂/G₂ instances; do not import
   `Algebra.BerggrenPellComplete` (native_decide). Remaining gaps: analytic continuation/poles
   and Witten leading-residue hypothesis.
3. **New `zeta-functional-forms/` — functional equations, finite-field curves, theta/Hecke
   arithmetic, zero-sum statistics (medium–high, 3–5 weeks).** Copy unchanged Mathlib-only/low-dep
   files: `Novelty/FunctionalEquationPrimitivity{Deep}.lean`,
   `Applications/Langlands/{IdeleClassGroup,EisensteinPole}.lean`,
   `Applications/BSD/{FunctionalEquation,FrobeniusTrace,RankComputability}.lean`,
   `Applications/WeilDualitySign/{EigenvalueModel,CentralParity,AnalyticBridge,Structure,
   Witnesses}.lean`, `Combinatorics/{EllipticPointCount,EllipticSecondMoment}.lean`,
   `Novelty/CyclotomicGL1Langlands.lean`, `Novelty/SiegelWeilE8Theta*.lean`,
   `Novelty/{EichlerShimuraGL2,DeligneBoundGL2,ZetaModularity}.lean`,
   `Algebra/ReciprocalZeroHarmonics/*`, `Algebra/PGLQuotient/HeightZeta*` (8-file chain),
   `Applications/NahmSums/*`. Targets: (a) package Mathlib `completedLFunction` + deep root-number
   reciprocity into Dirichlet-character functional equations/rank parity; (b) finite-field
   elliptic Frobenius trace/second moments + `analyticRank_parity`; (c) finite arithmetic
   Hecke/theta shadows (`rE8`, local Euler factors); (d) `ReciprocalZeroHarmonics` window
   dichotomy and `PGLQuotient` rational height zeta as formal analytic surrogates. Explicit
   non-goals/interfaces: no actual Hecke L-functions, analytic modular forms, curve Jacobian zeta,
   Perron/Mellin; keep as hypothesis structures. Exact imports/lemmas are listed in §3 and all
   test-built in the audit copy.

**Audit artifacts:** `~/newmath/experiments/round20_catalog_audit.py`, `round20_audit.txt/json`,
`round20_axioms*.txt`, `round20_import_chain.py`, `round20_deps.py`; build copy
`~/newmath/lean/audit-catalog/`.
