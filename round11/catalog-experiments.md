# Round 11 — catalog experiments: oriented spectral quotient and B₂ Berggren spine

**Date:** 2026-12-30. **Scope:** read-only audit of `/home/raver1975/lean/Catalog/`
(Lean v4.28.0) plus the standalone projects under `/home/raver1975/newmath/lean/`
(`berggren-zeta/` and `catalog-additions/`; `~/lean/Catalog` is left untouched).
**Scripts:** `~/newmath/experiments/pythagorean_zeta_round11_catalog.py` →
`~/newmath/experiments/output_round11_catalog.txt`.
**New Lean files (compiled, no `sorry`, standard axioms):**
1. `~/newmath/lean/berggren-zeta/BerggrenZeta/OrientedArea.lean` (Mathlib only; README updated; imported by
`BerggrenZeta.lean`).
2. `/home/raver1975/newmath/lean/catalog-additions/Computation/BerggrenB2Spine.lean` (imports
`Computation.BerggrenPellClassification`, `Algebra.BerggrenPellComplete`).

## 0. Summary

- **Task 1:** The oriented-double quotient is an **exact algebraic identity but trivial rewriting**:
  `spectralZetaC(s)=ζ(s)²(1-2^{-s})` by definition, and the area denominator comes from cancelling `1-2^{-2s}`
  between `SC(2s)` and `SC(4s)`. Proved cross-multiplied identity, quotient identity on nonzero domain, odd
  quarter-period zeros; numerics agree to `~10^{-61}`.
- **Task 2:** `FunctionalEquationPrimitivity*.lean` build but cover only Dirichlet-character reflection/root
  numbers (no `Z_prim=Z_all/ζ(ds)`, no scaled zeros). General theorem blocked on lattice-cone summability/Möbius
  inversion and Perron/continuation; finite algebraic core for B₂ formalized.
- **Task 3:** B₂ spine confirmed and strengthened in Lean: `b2Seed n=(1,0),(2,1),(5,2),(12,5),…` has
  `m²-2mn-n²=(-1)^n`, classifies all `m>0,n≥0` solutions; **hypotenuse** obeys `H(n+2)=6H(n+1)-H(n)`, while
  **pairs** obey `s_{n+2}=2s_{n+1}+s_n`. `B2iter n` is the triple of `b2Seed(n+1)`; leg difference `(-1)^n` all
  `n`; coverage checked to `m≤200000`.
- **Task 4:** Hilbert-class-field descent interface correct but all files fail to build (stale `Catalog.`
  imports); no concrete `ℚ(√−47)`, `Cl=C₅`, or Hilbert class field in Mathlib/catalog. Exact conditional target
  extracted.
- **Task 5:** `MoonshineTauHecke` builds (truncated formal q-series/τ checks). `LanglandsRamanujanTau` and
  `Bridges/NeuralCoding/LanglandsGL2` fail to build; the latter omits nebentypus `χ(p)`, so its prime-square
  recurrence is not directly applicable to `4.5.b.a`/`3.7.b.a`.

## 1. Task 1 — oriented spectral zeta and `Z_Δ`

Catalog facts (`NumberTheory/Zeta.lean`, `SpectralZeta.lean`, `OrientedZeta.lean`):
- `Zeta.lean` (`Mobius.MInt`): `zetaTilde=2ζ`; `zetaTilde_eq_tsum`, `zetaTilde_eulerProduct`,
  `mobiusRH_iff_riemannHypothesis`, `zetaTilde_ne_zeta_sq`.
- `SpectralZeta.lean` (`Mobius.OInt`): `spectralZeta`, `sheets_prime` (`1` over `p=2`, `2` over odd `p`),
  `spectralZeta_eq` (`1<Re s`): `ζ(s)²(1-2^{-s})`; `spectralZeta_eq_tsum`, `spectralZeta_two`,
  `periodPoint=(2π/log2)i`, `one_sub_two_cpow_periodPoint`, **`spectralZetaC s = ζ(s)²(1-2^{-s})`**,
  `not_orientedRiemannHypothesis`, `orientedRH_strip_iff`.
- `OrientedZeta.lean` (`Mobius`): `IsKFoldNorm`, `tsum_kFoldNorm`, `exists_kFoldNorm`,
  `kFoldRiemannHypothesis_iff`.
- **Build caveat:** all three fail `lake build` (`unknown module prefix 'Catalog'`, stale
  `Catalog.NumberTheory...` imports). No existing file edited; our file restates `spectralZetaC` self-contained.

With `SC(s)=ζ(s)²(1-2^{-s})`, `D(s)=(1+2^{-2s})ζ(4s)`:
```
SC(4s) ζ(2s)² = SC(2s) ζ(4s)² (1 + 2^{-2s})   [since 1-2^{-4s}=(1-2^{-2s})(1+2^{-2s})]
1/D(s) = SC(2s) ζ(4s) / (ζ(2s)² SC(4s));   Z_Δ = A/D = A SC(2s) ζ(4s)/(ζ(2s)² SC(4s)).
```
**Verdict:** genuine algebraic identity and **trivial** after unfolding `SC`; no new analytic continuation or
extra relation beyond `ζ(s)²(1-2^{-s})`. Odd quarter-periods `s=-(2m+1)(2πi/log2)/4` make `1+2^{-2s}=0` (poles
of `1/D`); even quarter-periods make both `SC(2s)` and `SC(4s)` vanish, so quotient needs derivative/limit at
those points (not formalized).

New file `BerggrenZeta/OrientedArea.lean` defines `spectralZetaC`, `periodPoint`, `quarterPeriod`, `areaDenom`,
`areaZeta`, `areaZetaSpectral` and proves:
- `spectralZetaC_four_mul_zeta_two`;
- `areaZeta_eq_spectralZeta (A) (s) (h2 : ζ(2s)≠0) (h4 : SC(4s)≠0)`;
- `one_add_two_cpow_quarterPeriod (m : ℤ) : 1 + 2^(-(2*quarterPeriod m)) = 0`;
- `areaDenom_factor_quarterPeriod_zero`.
**Build:** `cd ~/newmath/lean/berggren-zeta && lake build` succeeds (`✔ Built BerggrenZeta.OrientedArea`, `✔
Built BerggrenZeta`), axioms standard, no `sorry`.
**Numerics:** quotient identity at `s=2,3,2+i,3+2i,1.5+3.2i` rel err `≤1.6e-61`; `Z_Δ(2)=1/34` from
`A_all(2)=π⁸/302400` to 30 digits; odd quarter-periods `|1+2^{-2s}|≲10^{-60}`, `|SC(4s)|≲10^{-59}`, `|SC(2s)|≠0`
(`0.768,0.911,8.40,…`).

## 2. Task 2 — functional-equation primitivity files and scaled zeros

Both **build**:
- `Novelty/FunctionalEquationPrimitivity.lean` (`FEPrimitivity`): `isPrimitive_inv`,
  `completedLFunction_central`, `rootNumber_reciprocity` (identity form `W(χ)W(χ⁻¹)Λ(χ,s)=Λ(χ,s)`),
  `completedLFunction_self_dual`, `rootNumber_sq_self_dual`, `isPrimitive_addChar_of_gaussSum_ne_zero`,
  `not_isPrimitive_of_gaussSum_ne_zero`, `conductor_le_of_gaussSum_ne_zero`.
- `Novelty/FunctionalEquationPrimitivityDeep.lean` (`FEPrimitivityDeep`): `inv_even_iff`,
  `gaussSum_mul_gaussSum_inv_stdAddChar` (`χ≠1` mod prime `p`), `rootNumber_mul_rootNumber_inv : W(χ)W(χ⁻¹)=1`,
  `rootNumber_ne_zero`, `rootNumber_inv_eq_inv`, `rootNumber_sq_self_dual : W(χ)²=1`,
  `completedLFunction_inv_eq`.
- **Absent:** height-zeta summability/reindexing, primitive scaling `Z_prim=Z_all/ζ(ds)`, scaled zeros,
  Perron/analytic continuation. They cover analytic reflection for primitive Dirichlet characters mod prime
  only. General theorem blocked on infrastructure; our `OrientedArea.lean` formalizes the finite algebraic B₂
  local-factor cancellation (no `sorry`).

## 3. Task 3 — B₂ Berggren spine: catalog and all-`n` Lean theorems

Catalog files (all **build**):
- `Shared/CFPeriodNull.lean`: `CFState`, `step`, `Inv`, `inv_init`, `step_inv`, `pell_value`,
  `pell_pm_one_of_d_eq_one`, `cfRun`, `cfRun_inv`, `cfRun_pell`, `pell_unit_splits`,
  `negPell_odd_prime_factor_one_mod_four`, `cf_unit_norm_one_of_three_mod_four`, `cf_q_ge_fib`,
  `cf_partial_quotient_le_two_a0`, `sqrt_one_prime_pow`, `cf_channel_null_on_prime_powers`.
- `Computation/BerggrenPellClassification.lean`: `radial`, `seedDet_base_eq_zero_iff_radial`,
  `seedDet_eq_zero_of_onConic`, `pell_classification`, `dist_base_quantized`, `dist_pellOrbit`.
- `Computation/BerggrenHyperbolicGeodesics.lean`: `moveM`, `pellStep`, `pellOrbit`, `OnConic`,
  `moveM_moveM_eq_pellStep_two` (`moveM²=pellStep 2`), `gram_middle_spine_eq_one`, `middle_spine_not_collinear`,
  `dist_base_pellOrbit`, `pellStepLength`.
- `Algebra/BerggrenPellComplete.lean`: `B2iter`, `B2hyp`, finite `B2iter_0..4`, `B2hyp_0..4`, `pell_rec_0..2`,
  `B2_leg_diff_even/odd` (`n<5`), `B2iter_pyth_0..4`, `B2_char_poly_roots`, `pellSeq`.

New `Computation/BerggrenB2Spine.lean` (namespace `BerggrenB2Spine`) defines `b2Seed : ℕ → ℤ×ℤ` by `b2Seed
0=(1,0)`, `b2Seed(n+1)=moveM(b2Seed n)` and proves:
- `b2Seed_conic (n) : m²-2mn-n²=(-1)^n`;
- `pellOrbit_two_eq_b2Seed_even (j) : pellOrbit 2 j = b2Seed(2j)`;
- `b2Seed_complete (m n) (hm:0<m) (hn:0≤n) (h: m²-2mn-n²=1 ∨ …=-1) : ∃k, b2Seed k=(m,n)`;
- `B2iter_eq_seed (n) : B2iter n = triple of b2Seed(n+1)` (`(m²-n²,2mn,m²+n²)`);
- `B2hyp_recurrence (n) : B2hyp(n+2)=6B2hyp(n+1)-B2hyp(n)`;
- `B2_iter_leg_diff (n) : leg₂-leg₁=(-1)^n`; `B2iter_pyth (n)`;
- `b2Seed_even_dist (j) : dist (node (b2Seed(2j))) (node 1 0)=j·pellStepLength 2`.
**Build:** `cd /home/raver1975/newmath/lean/catalog-additions && lake build Computation.BerggrenB2Spine` succeeds; standard
axioms; no `sorry`.

**Round-10 correction:** pair recurrence is `s_{n+2}=2s_{n+1}+s_n`; `6,-1` is hypotenuse `H_n=m_n²+n_n²`
(`H_0=1,H_1=5,…`; `B2hyp n=H_{n+1}`). `b2Seed 0=(1,0)` is degenerate; `B2iter 0=(3,4,5)` is triple of `b2Seed
1`. Odd spine points are negative conic points and not on even geodesic (catalog
`gram_middle_spine_eq_one`/`middle_spine_not_collinear`).
**Numerics:** conic alternation `n<1000`, hyp recurrence `n<998`; enumeration of all solutions `m≤200000` gives
15 pairs exactly equal to generated set.

## 4. Task 4 — D=−47 Hilbert class field / D5 / class-group descent

Exact statements (all conditional on `e : (H ≃ₐ[K] H) ≃* ClassGroup (RingOfIntegers K)`):
- `Novelty/HilbertClassFieldReciprocity.lean` (**builds**): `finrank_eq_classNumber`,
  `finrank_one_of_classNumber_one`, `witnessRat`.
- `NumberTheory/HilbertClassFieldLanglands.lean`: `galoisGroup_commutative`, `classToGalois`, `galoisToClass`,
  `unramifiedGL1Correspondence`, `finrank_one_iff_ringOfIntegers_pid`,
  `all_nonzero_ideals_principal_of_finrank_one`.
- `NumberTheory/HilbertClassFieldIntermediate.lean`: `fixingSubgroup_normal`, `intermediate_isGalois`,
  `intermediate_galoisGroup_commutative`, `intermediate_degree_factorization`,
  `intermediate_finrank_dvd_classNumber`.
- `NumberTheory/HilbertClassFieldDescent.lean`: `restrictHom`, `artinImage`, `galoisEquivQuotient`,
  `finrank_eq_index`, `finrank_top_eq_card`, `character_descent`, **`eq_bot_or_eq_top_of_classNumber_prime`**,
  `intermediateFieldOrderIso`, `existsUnique_intermediateField`, `finrank_classField`, `classFieldGaloisEquiv`,
  `classFieldGL1Correspondence`.
- `NumberTheory/CyclicClassGroupDescent.lean`: `Subgroup.eq_of_card_eq_of_isCyclic`,
  `Subgroup.exists_card_eq_of_isCyclic`, **`existsUnique_intermediateField_finrank`**.
- `Applications/Langlands/IdeleClassGroup.lean` (**builds**): `IdeleGroup`, `ideleDiag`, `principalIdeles`,
  `IdeleClassGroupType`, `ideleDiag_injective`, `principalIdelesEquiv`, `ideleClass_mk_surjective`,
  `heckeCharEquiv`.

**Build/availability:** `NumberTheory/HilbertClassField*` and `CyclicClassGroupDescent` fail (stale `Catalog.`
imports); duplicate `Algebra/HilbertClassField*` still imports broken `NumberTheory` files. No `QuadraticField`,
`ℚ(√−47)`, `classNumber=5`, or Hilbert class field construction in Mathlib/catalog; round-9 D=−47 computations
are external Python.

Target:
```lean
theorem D47_HCF_no_intermediate (K H : Type*) [Field K] [NumberField K] [Field H]
    [Algebra K H] [FiniteDimensional K H] [IsGalois K H]
    (e : (H ≃ₐ[K] H) ≃* ClassGroup (RingOfIntegers K))
    (h5 : classNumber K = 5) (L : IntermediateField K H) : L = ⊥ ∨ L = ⊤ :=
  HilbertClassFieldDescent.eq_bot_or_eq_top_of_classNumber_prime K H e L
    (by rw [h5]; norm_num)
```
plus `CyclicClassGroupDescent.existsUnique_intermediateField_finrank` for `[IsCyclic Cl]`, and
`DihedralD5.typeObs`/`cosetObs` for `[1^5]`,`[5]`,`[1,2,2]`. Obstruction: constructing `K=ℚ(√−47)`, `Cl=C₅`, `H`
with Artin map.

## 5. Task 5 — moonshine/Hecke recurrences and CM newforms

- `Shared/MoonshineTauHecke.lean` (**builds**): `jQuot`, `exists_unique_jQuot`, `jQuot_stable`,
  `coeff_jQuot_head`, `tau_hecke_mul : τ(2)τ(3)=τ(6)`, `tau_hecke_prime_square : τ(4)=τ(2)²-2¹¹`,
  `tau_hecke_eight`, `tau_ramanujan_congruence` (mod 691, `n≤8`), `tau_ne_zero_below_nine`,
  `tau_deligne_bound_small`. Truncated `PowerSeries ℤ` (`deltaPart m`, `m≥7`), not analytic forms.
- `NumberTheory/LanglandsRamanujanTau.lean` (source; **fails** due `import
  Catalog.Shared.LanglandsTensorTransfer`): `hecke_unique`, `hecke3_unique`, `tau_four`, `tau_eight`,
  `tau_sixteen`, `symEuler_two_delta`, `hecke_cg_one_three`, `tau_clebsch_gordan`, `tau_ramanujan_normalised`
  (p=2 Satake/Hecke for `Δ`, no character field).
- `Bridges/NeuralCoding/LanglandsGL2.lean` (**fails**: unbound `HeckeEigenform`/`ModularGaloisCorrespondence`
  projections; imports only Mathlib). Printed `hecke_eigenvalue_p_squared :
  f.coeff(p²)=f.coeff(p)²-p^(f.weight−1)` omits nebentypus. For `4.5.b.a` (weight 5, level 4, χ₋₄) and `3.7.b.a`
  (weight 7, level 3, χ₋₃), good-prime recurrence is `a(p²)=a(p)²-χ(p)p^(k−1)` (e.g. `p=3`, `4.5.b.a` gives
  `a_9=81`). `Bridges/NeuralCoding/AutomorphicOracles.lean` defines `HeckeEigenform` with `fourier`, not
  `coeff`, no prime-power field; not directly instantiable. No working Lean recurrence for
  `4.5.b.a`/`3.7.b.a`/`47.1.b.a`; round-9 Python verifies q-expansions/traces.
- `Algebra/PGLQuotient/HeightZetaGeneral.lean` (`twZMass_succ`, `twZ_rational`, `heightZeta_rational_general`,
  `heightZeta_unbounded_general`) and `HeightZetaRankTwo.lean` (`heightZeta_rank_two`, `vertexMass_rank_two`,
  `heightZeta_rank_two_unbounded`): real-variable finite-field height zeta, not complex L-functions.
  `Applications/NahmSums/Discriminant.lean` builds (`det_congr`, `disc_invariant`, `disc_directSum_mul`,
  `realizable`). `NumberTheory/SolomonZeta/*` built check failed on stale imports; source has local
  index/multiplicity lemmas, no full `ζ_{Z²}(s)=ζ(s)ζ(s−1)` theorem.

## 6. Top 3 actionable theorems

1. **Oriented area denominator quotient (formalized):** `BerggrenZeta.areaZeta_eq_spectralZeta`,
`spectralZetaC_four_mul_zeta_two`, `one_add_two_cpow_quarterPeriod`. Use as algebraic packaging only; new
analytic claim would require even-quarter-period derivative limit (open).
2. **B₂ Berggren spine all-`n` package (formalized):** `b2Seed_conic`, `b2Seed_complete`,
`pellOrbit_two_eq_b2Seed_even`, `B2iter_eq_seed`, `B2hyp_recurrence`, `B2_iter_leg_diff`, `B2iter_pyth`,
`b2Seed_even_dist`. Replace finite checks in `Algebra/BerggrenPellComplete.lean`; specialize
`gram_middle_spine_eq_one` to odd spine.
3. **Twisted Hecke recurrence + D=−47 conditional tower (target):** define `HeckeEigenform` with `level, weight,
character, coeff`, prove `a(p²)=a(p)²-χ(p)p^(k−1)` for `p∤level`, instantiate `4.5.b.a`/`3.7.b.a`; prepare
`D47_HCF_no_intermediate` + `existsUnique_intermediateField_finrank` once `ℚ(√−47)`, `Cl=C₅` exist.

## 7. Build record

```text
cd ~/newmath/lean/berggren-zeta && lake build            # ✔ OrientedArea, BerggrenZeta; success
cd ~/newmath/lean/catalog-additions && lake build Computation.BerggrenB2Spine  # ✔ BerggrenB2Spine; success
python3 ~/newmath/experiments/pythagorean_zeta_round11_catalog.py  # output saved
```
**Buildable:** `Novelty.FunctionalEquationPrimitivity`, `...Deep`, `Shared.CFPeriodNull`,
`Computation.BerggrenPellClassification`, `Algebra.BerggrenPellComplete`, `Shared.MoonshineTauHecke`,
`Applications.Langlands.IdeleClassGroup`, `Novelty.HilbertClassFieldReciprocity`,
`Applications.NahmSums.Discriminant`, plus our two new files.
**Broken pre-existing:** `NumberTheory.Zeta`, `SpectralZeta`, `OrientedZeta`, `LanglandsRamanujanTau`,
`HilbertClassField*`, `CyclicClassGroupDescent`, `SolomonZeta.Index` (stale `Catalog.` prefix);
`Bridges.NeuralCoding.LanglandsGL2` (type errors/missing defs). No existing catalog file was edited.
