# Round 11 — scan of the *other* repositories

**Date:** 2026-12-30. **Scope:**  `/tmp/opencode/{openai-math-full,openai-math,gln,formal-math,formal-papers,crypto-notes}`.
**Target:** material combining with round 10 (rational-scale zeros, Witten B₂/G₂, class-group/Hecke/CM newforms, quarter-scaled
zeros, Lean chain). Every path was read or grepped; none fabricated.

## 0. Verdict

1. **No other repo states `Z_prim=Z_all/ζ(ds)`, the half-G₂ identity `R=dn(d+n)(d+2n)(d+3n)(2d+3n)`, or a Witten  B₂/G₂ identity.**
   Greps for `witten zeta`, `height zeta`, `primitive lattice`, `rational scale`, `ρ/4`, `area×side` in `CONTENTS.md`,
   `overview.tex`, `gln/ForMathlib`, `formal-papers/PaperLib`, `formal-math`, and 223 `crypto-notes` titles found none.
2. **Biggest external change: `openai/math` family 384 (ERH for Dedekind zeta, 11 Dec 2026), with a 631-file Lean  solution (0
   `sorry`, 0 `axiom`).** It puts all zeros of `ζ_K`, finite-order Hecke L over any number field, and finite-image Artin L on
   `Re=1/2`. This removes the RH hypothesis from scaled-zero transfer and gives zero-free `Re(s)>1/(2d)` for `ζ(ds)`; it does not
   address `Z_all` continuation/growth or state our principle.
3. **Formal ingredients are real but scattered:** PaperLib has the leading `ζ(d)^{-1}` primitive-lattice theorem,  ζ/Hecke explicit
   formulas, class-number residue formulas; gln has Perron-with-zeros, Dedekind/Hecke theta, `growth_of_functional_equation`, CFT,
   Hecke operators; formal-math/zeta23 has unconditional Weil EF and simple-zero density; formal-math/lattices has a formal `1/ζ(r)`
   nonprimitive probability.
4. **No source gives a primitive lattice-point error term with `ζ(ds)` zeros.** Existing primitive theorems are  leading-order only.
   Priority threat to the statement is low; classical Witten residues and Hardy–Wright are shared prior art.
5. **Honesty caveat:** `openai/math` is explicitly "raw research data" (README); the 384 solution has 0 `sorry` while
   `ComparatorChallenges/ExtendedRiemannHypothesis.lean` has the deliberate 3 statement `sorry`s. Files cited in gln/formal-papers
   have 0 `sorry`; formal-papers depends on Mathlib+TauCeti.

## 1. Summary table

| Repo | Size/state | Strongest match | Combination | Priority/conflict |
|---|---|---|---|---|
| `openai-math` | 764 papers/382 families, 255 docs; sparse Lean 2.9 GB | 384 ERH Dedekind/Hecke/Artin Lean (631 files); 003 zero-free 7/8; 387 Artin holomorphy/BSD; 023 Patterson cubic sums; 007 two-point; 030 imaginary-quadratic modularity | discharges RH in scaled-zero theorem; zero-free strip `Re s>1/(2d)`; 023/030 feed A₂/CM axis | threat to RH part only; none to rational-scale or G₂ identity |
| `gln` | Mathlib-only Lean, huge `ForMathlib/` | `Perron`, `ExplicitFormula/Growth`, `LFunction/Hecke`, `LFunction/Dedekind`, `ClassFieldTheory`, `Modular/Forms/Hecke`, `HeckeCharacter/InfinityType` | formal engines for Perron/zero sums, Dedekind/Hecke theta+FE, CFT, Hecke operators | no Witten/root-system zeta; no rational-scale statement |
| `formal-math` | 6 Lean projects; zeta23+lattices proved | zeta23: unconditional 2/3 on line, 1/2 simple, 3/4 distinct, `EF_lit_zeta`, `riemannVonMangoldt_zeta`; lattices: `gaussVector_prim` (`1/ζ(r)`) | non-cancellation/simple zeros for scaled EF; primitivity probability; zero-count template | no Dedekind/Hecke, no height zeta; exact covering radius absent (bounds only) |
| `formal-papers` | PaperLib on Mathlib+TauCeti | `PrimitiveCounting/HardyWright.lean` (`ζ(d)^{-1}` density); `ClassFieldHecke/DedekindZeta.lean` class-number residue; `HeckeAnalytic/ExplicitFormula.lean`; `ModularForms/EpsteinZeta`, `BinaryThetaLevel` | **best formal home** for D=−47 class-group theorem, Hecke/CM newforms, primitive leading term, explicit formulas | no rational-scale zeros; no primitive error; leading term classical |
| `crypto-notes` | 223 notes | only `000182-polynomial-factoring-under-grh/README.md` mentions GRH/Hecke zero-free strip | none direct; bibliographic context | no overlap |

## 2. `openai/math` — top 5

Roots: `/tmp/opencode/openai-math-full/`, `/tmp/opencode/openai-math/CONTENTS.md`; GitHub base
`https://github.com/openai/math/blob/main/`.

1. **Family 384 — ERH for Dedekind zeta (11 Dec 2026).** `lean/docs/384.md`;  `ComparatorChallenges/ExtendedRiemannHypothesis.lean`
   (lines 58, 81–85, 110–112), `HeckeArtin.lean`; solution `lean/OAI/NumberTheory/ExtendedRiemannHypothesis/` (631 files, 0 sorry):
   `Main.lean` `riemannHypothesis`; `LFunction/Hecke.lean` `heckeCriticalStrip_of_nonvanishing`; `LFunction/Artin.lean`
   `artinCriticalStrip_of_nonvanishing`; `LFunction/ClassFieldTheory.lean` `classFieldTheory : CFT.Full`; `Primes/Hecke.lean`
   `hecke_hasResidues`, `hecke_residue`; `Primes/Zeta.lean` `zeta_hasResidues`; `DedekindZeta.lean` `IsContinuation`, `order_one`.
   **Use:** zeros of `ζ(ds)` lie at `Re(s)=1/(2d)`, so `Z_prim=Z_all/ζ(ds)` has no zeros in `Re(s)>1/(2d)`; also CFT.Full and `ζ_K`
   residue support for the class-group theorem. Caveat: no statement about `Z_all` continuation.
2. **Family 003 — quasi-RH, zero-free `Re s>7/8` (30 Sep 2026).** `lean/docs/003.md`; Comparators  `QuasiRiemannHypothesis.lean`,
   `DirichletSevenEighths.lean`, `HeckeSevenEighths.lean`, `SiegelZeros.lean`. `ζ` and all Dirichlet L zero-free `Re s>7/8`;
   finite-order Hecke L over `Q(√−3)` too; uniform Landau–Siegel gap. **Use:** zero-free strip for the Eisenstein/A₂ character
   family and precursor to 384.
3. **Family 387/386 — Artin holomorphy, BSD, elliptic RH (25/19 Dec 2026).** `lean/docs/387.md`, `386.md`;  Comparators
   `NumberFieldBSD.lean`, `AbelianVarietyLFunctionNonvanishing.lean`, `EllipticCurveRiemannHypothesis.lean`,
   `ConjugateEigenformRanks.lean`, `EquivariantBSDRank.lean`. Artin holomorphy/RH for finite-image representations over all number
   fields; elliptic L zeros at `Re=1`; Galois-conjugate weight-2 eigenforms have equal analytic rank. **Use:** Artin
   factorization/equivariant rank template for class-group characters and CM newforms.
4. **Families 023/007/030 — Eisenstein cubic sums, multiplicative correlations, imaginary-quadratic modularity.**  023:
   `lean/docs/023.md`, `PattersonFirstMoment.lean`; primary Eisenstein primes, main term `(6/5)c_*X^{5/6}/log X`,
   `c_*=(2π)^{2/3}/(3Γ(2/3))`, angular cancellation. 007: `docs/007.md`, `OrdinaryTwoPointCorrelations.lean`,
   `OrdinaryElliott.lean`; Liouville correlation `O(X/(log X)^c)`, corrected Elliott. 030: `CONTENTS.md` 723–732 (no docs file);
   modularity over every imaginary quadratic field. **Use:** 023 is arithmetic on the A₂/Eisenstein lattice; 007 power-saving for
   Möbius error terms; 030 CM newforms.
5. **Families 015/029/032 + root-system and Pythagorean Lean files.** 015: `lean/docs/015.md`, `DukePrimeDegree.lean`  (ideal-class
   torus packet equidistribution); 029: `CONTENTS.md` 698–707 (Artin primitive roots); 032: `docs/032.md` (CM Hodge/Tate). Root
   systems: `lean/OAI/NumberTheory/BirchSwinnertonDyer/BSD/P7/MON/Yu/Basic.lean` defines `Roots`, `W`, `density`, `Exceptional`/G₂
   Cartan edge (`excEdge 2 0 1=3`); `.../Exceptional/Exceptional.lean` proves `Exceptional.contact_test`.
   `.../P6/CM23/Hypotenuse.lean` `triangle` gives primitive Pythagorean triples with `x*y=17 d^2` (a B₂-hypotenuse toy). **Use:**
   root data for a G₂ Witten instance; class-group packet equidistribution; finite B₂ arithmetic check.

## 3. `gln` — top 5

Root `/tmp/opencode/gln/`, Mathlib-only Lean; cited files 0 `sorry`.

1. **Dedekind/Hecke theta, series, gamma, Arakelov class group.** `ForMathlib/LFunction/Hecke/Theta.lean`: `theta`,  `effectivity`,
   `hecke_integral_formula`; `Hecke/Series.lean`: `hasSum_dedekindZeta`, `dedekindZeta_eq_ofLogDeriv_vonMangoldt`;
   `Hecke/GammaFactor.lean`: `dedekindGammaFactor_eq`; `Hecke/ArakelovClassGroup.lean`: `ArakelovClassGroup`, `logCovolume`,
   `canonical`; `Dedekind/Completed.lean`: `exists_entire_completed_dedekindZeta`, `dedekindXi_one_sub`. **Use:** theta/Mellin/FE
   chain and class-group Arakelov model; reusable for `L(s,χ)` for `Cl(Q(√−47))` and scaled-zero formalization on the character
   axis.
2. **Explicit-formula growth + Perron-with-zeros.** `ForMathlib/NumberTheory/ExplicitFormula/Growth.lean`:
   `growth_of_functional_equation`, `smallRight_of_poly`, `smallRight_Gammaℝ`; `Perron/Abstract.lean`:
   `norm_sum_sub_le_of_zeroFree`, `norm_sum_sub_le_of_exceptionalZero`; `Perron/Region.lean`: `norm_sum_sub_le_of_region`,
   `norm_sum_pole_le`; `Perron/Riesz.lean`: `integral_LSeries_kernel`, `integral_sub_poles`. **Use:** closest formal classical EF
   (poles/zeros in `1/2≤Re≤1`, Riesz kernel, zero-free region); after `s↦ds` it is the engine for `O(X^{1/(2d)+ε})`;
   `growth_of_functional_equation` matches hypothesis (L).
3. **Dedekind zeros / nonvanishing.** `ForMathlib/LFunction/Dedekind/Zeros.lean`: `RiemannHypothesis` for `dedekindXi  F`,
   `dedekindXi_eq_zero_iff`, `entireZeta_eq_sub_one_mul_dedekindZeta`, `entireZeta_one_ne_zero`, `entireZeta_ne_zero` for `Re s≥1`.
   **Use:** target statement for "all Dedekind zeros on `Re=1/2`" and 1-line nonvanishing; couples to family 384.
4. **Class field theory, Chebotarev, ray-class L-series.**  `ForMathlib/NumberTheory/ClassFieldTheory/Chebotarev.lean`:
   `chebotarev`, `hasBoundedErrorDensity_isFrobeniusAbove`; `Density/Equidistribution.lean`: `card_mul_primeSum_inClass`,
   `hasBoundedErrorDensity_inClass`; `Statements.lean` (`CFT.Full` parts); `RayLSeries/LimitAtOne.lean`: `rayClassZeta`,
   `exists_tendsto_rayLSeries`. **Use:** prime distribution/Frobenius input for the class-group theorem and Hecke newform Euler
   products; complements Arakelov class group.
5. **Hecke characters, infinity type, modular forms/Hecke operators.**  `ForMathlib/NumberTheory/HeckeCharacter/InfinityType.lean`:
   `InfinityType`, `eval`, `gammaFactor`, `IsFiniteOrderType`; `HeckeL/Theorems.lean`: `heckeL_eq_lSeries`, `heckeE_eq`,
   `norm_heckeL_le`; `HeckeLFunction/Theta/FunctionalEquation.lean`: `thetaSum_one_div`, `thetaAverage_sub_isBigO`;
   `Modular/Forms/Hecke.lean`: `heckeOperator`, `exists_heckeOperator`, `heckeCoeff_eq`, `map_heckeCoeff`;
   `Modular/Hecke/Isogeny.lean`, `Height.lean`. **Use:** weight-1/CM newform q-expansions, Hecke eigenvalues, Hecke characters of
   infinity type (character axis). No `witten`/representation-zeta theorem in gln.

## 4. `formal-math` — top 5

Root `/tmp/opencode/formal-math/`; zeta23 and lattices fully proved.

1. **Unconditional zero density (`zeta23`).** `zeta23/Zeta23/Unconditional.lean`:  `Zeta23.two_thirds_on_critical_line` (`≥2/3` on
   line), `half_simple_on_critical_line` (`≥1/2` simple on line), `three_quarters_distinct`; no hypotheses. `Zeta23/Final.lean`:
   `zetaEF : EF_lit zetaZeroConfig`, `riemannVonMangoldt_zeta`. **Use:** simple/distinct zero statistics and zero-density tail input
   for the scaled explicit formula.
2. **Weil explicit formula and zero counting (`zeta23`).** `Zeta23/ExplicitFormula.lean`: `EF_lit`, `weilTest`,  `prop_EF_of_lit`;
   `ExplicitFormula/Bridge.lean`: `explicitFormulaPaper_of_lit`; `WeilEF/Main.lean`: `EF_lit_zetaZeroConfig`; `RvM/Statement.lean`:
   `riemannVonMangoldt`; `RvM/CountByIntegral.lean`: `rectangleIntegral'_logDeriv_completedZeta_eq_Ncount`. **Use:** reusable
   argument-principle/EF template for a `Z_prim` explicit formula and scaled zero count `N_prim(T)`.
3. **Dirichlet-L analogue (`zeta23/ThmE`).** `Zeta23/ThmE/MainChi.lean`: `EF_lit_chi_L`; `ThmE/RvMChi.lean`:  `rvmChi`; final
   `ThmE`/`ThmDE` theorems give the same proportions for primitive `DirichletCharacter.LFunction χ`. **Use:** class-group
   quadratic/order-2 characters on the character axis.
4. **Primitivity probability (`lattices`).** `lattices/proof/QL/P03/Peel/Unfold.lean`: `gaussVector_prim` (Gaussian  lattice vector
   nonprimitive with probability `≤2^{-(d-1)}`, uses `riemannZeta d`), `gaussVector_le`, `unfold`, `tsum_prim_le`, `IsPrim`,
   `prob_not_prim_le`. **Use:** probabilistic shadow of `Z_prim=Z_all/ζ(ds)`; port to rank-2 chambers/B₂ and combine with angular
   moments. Only real-axis `riemannZeta (finrank)`, no height zeta.
5. **Covering radius (`lattices`).** `proof/QL/Algo/Lattice/Rat/Covering.lean`: `covering_transference` (Banaszczyk  transference);
   `proof/QL/Lattice/Reduce/Nearest.lean`: `IsNearest`, `distanceTo_le_sqrt_mul_lam`, `existsUnique_nearest`. **No exact
   covering-radius theorem**; bounds only. `vp-vnp`, `3sum-apsp`, `eth`, `isp-hilbert-spaces` have no number-theory overlap.

## 5. `formal-papers` — top 5

Root `/tmp/opencode/formal-papers/`, `PaperLib/`; cited files 0 `sorry`.

1. **Primitive lattice-point asymptotics via Möbius inversion.**
   `PaperLib/NumberTheory/GeometryOfNumbers/PrimitiveCounting/HardyWright.lean`: `hasSum_moebius_div_pow_natCast`,
   `tsum_moebius_div_pow_natCast` (`∑ μ(k)/k^d=1/ζ(d)`), `ncard_primitiveSet_inter_smul_eq_tsum_moebius`,
   `tendsto_ncard_primitiveSet_inter_smul_div_pow` (`ncard(primitive∩R•P)/R^d→ζ(d)^{-1} μ(P)/covol(L)`), `..._two` (`6/π²`),
   `..._four` (`90/π⁴`); `GaussDirichlet.lean`. **Use:** leading-order formal theorem of our primitivity operator; our
   `Z_prim=Z_all/ζ(ds)` is its Dirichlet-series refinement. No error/zeros here.
2. **Class-field/Hecke residue formula, class number–regulator ratio.**  `PaperLib/NumberTheory/ClassFieldHecke/DedekindZeta.lean`:
   `dedekindZeta_eq_prod_LSeries_primitiveArtinCharacter`, `dedekindZeta_residue_eq_mul_finprod_continuedLFunctionOfWeight`,
   `classNumber_mul_regulator_div_torsionOrder_ratio`, `..._complex`, `dedekindZeta_residue_hilbertClassField_eq_mul_finprod`,
   `dedekindZeta_residue_rayClassField_eq_mul_finprod`; `DedekindZetaZero.lean`: `analyticOnNhd_dedekindZetaC_compl_singleton`,
   `tendsto_sub_one_mul_dedekindZetaC_nhdsNE_one`; `HeckeAnalytic/RayClassAnalytic.lean` builds `AnalyticLFunctionData` (conductor,
   gamma factors, root number, polar order, degree). `SmallClassNumber.lean`, `ClassGroup/ClassNumberBounds.lean` classify class
   numbers 2/3 and Heegner/Baker–Heegner–Stark. **Use:** direct formal home for our D=−47 class-group theorem, Hilbert/ray class
   fields, CM newforms.
3. **Hecke explicit formula, zero-free region, zero density.** `ClassFieldHecke/HeckeAnalytic/ExplicitFormula.lean`:
   `hecke_smooth_explicit_formula` (smooth contour formula for every primitive ray-class character, arbitrary weight, `x>1`);
   `HeckeZeroExplicit.lean`: `heckeContinuation_and_zeroExplicit_corollaries` (prime ideal theorem, zero-free region, zero density,
   EF, Stark bounds); `HeckeAnalytic/HeckeMaster.lean`: `weiss_zero_density_with_repulsion`, `heckeTate_master_proof`. **Use:**
   analytic engine for scaled zeros `ρ/d` on the class-group/Hecke axis and for CM newform L-functions.
4. **Zeta explicit formula, Perron kernel, zero-free region.**  `NumberTheory/ExplicitPrimeAbundancy/ZetaExplicitFormula.lean`:
   `exists_psi_truncated_explicit_formula`, `exists_psi_sub_explicit_formula`; `HannExplicitFormula.lean`:
   `hann_explicit_formula_abs_le`; `PerronKernel.lean`, `WindowedPerron.lean`, `ZeroFreeRegion.lean`;
   `NumberTheory/LSeries/IntegratedExplicitFormula.lean`: `integral_psi_eq_explicit_formula`;
   `ZetaZeroCorrelation/RiemannVonMangoldt.lean` `riemannVonMangoldtMain`, `ZeroCounting.lean` `zetaZerosIoc`,
   `HilbertInequality.lean` `exists_hilbert_log_inequality`, conditional `exists_chebyshev_psi_sub_le_of_riemannHypothesis`.
   **Use:** template for `Z_prim` EF/error; still only `ζ`/Dirichlet L.
5. **Theta, Epstein zeta, weight-one/CM modular forms, Hecke eigenforms.**  `NumberTheory/ModularForms/EpsteinZeta.lean`:
   `epsteinZeta`, `epsteinTheta`, `epsteinLattice`, `covolume_epsteinLattice`, `dual_epsteinLattice`;
   `GeometryOfNumbers/LatticeTheta.lean`: `posDefTheta`, `posDefThetaShift` (multivariate theta reciprocity);
   `ModularForms/BinaryThetaLevel.lean`: `binaryFormLattice`, `thetaSeries_map`, `thetaSeries_slash_modularForm_frickeGL`
   (weight-one theta of binary forms); `JacobiTheta/LatticeThetaMinimal.lean` (hexagonal A₂ minimal theta);
   `HilbertRationalHecke.lean`: `heckeTCuspNat_ratToCuspForm_eq_smul`, `isHeckeEigenformAt_cuspFormToRat`; `HeckeCoordinates.lean`:
   `Newform.qExpansion_coeff_eq_heckeTCuspNat_div`; `HilbertNewform.lean`: `Newform.exists_prime_heckeEigenvalue_notMem_range_int`;
   `AlgebraicGeometry/ModularCurve/CuspidalClassNumber.lean`: `takagi_cuspidalClassNumber_Gamma1_prime`;
   `ClassFieldHecke/SingularModuli.lean` (CM/singular moduli/ring class fields). **Use:** theta/Epstein/weight-one/CM-newform source
   for the norm and CM side of the three-layer diagram; hexagonal minimality is A₂ counterpart of B₂ area.

## 6. `crypto-notes` and remaining scans

- `crypto-notes`: 223 notes, almost all crypto. Only adjacent item:  `notes/000182-polynomial-factoring-under-grh/README.md` (+
  `lean/`, `tex/`) discusses GRH and an announced Hecke-L zero-free strip as factoring input.
  `notes/000071-pke-from-sublinear-gap-bdd/` and `000012-pq-zcash/` are lattice cryptography, not height zeta. No
  primitive/theta/Witten/class-group material.
- `formal-papers` extras: `ClassFieldHecke/DeuringReduction.lean` (CM curves, supersingular), `BruinierOnoForms.lean`  (level-6
  forms), `ClassNumberOne/OrderClassification.lean` (Heegner/ring class fields).
- **No theorem anywhere gives primitive lattice-point error with `ζ(ds)` zeros**: PaperLib's primitive theorem is  leading-order
  (`HardyWright`); its theta/Epstein files are reciprocity/modularity; its explicit formulas are for ζ/Dirichlet/Hecke L.

## 7. Conflicts, duplication, priority threats

- **No duplication** of rational-scale zeros, quarter-scaled zeros, or G₂ `R`.
- **Priority threat to the RH hypothesis only:** family 384 (11 Dec 2026) claims ERH for all Dedekind/Hecke/Artin L;  `history.md`
  records Alpöge's 7 Dec 2026 announcement on families 383/384, and 384's intro disclaims priority and says it is independent. Treat
  384 as unverified concurrent work. If accepted, our scaled-zero theorem becomes unconditional in zero location (modulo `Z_all`
  continuation/growth), so **the explicit-formula/error-term content, not "conditional on RH", becomes the headline**.
- **Witten residues:** B₂ area is literally the classical Witten zeta of `so(5)`; leading residues are known (Weyl
  dimension/Solomon). The half-G₂ `R` identity and rational-scale interpretation are ours; root-system files (`openai Yu`, PaperLib
  Coxeter/Weyl) are infrastructure, not duplication.
- **Primitivity leading constant:** Hardy–Wright `ζ(d)^{-1}` is classical and already formalized in PaperLib; ours  is the
  height-zeta refinement. Cite it.
- **Naming traps:** gln has no Witten; `Witten` in openai/math hits only Gromov–Witten/virtual dimension;  `Pythagorean` in
  openai/math is a finite BSD/CM arithmetic lemma, not the B₂ height zeta.

## 8. Concrete next steps

1. **Class-group formal chain:** instantiate PaperLib `DedekindZeta.lean`  (`classNumber_mul_regulator_div_torsionOrder_ratio`,
   `dedekindZeta_residue_hilbertClassField_eq_mul_finprod`) at `D=−47`; combine with `HeckeAnalytic/RayClassAnalytic.lean` and gln
   `ClassFieldTheory/Chebotarev.lean`.
2. **Close (L):** gln `growth_of_functional_equation` for any FE of `Z_all`, family 384 for zero-free `Re(s)>1/(2d)`  of `1/ζ(ds)`,
   then gln `Perron/Abstract.lean` `norm_sum_sub_le_of_zeroFree` after `s↦ds`.
3. **Primitive error:** lift PaperLib `HardyWright.lean` to a height-zeta identity and apply Perron/EF modeled on
   `ExplicitPrimeAbundancy/ZetaExplicitFormula.lean`; zero sum indexed by `ρ/d` with coefficients `Z_all(ρ/d)/(ρ ζ′(ρ))`.
4. **Simple-zero input:** use zeta23 `half_simple_on_critical_line` / `three_quarters_distinct` / `EF_lit_zeta`; note  unconditional
   simple fraction is `1/2` (the `2/3` simple Challenge statement is the stronger conditional form).
5. **G₂ instance:** add G₂ Cartan/root data from openai `Yu/Basic.lean` (`Exceptional`/G₂ edge) to  `WittenZeta.b2`; paper-cite
   classical B₂ residues.
