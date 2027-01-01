# Round 20 — advanced AI-lab / external formal-math repository scan

**Date:** 2026-12-30. **Scope:** read-only scan of `/tmp/opencode/{openai-math-full,openai-math,
formal-papers,gln,formal-math,crypto-notes}`; no external repo or `~/lean` file was modified.
Reports/round20 and `~/newmath/experiments/round20_*` only. Family 384 is treated as baseline
(Round 13 kernel check) and is not re-audited here.

**Method.** Directory/line counts, declaration grep, and source-text verification. External
repos are unbuilt in this checkout (no `.lake` anywhere; only the old Round-13 copy
`/tmp/opencode/openai384-build` has a built Mathlib). A scan helper was written to
`~/newmath/experiments/round20_scan.py`.

## 1. Repo map and search stats

| Repo (commit) | .lean files / lines | Toolchain | Key relevant modules and status |
|---|---:|---|---|
| `openai-math-full` (`0364b3e06d`) | 256,818 / 45,618,017 | Lean 4.34.1 | Full proofs in `lean/OAI/` (256k files); `lean/ComparatorChallenges/` (948 challenge files), `docs/` (255); family 384 baseline; family 003 quasi-RH (`ComparatorChallenges/QuasiRiemannHypothesis.lean`), families 002/006/386/387 BSD/RH-elliptic. Not built. |
| `openai-math` (`0364b3e06d`) | 610 / 74,116 | — | Same commit, partial `lean/` only (`ComparatorChallenges` + `OAI` subset), `CONTENTS.md` 382 families. Use full repo for proofs. |
| `formal-papers` (`829bf655c`) | 43,617 / 39,137,385 | Lean 4.37.0 | `PaperLib/NumberTheory/`: `SelbergClass` 10/10,438; `SelbergZeta` 2/1,581; `ModularForms` 123/121,753; `MultipleZeta` 55/50,622; `FunctionField` 38/41,373; `HeckeAnalytic` 14/13,258; `ClassFieldHecke` 139/145,967; `LSeries` 108/99,461; `LFunctions` 50/52,381; `RiemannHypothesis` 14/10,401; `RiemannZeta` 36/37,078; `EpsteinZeta` 9/9,480. **Caveat:** 51 NumberTheory files declare `megatheorem` pillars (RH/GRH, Baker, motivic descent, etc.); avoid those as proved inputs. |
| `gln` (`9924a353b`) | 129,497 / 18,202,147 | Lean 4.34.1 | `ForMathlib` 767 files (class field theory, Perron, zero-free, L-functions, modular/Hecke, ray class fields); `PCurvature` 659; `ZilberPink` 939; huge `Results/` 1,742 and `Reciprocity` 5,016 unverified; `Challenge.lean` has 516 `sorry`s. Selected `ForMathlib` dirs have **0 `sorry`, 0 axioms** by grep. Not built. |
| `formal-math` (`6bb031d`) | 6,480 / 1,329,080 | mixed | `lattices` 4,328/894,633 (crypto/lattice papers, Lean 4.34.1); `zeta23` 326/103,032 (Lean 4.33.0-rc2); `eth` 1,052; `3sum-apsp` 434; `vp-vnp` 324; `isp-hilbert-spaces` 16. |
| `crypto-notes` (`a9d52cd52`) | 139,383 / 20,576,047 | mixed | 223 notes, 4,192 `.md`; note `000182-polynomial-factoring-under-grh` has 134 Lean files / 17,089 lines, formal GRH→factoring. No class-group/primitive-count improvement; no RH/zeta analytic library. |
| `~/newmath/lean/rational-scale` | local standalone | Lean 4.28.0 | Existing finite-group/class-group/function-field algebra; Mathlib pinned to Catalog. Separate toolchain from all AI-lab repos. |

**Key source hits beyond 384:** `gln` has a genuinely developed `ForMathlib/NumberTheory/
ClassFieldTheory` (existence, Artin reciprocity, Chebotarev) and Perron/zero-free L-function
machinery; `formal-papers` has the richest analytic/MZV/modular/function-field library
(but with megatheorems and a newer toolchain); `formal-math/zeta23` has a sorry-free explicit
formula/zero-counting development; `openai-math-full` additionally has family 003 quasi-RH
(zero-free `Re>7/8`) and BSD/RH-for-elliptic families, orthogonal to current 13–19 work.

## 2. Top 20 usable theorems/resources

Caveat common to all: none of these external repos was compiled in this scan. Unless stated,
paths were read directly; "0 sorry/axiom" means textual absence in that file/dir, not a kernel
audit of its transitive imports.

1. **Global class field theory: existence** — `gln/ForMathlib/NumberTheory/ClassFieldTheory/
   Existence/ExistenceTheorem.lean`, `ClassFieldTheory.existence_theorem`. Statement: for every
   number field `K`, modulus `m ≠ ⊥`, and subgroup `H` with `rayIdeals m ≤ H ≤ coprimeIdeals m`,
   there exist a number field `L ⊇ K`, abelian Galois, unramified outside `m`, with
   `(coprimeIdeals m).map (artinMap L) = ⊤`, `(artinMap L).ker ⊓ coprimeIdeals m = H`, and
   `normGroup L m ≤ H`. **Directly relevant** to our Hilbert-class-field/Artin-transport gap.
   No `sorry`/axiom in `ClassFieldTheory`; import chain is local `ForMathlib`; unbuilt.
2. **Artin reciprocity / Frobenius** — `gln/ForMathlib/NumberTheory/ClassFieldTheory/
   Reciprocity/ArtinReciprocity.lean`, `ClassFieldTheory.artin_reciprocity` (and
   `exists_isRayCharacter_of_galoisCharacter`). For every abelian `L/K` there exists `m₀` with
   ramified primes exactly dividing `m₀`, and for every `m₀ ∣ m`, every unramified prime has
   `IsFrobeniusAbove v σ ↔ σ = artinMap L (ofPrime v)`, `map artinMap = ⊤`, and
   `ker ⊓ coprimeIdeals m = normGroup L m`. No sorry/axiom in file.
3. **Chebotarev density with error** — `gln/ForMathlib/NumberTheory/ClassFieldTheory/
   Chebotarev.lean`, `ClassFieldTheory.chebotarev` (and `hasBoundedErrorDensity_isFrobeniusAbove`):
   prime sum differs from conjugacy-class proportion times `logPole` by `BoundedNearOne`, and the
   Frobenius set has the stated Dirichlet density. No sorry/axiom.
4. **Perron kernel identities** — `gln/ForMathlib/NumberTheory/Perron/Kernel.lean` and `Riesz.lean`:
   `integral_cpow_kernel` (exact kernel integral), `integral_cpow_pole_kernel` (residue/pole kernel),
   and `integral_LSeries_kernel` (`∑ b n * kernel = ...` on `Re σ ≥ 1/2`). Also
   `Perron/Explicit.lean: norm_rieszError_le_of_line` and `Unsmooth.lean:
   norm_sum_sub_le_of_rect`. These are the formal Perron/theta-kernel building blocks our
   Round-16–19 contour arguments currently state only on paper.
5. **Effective Perron + zero-free region** — `gln/ForMathlib/NumberTheory/Perron/Abstract.lean`,
   `Science.Perron.norm_sum_sub_le_of_zeroFree` and `..._of_exceptionalZero`: explicitly produce
   `c,C>0` such that for every `IsLFunction θ A D Q δ E b`, `ZeroFree c₀ Q E` (resp.
   `ExceptionalZero c₀ Q E β`), and `log Q ≤ K√log x`, one has
   `‖∑_{n≤y} b n − δ y‖ ≤ C x exp(−c√log x)` (exceptional-zero case adds `+ y^β/β`). Built on
   `ForMathlib/NumberTheory/ZeroFreeRegion/*` (7 files, 1,258 lines), including `ZeroFree.lean`
   `exists_zeroFree_or_exceptional`.
6. **Hecke L-functions of ray-class characters** — `gln/ForMathlib/LFunction/Hecke/Theorems.lean`,
   `Science.HeckeL.differentiableOn_heckeL`, `heckeL_eq_lSeries`, `heckeE_eq`: for a finite-order
   ray-class character `χ` modulo `q ≠ ⊥`, `heckeE χ s = (s-1) * heckeL χ s` and the Hecke
   L-function is entire when `χ ≠ principal`, extends the ideal Dirichlet series, and is bounded
   in vertical strips. Uses `ForMathlib/NumberTheory/HeckeL/*` (9 files).
7. **Completed Dedekind zeta via Arakelov theta** — `gln/ForMathlib/LFunction/Dedekind/
   Completed.lean`: `NumberField.exists_entire_completed_dedekindZeta` produces entire `ξ` with
   `ξ s = s(s-1) Γ_D(s) ζ_K(s)` for `Re s > 1` and `ξ(1-s)=ξ(s)` (`dedekindXi_one_sub`);
   `Hecke/Theta.lean`: `NumberField.ArakelovClassGroup.hecke_integral_formula` gives a Haar measure
   `ν` with `∫ theta c D exp(s logCovolume) dν = Γ_K(s) L(s)`. Strong template for our number-field
   L-function formalization.
8. **Hecke operators and q-expansions** — `gln/ForMathlib/Modular/Forms/Hecke.lean`,
   `Modular.heckeCoeff`, `Modular.heckeOperator`, `Modular.exists_heckeOperator`: `heckeOperator`
   is a finite coset sum `∑_{Z ∈ heckeReps M} slash ...`; `exists_heckeOperator` proves it maps
   arithmetic forms to arithmetic forms and gives the exact divisor-antidiagonal formula for its
   `ℓ`-th series coefficient (`∑ x ∈ M.divisorsAntidiagonal ...`). Pairs with rank-class theta
   work and formal Hecke-eigenvalue links.
9. **Unconditional Selberg-class Weil explicit formula** —
   `formal-papers/PaperLib/NumberTheory/SelbergClass/ExplicitFormula.lean`,
   `SelbergClass.SelbergLFunction.IsSelbergClass.weilExplicitFormula`: for `F` in the fully
   specified Selberg class (`Basic.lean`, structure `IsSelbergClass`) and
   `u ∈ C_c²(ℝ,ℂ)`, it proves the exact identity
   `∑'_ρ m_ρ · bilatFourier u ρ = m_F(bilatFourier u 0 + u 1) + (1/2π)∫ ... Γ'/Γ − prime sum`.
   No sorry/axiom/megatheorem in `SelbergClass/` (10 files); transitive imports unbuilt.
10. **Selberg zeta for compact hyperbolic surfaces** — `formal-papers/PaperLib/NumberTheory/
    SelbergZeta/CompactSurfacePillar.lean`, `selberg_compactSurface_analyticContinuation`: for every
    cocompact torsion-free `Γ ≤ PSL(2,ℝ)`, proves genus `≥2`, Gauss–Bonnet area, convergence of
    primitive-geodesic series for `Re σ > 1`, entire `selbergZeta Γ`, agreement with
    `selbergEulerProduct Γ` on `Re>1`, simple zero at `1`, and the phase-integral functional
    equation. `Defs.lean` defines `PrimitiveGeodesic`, `PrimitiveGeodesic.norm`,
    `selbergEulerProduct`, `simpleSelbergZeta`. No sorry/axiom in `SelbergZeta/`.
11. **Ray-class Hecke–Tate continuation** — `formal-papers/PaperLib/NumberTheory/
    ClassFieldHecke/HeckeAnalytic/RayClassAnalytic.lean`,
    `TauCeti.LFunctions.heckeTate_rayClass_continuation` (and `rayClassLFunctionData`): for every
    number field `K` and primitive ray-class character `χ`, constructs `AnalyticLFunctionData` with
    degree `[K:ℚ]`, conductor `|disc K| * |N(f)|`, exact polar divisor (`0` for `χ≠1`, `1/0+1/1` for
    trivial), Dirichlet agreement, meromorphic continuation, functional equation, finite order, and
    `differentiable_heckeLFunctionC` / `heckeLFunctionC_eq_LSeries`. No sorry/axiom in file.
12. **Ray-class Hecke smooth explicit formula + zero-free profiles** —
    `formal-papers/PaperLib/NumberTheory/ClassFieldHecke/HeckeAnalytic/ExplicitFormula.lean`,
    `TauCeti.LFunctions.hecke_smooth_explicit_formula`: smooth explicit formula for primitive
    ray-class Hecke L-functions, taking an `hHT` continuation hypothesis that is exactly discharged
    by item 11. Companion `HeckeAnalytic/SecB_6_1P2/RayClassB61.lean` proves
    `exists_classical_zeroFreeProfile_primitiveRayClass`,
    `norm_logDeriv_heckeLFunctionC_le_log_sq`, and
    `exists_isBigO_inv_heckeLFunctionC_one_line`. No sorry/axiom in these files.
13. **General L-function Lindelöf convexity and derivatives** —
    `formal-papers/PaperLib/NumberTheory/HeckeAnalytic/SecB_1/AnalyticLConvexity.lean`, in
    namespace `TauCeti.LFunctions.AnalyticLFunctionData`: `lindelofMu_feFactor`,
    `lindelofMu_lFunction`, `convexOn_lindelofMu_lFunction`,
    `exists_uniform_convexity_bound_lFunction`, `exists_uniform_convexity_bound_lFunction_half_one`,
    `lindelofMu_iteratedDeriv_lFunction_le`. Gives exact `max 0 (deg·(1/2−σ))` vertical exponent
    from functional equation and uniform strip derivative bounds. No sorry/axiom in file.
14. **Smoothed Perron kernel approximation** —
    `formal-papers/PaperLib/NumberTheory/ZetaMoments/SmoothedPerron.lean`,
    `RiemannZeta.smoothedPerronKernel` and
    `RiemannZeta.norm_smoothedPerronKernel_sub_max_log_le`:
    `‖(2π)⁻¹∫_{-H}^H u^{c+iy}/(c+iy)^2 dy − max 0 (log u)‖ ≤ u^c/H`; also conjugation,
    symmetry, left-plane `ζ'/ζ` bounds and `smoothedPerronKernel_nonvacuous`. Directly usable as
    the analytic kernel in our zero-sum/Perron formalization.
15. **Conditional RH ⇒ Lindelöf and explicit growth** —
    `formal-papers/PaperLib/NumberTheory/RiemannHypothesis/ConditionalBounds.lean`,
    `RiemannHypothesis.lindelofHypothesis`, `RiemannHypothesis.exists_norm_riemannZeta_le_of_half_lt_re`,
    `RiemannHypothesis.exists_norm_iteratedDeriv_logZeta_le_log_rpow`,
    `RiemannHypothesis.exists_norm_logDeriv_riemannZeta_le_log_rpow`. These are proved
    conditionally on the predicate `RiemannHypothesis` (available as a theorem from family 384);
    do not import `LSeries/RiemannHypothesis.lean` (its RH is an axiom-backed `megatheorem`).
16. **Modular-form L-functions, Mellin, level raising** —
    `formal-papers/PaperLib/NumberTheory/ModularForms/EisensteinLFunction.lean`,
    `ModularForm.isStrongFEPair_of_valueAtInfty_eq_zero`,
    `ModularForm.differentiable_L_of_valueAtInfty_eq_zero`,
    `ModularForm.Λ_eq_mellin_of_valueAtInfty_eq_zero`,
    `ModularForm.L_levelRaise` / `Λ_levelRaise`, plus character Eisenstein factorizations into
    Dirichlet L-functions. `ModularForm.eisensteinBasis` (`EisensteinBasis.lean`) gives explicit
    `E₄^a E₆^b` bases and Sturm determination. No sorry/axiom/megatheorem in these files.
17. **Binary theta / real-lattice theta / Epstein zeta** — `formal-papers/PaperLib/NumberTheory/
    ModularForms/BinaryThetaLevel.lean`: `binaryThetaSeries`, `binaryThetaForm`,
    `binaryThetaSeries_slash_Gamma0` (weight-one form transforms by `kroneckerSym (-D)`) and
    `qExpansion_binaryThetaSeries_coeff`; `ModularForms/JacobiTheta/LatticeTheta.lean`:
    `latticeTheta`, `covolume_toUnitLattice`, `latticeTheta_J_smul`, `latticeTheta_inv`;
    `EpsteinZeta/SquareLatticeZeta.lean`: `SquareLattice.epsteinZeta_origin_eq_four_mul_riemannZeta_mul_dirichletBeta`
    (`∑_{(m,n)≠0}(m²+n²)^{-s}=4ζ(s)β(s)`). No sorry/axiom in these files.
18. **MZV Hoffman algebra and level-2 finite identities** —
    `formal-papers/PaperLib/NumberTheory/MultipleZeta/MultipleEisenstein/DoubleShuffle.lean`,
    `PaperLib.MultipleEisenstein.hoffmanDescEval_multipleZeta_ds` (double-shuffle difference
    evaluates to zero on all descending Hoffman words), `hoffmanShuffle_hoffmanDescZ_pair`;
    `MultipleZeta/LevelTwoBlock.lean`, `MultipleZeta.finiteMultipleZetaLevelTwoList_replicate_two_one_replicate_two`
    and `finiteMultipleZetaLevelTwo_eq_bernoulli` (Hessami Pilehrood–Tauraso block formula in
    Kaneko–Zagier ring). `FiniteLevelTwo.lean` has `finiteMultipleZetaLevelTwoList_mul` and
    `finiteMultipleZetaLevelTwo_eq_bernoulli`. No sorry/axiom in these files.
19. **Function-field zeta/class number/Weil RH** — `formal-papers/PaperLib/NumberTheory/
    FunctionField/ZetaSeries.lean`: `TauCeti.zetaPolynomial`, `natDegree_zetaPolynomial`,
    `aeval_zetaPolynomial_functional_equation`, `eval_one_zetaPolynomial`
    (`L(1)=h_F=|Cl⁰|`); `HayesWeilRH.lean`:
    `PaperLib.Polynomial.norm_inv_root_hayesLPoly_eq_one_or_sqrt`
    (every inverse root has norm `1` or `√|F|`); `ClassFieldHecke/FunctionFieldL.lean`:
    `TauCeti.FunctionField.heckeCompleteL_re_eq_half_of_eq_zero` (RH for complete function-field
    Hecke L-functions) and `norm_root_heckeCompleteLRecipPoly_eq_sqrt`. No sorry/axiom in files.
20. **zeta23 explicit formula, zero counting, and 2/3 simple-on-line theorem** —
    `formal-math/zeta23/Zeta23/ExplicitFormula.lean` (`Zeta23.EF.EF_lit`,
    `prop_EF_of_lit`, `gamma_term`, `prime_term`), `ExplicitFormula/Bridge.lean`
    (`Zeta23.EF.explicitFormulaPaper_of_lit`), `Final.lean` (`Zeta23.thmA`, `thmB`, `thmC`,
    cumulative forms), `Main.lean`/`Final.lean` discharge EF, RvM, MV, Γ from Mathlib only.
    README/AUDIT claim 17 Challenge theorems proved sorry-free with standard axioms; **not
    rebuilt here**, toolchain is 4.33.0-rc2 (Mathlib rev different), and `Challenge.lean` itself
    intentionally contains primitive `sorry`s. Valuable as a proof/un-normalization template.

## 3. Ten concrete hypotheses/projects

1. **Artin transport + Hilbert class field (highest priority).** Combine our Round-17/19 `numberField_classGroup_inversion` / `ArtinTransport` blueprint with gln `ClassFieldTheory.artin_reciprocity` and `existence_theorem`: for `K` with Hilbert class field `H`, instantiate the class-group character ↔ one-dimensional Galois character correspondence, prove `L_K(s,χ)` equals the Artin L-function of `ρ_χ`, and use `chebotarev` to identify prime Frobenius classes; closes the analytic gap in `round19-blueprint.md` §3.
2. **Formal Perron unweighted theorem for `P_0`.** Combine our ideal-pair transform `P_0(s)=h^{-2}∑_{χ,ψ} L_K(3s,ψ)L_K(s,χψ^{-1})/L_K(4s,χ)` with gln `norm_sum_sub_le_of_zeroFree`/`exceptionalZero` and Perron `integral_cpow_pole_kernel`; prove a fixed-`K`, fixed-`χ` contour formula with explicit `O(X exp(−c√log X))` and recover `N(X)=R_1 X+3R_{1/3}X^{1/3}+O(X^{1/2+ε})` under family-384 ERH + formal convexity.
3. **Formal zero-sum / explicit formula for `Z_Δ`.** Use formal-papers `RiemannZeta.norm_smoothedPerronKernel_sub_max_log_le` and/or zeta23 `explicitFormulaPaper_of_lit` + `thmA`-style residue bookkeeping to formalize Round-19's `C_c^∞` zero-sum `Z_Δ=A/[(1+2^{-2s})ζ(4s)]`, including residues at `ρ/4`, `1/2`, `1/3`, `m` poles and `Z_Δ(0)=-3/8`; machine-check the residue list and a conditional explicit formula, keeping the infinite negative-tail hypothesis explicit.
4. **Mean-square via general L convexity + smoothed Perron.** Combine formal-papers `lindelofMu_lFunction`/`exists_uniform_convexity_bound_lFunction` and `RayClassB61.exists_classical_zeroFreeProfile_primitiveRayClass` with Round-19's `T^{165/119+ε}` bound and local-shell lemma; formalize the transfer `Z_Δ` line bound and/or Perron exponent `211/568`, leaving the new arithmetic input `N_j≪T^ε` as the sole open analytic lemma.
5. **Selberg-class instantiation for class-group L-functions.** Use formal-papers `SelbergClass.Basic` + `IsSelbergClass.weilExplicitFormula` to instantiate a Selberg-class object for `L_K(s,χ)` from item 11 and derive the spectral explicit formula for our `Q_k(s)`, `P_0(s)`; target conductor `|disc K|·|N(χ)|` and check `eulerProduct_bound`/`ramanujan` from ray-class data.
6. **Ray-class inverse theorem in Lean via ClassFieldHecke.** Combine Round-17 ray-class `P_0^m` and `ClassGroupApplications` with formal-papers `RayClassAnalytic`/`RayClassTheta.lean` (`rayClassIdealTheta_inv`) and gln `RayClassFields/Theorems.lean` (`exists_isRayClassField`, `exists_character_descend`); prove ray-class convolution/inversion for all moduli and identify `L_{A,m}(s,χ)` with `heckeLFunctionC` coefficients.
7. **Function-field inverse + class-number formula all `q`.** Combine our `C3` genus-2 example and `P_C(y)` reconstruction with formal-papers `TauCeti.ZetaSeries` (`eval_one_zetaPolynomial`, functional equation) and `HayesLFunction`/`HayesWeilRH`; formalize `P_0(x)=h^{-1}∑_χ Q̂(χ;x)/L_A(x^4,χ)` for `F_q[t]`, prove `L_A(1)=h` and function-field RH for every recovered `L_A`, and generalize Round-17 `F3` arithmetic to arbitrary `q`.
8. **MZV level-2 relation theorem.** Use formal-papers `MultipleZeta.HoffmanAlgebra`, `DoubleShuffle` (`hoffmanDescEval_multipleZeta_ds`) and `LevelTwoBlock` (`finiteMultipleZetaLevelTwoList_replicate_two_one_replicate_two`) to set up a finite-dimensional `ℚ`-module of level-2 MZV words; prove the combinatorial part of the Round-19 dimension formula (`5D−6`, extras `2D−2−⌊D/2⌋`, `2D−3−⌊D/2⌋`) and the DS+cusp+Hirose span, but do **not** use `MotivicDescent`'s `exists_canonical_motivicEulerSumRing` as a proved input (megatheorem/private axiom).
9. **Weight-one theta / class number / Shimura reciprocity.** Combine formal-papers `BinaryThetaLevel` (`binaryThetaForm`, `binaryThetaSeries_slash_Gamma0`) and `ClassFieldHecke/ShimuraReciprocity` (`complexMultiplication_ringClassField_parametric`) with our recovered class-group L-polynomials and Round-17 `D=-23` weight-one dihedral newform; construct the attached weight-one theta series, match its Hecke eigenvalues to `L_K(s,χ)` coefficients, and formalize the imaginary-quadratic analytic class-number formula.
10. **Selberg zeta/Maass foundation + theta lattice special values.** Use formal-papers `SelbergZeta` (`selberg_compactSurface_analyticContinuation`) and `ModularForms/MaassForm/Basic.lean` (`hyperbolicLaplacian`, `IsMaassCuspForm`) for a spectral/geodesic interface; use `EpsteinZeta` + `EisensteinBasis` for rank-2/square-lattice theta special values and an E8-lattice theta project for `Z_{E8}^prim(-2)`. Caveat: `SelbergZeta` is compact `Γ\ℍ` only; PSL(2,ℤ) Maass/Mayer determinants and `r_j` asymptotics are in no repo.

## 4. What is missing and feasibility

**No repo has:** (a) our class-group inverse theorem, primitive-pair `P_k`, `Q_k`, rational-scale
`P_0`, ray-class or number-field inverse identities; (b) a Lean link between recovered `L_K(s,χ)`
and Artin L-functions/Hilbert class fields (gln gives CFT/reciprocity, formal-papers gives Hecke
L-function continuation; the bridge is missing); (c) formalization of our `Z_Δ`, `Q_d`, Maass
Mayer determinants, or `A(ρ/4)` non-cancellation; (d) our `T^{165/119+ε}` mean-square or the local
shell bound; (e) general noncompact PSL(2,ℤ) Selberg/Maass spectral theory or transfer-operator
determinants; (f) level-2 MZV relation-dimension theorem, weight-16 relations, or Hirose/period-
polynomial cusp identities (formal-papers `MotivicDescent` is an unproved megatheorem pillar);
(g) E8/D4/A2 primitive negative theta values or E8 lattice conventions; (h) any complexity/crypto
speedup from class-group/primitive counts (crypto-notes 000182 is GRH polynomial factoring, not an
integer-factoring improvement; formal-math `3sum-apsp`/`eth`/`vp-vnp` are orthogonal).

**Import/adapt feasibility into standalone `~/newmath/lean/`:** current local project uses Lean
`v4.28.0` with Catalog Mathlib; gln/openai/lattices use `v4.34.1`, zeta23 uses `v4.33.0-rc2`,
and formal-papers uses `v4.37.0` with PaperLib+TauCeti. Direct import into the existing v4.28
project is not practical. Recommended: create a new standalone subproject (e.g.
`~/newmath/lean/ai-lab-bridge/`) on Lean v4.34.1/Mathlib rev `d13f23b7…` (matching gln and
openai; reusing the Round-13 Mathlib cache is easiest), vendor only the small dependency closures
for `ForMathlib/NumberTheory/ClassFieldTheory`, `Perron`, `ZeroFreeRegion`, `LFunction/Hecke`, and
port declarations one by one; keep v4.28 rational-scale project unchanged and bridge via copied
statements/interfaces. formal-papers and zeta23 are best treated as **statement/proof blueprints**
to port selectively (MZV/algebra parts are most portable; analytic parts depend on PaperLib/
TauCeti and may require re-proving in our Mathlib version). Do not import gln `Results/` or
formal-papers `LSeries/RiemannHypothesis.lean`/`MotivicDescent` megatheorems into trusted chains.

## 5. Honest notes

- All stats are `find`-based over the current snapshots; `openai-math-full` is the only repo with
  full proof bodies (the smaller `openai-math/lean` is a 610-file subset).
- I did not run `lake build` on any external repo. Textual checks: the proof-bearing Top-20 files (items 9–19) have 0 `sorry`, 0 `axiom`, 0 `megatheorem`; the warning files `LSeries/RiemannHypothesis.lean` and `GeneralizedRiemannHypothesis.lean` contain `megatheorem` pillars and were excluded from use; selected gln `ForMathlib` files have 0 `sorry`, 0 `axiom`, 0 `unsafe`. Transitive dependencies were not inspected and repos are unbuilt. zeta23 `Challenge.lean` has deliberate `sorry`s; its `Solution`/`Zeta23` status is from README/AUDIT, not a kernel run here.
- Exact declarations and statements were read from source at the paths quoted; no theorem names
  or URLs were invented. Where a source file relies on an explicit hypothesis (e.g. gln
  `IsLFunction`, `ZeroFree`, `ExceptionalZero`; formal-papers `hHT` in
  `hecke_smooth_explicit_formula`; zeta23 `EF_lit`/`RiemannVonMangoldt`) that hypothesis is named
  above, not silently discharged.
- Family 384 remains the only kernel-verified unconditional RH/ERH input from Round 13; family
  003 quasi-RH and the openai BSD/RH-elliptic families were noted but not audited or used here.
- `~/newmath/experiments/round20_scan.py` is the reproducible scan helper for counts/paths; the
  report itself is `~/newmath/round20/ai-lab-repos.md`.
