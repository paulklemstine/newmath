# Round 28 Track 2 Lean report: `D = -47` dihedral model and E8 zonal harmonic

**Date:** 2026-12-31. **Project:** `~/newmath/lean/berggren-zeta/` (Lean
`v4.28.0`, Mathlib path dependency). **Boundary:** `/home/raver1975/lean` was
read-only and untouched; all writes are under `~/newmath`.

## 1. Summary

Added two sorry-free modules:

- `BerggrenZeta/DihedralForestD47.lean` (497 lines): reduced forms of
  discriminant `-47`, reflection bijections and representation-count / formal
  `Z` equalities `Z_{Q2+}=Z_{Q2-}`, `Z_{Q3+}=Z_{Q3-}`, golden-ratio
  pole-residue algebra `1+(phi-1)-phi=0` with Galois conjugation, and finite
  `C_5` character orthogonality / symmetric combination algebra.
- `BerggrenZeta/E8HarmonicDelta.lean` (400 lines): corrected degree-8
  Gegenbauer polynomial `C_8^{(3)}`, a genuine Mathlib Fréchet-Laplacian proof
  `Laplacian.laplacian (zonal8 u) = 0` for unit `u` on
  `EuclideanSpace ℝ (Fin 8)`, and conditional E8 root-shell computations
  `P8(v)=144 ≠ 0` and zonal shell sum `103680` from the exact inner-product
  multiplicities `(126,56,56,1,1)`.

Updated `BerggrenZeta.lean`, `scripts/check_axioms.lean`, `README.md`, and
added Track-2 audit notes to `ERRATA.md`. `lake build` exits 0 (8041 jobs);
all checked declarations depend only on `[propext, Classical.choice,
Quot.sound]` (the pure integer reflection lemmas use only `[propext,
Quot.sound]`). No `sorry`, `admit`, `native_decide`, or new `axiom` occurs in
either new module.

## 2. Baseline and directive audit corrections

- **ParabolicSubmonoid is one-sided.** Round 27 proves summability at `19/20`,
  i.e. only an upper bound `δ ≤ 19/20`; there is no two-sided Hausdorff or
  abscissa bracket `0.68 < δ < 0.72` (false) and no lower bound in Lean. The
  parabolic file was not changed.
- **TwinForestD5 is finite/algebraic only.** It contains the `ZMod 2`
  class-label Fourier identity and split-prime local-factor algebra, not an
  analytic two-forest identity or genus pole cancellation theorem.
- **D = -47 baseline.** Forms and reflection symmetry are exact; analytic
  statements (`Z_Qj(s)` convergence, residue `2π/√47`, primitive `1/ζ(2s)`,
  identification with the two embeddings of LMFDB orbit `47.1.b.a`,
  entireness) remain outside Lean and are the module's stated gap.
- **Directive's `C_8^{(3)}` formula is wrong.** The directive quotes
  `1/2(3003 t^8 - 5460 t^6 + 3150 t^4 - 588 t^2 + 21)`. For `d=8`,
  `λ=(d-2)/2=3`, the actual Gegenbauer polynomial is
  `11520 t^8 - 16128 t^6 + 6720 t^4 - 840 t^2 + 15` (value `1287` at `t=1`);
  the quoted polynomial fails the Gegenbauer ODE
  `(1-t²)y'' - 7t y' + 112y = 0` (residual at `t=0` is `588`) and the 8D
  zonal Laplacian PDE. `E8HarmonicDelta.lean` uses the correct `C8`; see
  `ERRATA.md` §7.
- **E8 shell Lean scope.** The explicit 240-root set and distribution proof
  are not constructed; shell values are conditional on `E8RootShell R v`.
  Weighted theta modularity, `c_{P8}(n)=34560 τ(n)`, and the power-sum
  invariant equivalence are not formalized.

## 3. `DihedralForestD47.lean`: exact declarations and scope

Namespace `BerggrenZeta.DihedralForestD47`.

- **Forms/discriminant:** `Q1 x y=x^2+x*y+12*y^2`,
  `Q2p x y=2*x^2+x*y+6*y^2`, `Q2m x y=2*x^2-x*y+6*y^2`,
  `Q3p x y=3*x^2+x*y+4*y^2`, `Q3m x y=3*x^2-x*y+4*y^2` on `ℤ`,
  `disc a b c=b^2-4ac`, and `disc_Q1`, `disc_Q2p`, `disc_Q2m`, `disc_Q3p`,
  `disc_Q3m` all equal `-47`.
- **Symmetry/counts:** `Q2p_eq_Q2m_neg_y`, `Q2p_neg_y_eq_Q2m`,
  `Q2m_eq_Q2p_neg_y`, `Q3p_eq_Q3m_neg_y`, `Q3p_neg_y_eq_Q3m`,
  `Q3m_eq_Q3p_neg_y`; bijections `repEquivQ2m`, `primRepEquivQ2m`,
  `repEquivQ3m`, `primRepEquivQ3m` send `(x,y) ↦ (x,-y)`. Consequences:
  `repCount_Q2p_eq_Q2m`, `repCount_Q3p_eq_Q3m`,
  `primRepCount_Q2p_eq_Q2m`, `primRepCount_Q3p_eq_Q3m`,
  `formalZ_Q2p_eq_Q2m`, `formalZ_Q3p_eq_Q3m`,
  `primFormalZ_Q2p_eq_Q2m`, `primFormalZ_Q3p_eq_Q3m`.
- **Golden ratio:** `weight1 x=(x-1)/2`, `weight2 x=-x/2`,
  `phi_pole_residue_cancellation : 1+(phi-1)-phi=0`,
  `psi_pole_residue_cancellation` for `Real.goldenConj`,
  `goldenConj_eq_one_sub_goldenRatio : psi=1-phi`,
  `goldenRatio_quadratic : phi^2-phi-1=0` (and `goldenConj_quadratic`),
  `weight_sum_zero_at_phi : 1/2+weight1 phi+weight2 phi=0` (and at `psi`),
  Galois swap `weight1_one_sub`, `weight2_one_sub`,
  `weight1_goldenConj_eq_weight2_goldenRatio`,
  `weight2_goldenConj_eq_weight1_goldenRatio`.
- **Class combinations:** `L1Combination A0 A1 A2 = A0/2 + weight1 phi *
  A1 + weight2 phi * A2`, `L2Combination`; `L1Combination_diagonal_zero`,
  `L2Combination_diagonal_zero` prove the pole-residue coefficient vanishes
  on `A0=A1=A2`; `L1Combination_add_L2Combination` proves trace weights
  `A0-(A1+A2)/2`.
- **`C_5` characters:** `chi5 w : Fin 5 → ℂ := ![1,w,w²,w³,w⁴]`; under
  `hw : w^4+w^3+w^2+w+1=0`: `fifth_root_pow_five : w^5=1`,
  `fifth_root_ne_one`, `chi5_sum_zero : ∑ k, chi5 w k=0`,
  `chi5_sq_sum_zero : ∑ k, chi5 w k * chi5 w k=0`,
  `chi5_pow_five : chi5 w k^5=1`; pair sums
  `pair_sum_quadratic : (w+w^4)^2+(w+w^4)-1=0`, `pair_sum2_quadratic`,
  `pair_sums_add : (w+w^4)+(w²+w³)=-1`;
  `symmetricCharacterCombination`, `symmetricCharacterCombination_eq_pair_sums`,
  `symmetricCharacterCombination_half_classes`,
  `symmetric_coefficients_sum_zero : 1/2+(w+w⁴)/2+(w²+w³)/2=0`,
  `symmetricCharacterCombination_diagonal_zero`.

**Analytic gap.** No infinite Epstein series convergence, residue `2π/√47`,
primitive `1/ζ(2s)`, newform/modular identification, or entireness is proved.
The primitive fifth root is an explicit hypothesis (`hw`), not a constructed
root in `ℂ`; trig identities for `cos(2π/5)`/`cos(4π/5)` are not formalized.

## 4. `E8HarmonicDelta.lean`: exact declarations and scope

Namespace `BerggrenZeta.E8HarmonicDelta`; `E := EuclideanSpace ℝ (Fin 8)`.

- **Polynomials/zonal function:** `C8 t = 11520*t^8 - 16128*t^6 + 6720*t^4
  - 840*t^2 + 15`; `G s r = 11520*s^8 - 16128*s^6*r + 6720*s^4*r^2
  - 840*s^2*r^3 + 15*r^4`; `s u x=⟪u,x⟫_ℝ`, `r x=‖x‖^2`,
  `zonal8 u x=G (s u x) (r x)`;
  `zonal8_eq_C8 (hv : ‖v‖≠0) : zonal8 u v = ‖v‖^8 * C8 (⟪u,v⟫/‖v‖)`.
- **Derivative certificate:** partials `Gs,Gr,Gss,Gsr,Grr`, two-variable
  Fréchet derivatives `dG,dGs,dGr`, proved in `hasFDerivAt_G2`,
  `hasFDerivAt_Gs2`, `hasFDerivAt_Gr2`; first derivative
  `hasFDerivAt_zonal8`, second derivative `hasFDerivAt_H` /
  `fderiv_fderiv_zonal8`, Hessian action formula `dH_apply`.
- **Main theorem:**
  ```lean
  theorem BerggrenZeta.E8HarmonicDelta.zonal8_harmonic (u : E)
      (hu : ‖u‖ = 1) :
      Laplacian.laplacian (zonal8 u) = 0
  ```
  Proof expands `Laplacian.laplacian` in the standard orthonormal basis
  `EuclideanSpace.basisFun (Fin 8) ℝ` via
  `InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis`,
  `OrthonormalBasis.sum_sq_inner_left` and `sum_inner_mul_inner`, reducing to
  `Gss + 4*s*Gsr + 4*r*Grr + 16*Gr = 0`, closed by `ring`.
- **Shell structure:** `fiber R v c`; `E8RootShell R v : Prop` has
  `R.card=240`, `∀ r∈R, ‖r‖²=2`, `‖v‖²=2`, inner products in `{0,1,-1,2,-2}`,
  and counts `126,56,56,1,1` (`count_zero`, `count_one`, `count_neg_one`,
  `count_two`, `count_neg_two`).
- **Fiberwise sum:** `shell_sum_generic` proves for any `f`,
  `∑ r∈R, f ⟪r,v⟫ = 126 f 0 + 56 f 1 + 56 f(-1) + f 2 + f(-2)`;
  `shell_sum_of_E8RootShell` specializes it.
- **Shell evaluations:** `P8RootSum R v := (∑ r∈R, (r·v)^8) - 30*(‖v‖²)^4`;
  `P8RootSum_eq_144 : E8RootShell R v → P8RootSum R v = 144`
  (`624 - 480`); `e8_root_shell_P8_ne_zero : E8RootShell R v →
  P8RootSum R v ≠ 0`; `P8ZonalShell R v := ∑ r∈R, (‖v‖²)^4 * C8(⟪r,v⟫/2)`;
  `P8ZonalShell_eq_103680` (`16*(126·15 + 112·18 + 2·1287) = 103680 =
  720·144`).

**Limitations.** `E8RootShell` is an abstract hypothesis: no explicit
240-root E8 set, cardinality proof, inner-product distribution proof, lattice
model, shell enumeration, power-sum identity
`45/2 p2^4 - ... + 20160 e8`, harmonic theta modularity, or
`θ_{E8,P8}=34560 Δ` theorem is formalized. The shell values are exact finite
conditional computations.

## 5. Build, axioms, reproducibility

From `~/newmath/lean/berggren-zeta`:
```
lake build
# exit 0: Build completed successfully (8041 jobs)
lake env lean scripts/check_axioms.lean
# exit 0; all printed declarations use only [propext, Classical.choice, Quot.sound]
# (Q2p_eq_Q2m_neg_y / Q3p_eq_Q3m_neg_y use [propext, Quot.sound])
```

New declarations checked: `DihedralForestD47.Q2p_eq_Q2m_neg_y`,
`Q3p_eq_Q3m_neg_y`, `repCount_Q2p_eq_Q2m`, `repCount_Q3p_eq_Q3m`,
`primRepCount_Q2p_eq_Q2m`, `formalZ_Q2p_eq_Q2m`,
`phi_pole_residue_cancellation`, `goldenConj_eq_one_sub_goldenRatio`,
`goldenRatio_quadratic`, `weight_sum_zero_at_phi`,
`L1Combination_diagonal_zero`, `chi5_sum_zero`, `chi5_sq_sum_zero`,
`pair_sum_quadratic`, `symmetric_coefficients_sum_zero`,
`symmetricCharacterCombination_diagonal_zero`;
`E8HarmonicDelta.zonal8_eq_C8`, `zonal8_harmonic`, `P8RootSum_eq_144`,
`e8_root_shell_P8_ne_zero`, `P8ZonalShell_eq_103680`.

Forbidden-token check (`sorry|admit|native_decide|axiom`) over both new Lean
modules returns no matches. `BerggrenZeta.lean` imports both modules;
`README.md` has a Round-28 Track-2 section; `ERRATA.md` §7 records the false
`C_8^{(3)}` formula and the one-sided/conditional Lean scope.
