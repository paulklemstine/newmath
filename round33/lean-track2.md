# Round 33 Track 2 Lean report: QuaternionX015, QuaternionNormBounds, SiegelGramInvariance

**Date:** 2026-12-31. **Projects:** `~/newmath/lean/berggren-zeta/` (Lean `v4.28.0`, 22 modules) and `~/newmath/lean/prove2me-bridge/` (Lean `v4.33.1`, 12 modules; 34 total). **Boundary:** `/home/raver1975/lean` was not touched; all edits are under `~/newmath/lean/{berggren-zeta,prove2me-bridge}` and `~/newmath/round33`.

## 1. Summary

- Added `BerggrenZeta/QuaternionX015.lean` (519 lines): level-15 Eichler-order forms `Q15_0`, `Q15_1`, exact SOS positive definiteness, exact counts at `n=1..4`, exact constant `4` and normalized difference `(1,-1,-1,-1)`, formal `C_2` common-Eisenstein/residue cancellation.
- Added `BerggrenZeta/QuaternionNormBounds.lean` (405 lines): integer Cauchy–Schwarz, symmetric Gram forms, exact reduction-step identities/inequalities, integral Gram matrices for `4 Q15_0` and `8 Q15_1`, and division-free coordinate bounds.
- Added `Prove2meBridge/SiegelGramInvariance.lean` (307 lines): real `2 x 2` Gram matrix, Cauchy–Schwarz/PSD, `GL_2(Z)` determinant invariance, and even-lattice diagonal parity theorems.
- Updated `BerggrenZeta.lean`, `Prove2meBridge/NewmathLinks.lean`, both `scripts/check_axioms.lean`, both project `README.md` files.
- Both `lake build`s succeeded; both `check_axioms` runs exited `0`; zero `sorry`/`admit`/`native_decide`/new `axiom` in the three new files; all axioms are subsets of `[propext, Classical.choice, Quot.sound]`.
- Raw logs: `~/newmath/round33/output_round33_lean_track2_{berggren,bridge}_{build,axioms}.txt`.

## 2. `BerggrenZeta/QuaternionX015.lean`

Namespace `BerggrenZeta.QuaternionX015`; imports only `Mathlib`. Forms extracted from `experiments/output_round31_gkp_lossy.txt` lines 303–320 (LLL-reduced Gram determinant `225/16 = 15^2/16`; the printed Gram matrices have half-integer entries, the quadratic polynomials are integral):

```lean
def Q0 (x1 x2 x3 x4 : ℤ) : ℤ :=
  x1 ^ 2 + x2 ^ 2 + 4 * x3 ^ 2 + 4 * x4 ^ 2 + x1 * x4 - x2 * x3
def Q1 (x1 x2 x3 x4 : ℤ) : ℤ :=
  2 * x1 ^ 2 + 2 * x2 ^ 2 + 2 * x3 ^ 2 + 2 * x4 ^ 2 - x1 * x2 + x3 * x4
abbrev Q15_0 := Q0
abbrev Q15_1 := Q1
def Q0R (x1 x2 x3 x4 : ℝ) : ℝ := ...
def Q1R (x1 x2 x3 x4 : ℝ) : ℝ := ...
```

`Q15_0` is the principal class (one ideal of norm 2); `Q15_1` is the nonprincipal class (two ideals). Exact SOS certificates proved by `ring`:

```lean
lemma four_mul_Q0 (x1 x2 x3 x4 : ℤ) :
    4 * Q0 x1 x2 x3 x4 =
      (2 * x1 + x4) ^ 2 + (2 * x2 - x3) ^ 2 + 15 * x3 ^ 2 + 15 * x4 ^ 2
lemma eight_mul_Q1 (x1 x2 x3 x4 : ℤ) :
    8 * Q1 x1 x2 x3 x4 =
      (4 * x1 - x2) ^ 2 + 15 * x2 ^ 2 + (4 * x3 + x4) ^ 2 + 15 * x4 ^ 2
```

Positive-definiteness consequences: `Q0_nonneg`, `Q1_nonneg`, `Q0R_nonneg`, `Q1R_nonneg`, `Q0_eq_zero_iff`, `Q1_eq_zero_iff` (each zero locus forces all four coordinates zero), `Q0R_pos`, `Q1R_pos`, `Q0_pos_of_ne_zero`, `Q1_pos_of_ne_zero`.

Coordinate bounds `Q0_coord_bounds_of_le_four`, `Q1_coord_bounds_of_le_four` prove every integer representation of `n ≤ 4` lies in `{-2,-1,0,1,2}^4`; `repCount` over the 625-vector `boxList` is the full representation number for `n ≤ 4`:

| n | `repCount Q0 n` (`Q15_0`) | `repCount Q1 n` (`Q15_1`) | `thetaDiff n` | `normalizedDiff n = thetaDiff n / 4` | `f15Leading n` |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 0 | 4 | 1 | 1 |
| 2 | 4 | 8 | -4 | -1 | -1 |
| 3 | 0 | 4 | -4 | -1 | -1 |
| 4 | 12 | 16 | -4 | -1 | -1 |

Exact declarations: `repCount_Q0_1..4` = `4,4,0,12`; `repCount_Q1_1..4` = `0,8,4,16`; `thetaDiff`, `thetaDiff_values : (4,-4,-4,-4)`; `thetaDiff_eq_four_mul_f15Leading`; `normalizedDiff`, `normalizedDiff_values : (1,-1,-1,-1)`; `normalizedDiff_eq_f15Leading`; `f15Leading = (1,-1,-1,-1,0,...)`.

**Normalization/baseline correction.** Round 31's identity is `Θ(Q15_0) − Θ(Q15_1) = 4 f15`, not `f15`; the directive's tuple `(1,-1,-1,-1)` is the difference divided by the parity-forced constant `4`. `Q15_0` is the principal form with counts `(4,4,0,12)`, and `Q15_1` is the nonprincipal form with counts `(0,8,4,16)`; the Lean module states both the raw `thetaDiff` and the normalized tuple.

Formal common-Eisenstein/`C_2` cancellation: `common_eisenstein_cancellation` proves `(E n + (2:ℂ)*f n) - (E n - 2*f n) = 4*f n`; `classChar2 = [1,-1]`, `classChar2_sum_zero : ∑ t : Fin 2, classChar2 t = 0`, `classResidue R := ∑ t : Fin 2, classChar2 t * R`, `classResidue_zero : classResidue R = 0`, `shared_pole_residue_cancellation : (1:ℂ)*R + (-1:ℂ)*R = 0`. This models the two ideal classes of `O_15`; it is purely algebraic.

Honest scope: no proof of theta modularity, the all-`n` identity `Θ(Q15_0) − Θ(Q15_1) = 4 f15`, the Eisenstein decomposition `Θ(Q15_0) = E15 + 2 f15`, `Θ(Q15_1) = E15 − 2 f15`, or any residue theorem at `s = 1`.

## 3. `BerggrenZeta/QuaternionNormBounds.lean`

Namespace `BerggrenZeta.QuaternionNormBounds`; imports `SymplecticHermiteLadder`, `QuaternionX011`, `QuaternionX014`, `QuaternionX015`.

- Cauchy–Schwarz for `x y : Fin n → ℤ`: `dotZ x y = ∑ i, x i * y i`, `sqNormZ x = ∑ i, x i ^ 2`, and
  `theorem cauchy_schwarz_sq : (dotZ x y) ^ 2 ≤ sqNormZ x * sqNormZ y`
  (from `Finset.sum_mul_sq_le_sq_mul_sq`).
- Symmetric Gram forms: `bilin G x y = x ⬝ᵥ (G *ᵥ y)`, `qform G x = bilin G x x`, `normSq_eq_qform` (definitional agreement with `SymplecticHermiteLadder.normSq`), `bilin_swap`, `qform_add`, `qform_sub`.
- Reduction steps:
  ```lean
  theorem reduction_step_le {n} {G : Matrix (Fin n) (Fin n) ℤ}
      (hG : ∀ i j, G i j = G j i) (x y : Fin n → ℤ)
      (h : qform G y ≤ 2 * bilin G x y) : qform G (x - y) ≤ qform G x
  lemma qform_subScaled ... (k : ℤ) :
      qform G (subScaled x y k) = qform G x - 2 * k * bilin G x y + k ^ 2 * qform G y
  theorem reduction_step_mul_le ... (h : k ^ 2 * qform G y ≤ 2 * k * bilin G x y) :
      qform G (subScaled x y k) ≤ qform G x
  ```
  The `D_4` instantiation is `gramD4_symmetric`, `gramD4_reduction_step`.
- Integral Gram matrices: `gram4Q0` and `gram8Q1` are symmetric `4 x 4` integer matrices with `qform_gram4Q0 : qform gram4Q0 x = 4 * Q15_0 x`, `qform_gram8Q1 : qform gram8Q1 x = 8 * Q15_1 x`; the reduction steps are `gram4Q0_reduction_step`, `gram8Q1_reduction_step`, with nonnegativity `qform_gram4Q0_nonneg`, `qform_gram8Q1_nonneg`.
- Explicit division-free coordinate bounds:
  * `Q15_0_coord_sq_bounds : 15*x1^2 ≤ 16*Q0 ∧ 15*x2^2 ≤ 16*Q0 ∧ 15*x3^2 ≤ 4*Q0 ∧ 15*x4^2 ≤ 4*Q0`;
  * `Q15_1_coord_sq_bounds : 15*xi^2 ≤ 8*Q1` for all four coordinates;
  * `Q15_0_coord_sq_le_of_le`, `Q15_1_coord_sq_le_of_le` convert `Q ≤ N` into `15 xi² ≤ 16 N`, `4 N`, or `8 N`;
  * `Q15_0_coord_abs_le_of_le_four : |x1|≤2 ∧ |x2|≤2 ∧ |x3|≤1 ∧ |x4|≤1`;
  * `Q15_1_coord_abs_le_of_le_four : |x1|≤1 ∧ |x2|≤1 ∧ |x3|≤1 ∧ |x4|≤1`;
  * division-free helpers `abs_le_two_of_fifteen_mul_sq_le_sixtyfour`, `abs_le_one_of_fifteen_mul_sq_le_thirtytwo`, `abs_le_one_of_fifteen_mul_sq_le_sixteen`.

SQIsign relevance (documented in the module docstring): these are exact integer norm-reduction and short-vector-box bounds for positive-definite quaternary forms attached to quaternion orders, the arithmetic used in SQIsign-style isogeny computations. No SQIsign algorithm or security claim is formalized.

## 4. `Prove2meBridge/SiegelGramInvariance.lean`

Namespace `SiegelGramInvariance`; imports `Mathlib`. For `v1 v2 : Fin d → ℝ`, `dotR v w = ∑ i, v i * w i`, `normSqR v = ∑ i, v i ^ 2`, `gram11`, `gram12`, `gram21`, `gram22`, and `gramMatrix v1 v2 = !![dotR v1 v1, dotR v1 v2; dotR v2 v1, dotR v2 v2]`.

- **PSD via Cauchy–Schwarz:** `dotR_comm`, `dotR_self_eq_normSqR`, `cauchy_schwarz_sq`, `det_gramMatrix_eq : (gramMatrix v1 v2).det = normSqR v1 * normSqR v2 - (dotR v1 v2)^2`, `gram11_mul_gram22_sub_gram12_sq_nonneg : 0 ≤ gram11 v1 v2 * gram22 v1 v2 - gram12 v1 v2 ^ 2`, `det_gramMatrix_nonneg`, `gramMatrix_isHermitian`, `dotProduct_gramMatrix_mulVec : star x ⬝ᵥ (gramMatrix v1 v2 *ᵥ x) = ∑ i, (x 0 * v1 i + x 1 * v2 i)^2`, and `gramMatrix_posSemidef : (gramMatrix v1 v2).PosSemidef`.
- **Unimodular invariance:** `liftInt2 (U : Matrix (Fin 2) (Fin 2) ℤ) : Matrix (Fin 2) (Fin 2) ℝ`; `det_liftInt2 : (liftInt2 U).det = (U.det : ℝ)`; `det_conj_transpose_mul : ((liftInt2 U)ᵀ * T * liftInt2 U).det = T.det * ((U.det : ℝ)^2)` via `Matrix.det_mul`/`Matrix.det_transpose`; `det_conj_transpose_mul_eq_of_det_pm_one : U.det = 1 ∨ U.det = -1 → ((liftInt2 U)ᵀ * T * liftInt2 U).det = T.det`.
- **Even-lattice diagonals:** `dotInt v w = ∑ i, v i * w i`; `even_sq_sub_self : Even (a^2 - a)` (from `Int.even_mul_pred_self`); `dotInt_self_parity : Even (dotInt v v) ↔ Even (∑ i, v i)`; `gramInt`, `IsEvenLattice L := ∀ v ∈ L, Even (dotInt v v)`, and `evenLattice_gramInt_diag_even : IsEvenLattice L → v1 ∈ L → v2 ∈ L → Even (gramInt v1 v2 0 0) ∧ Even (gramInt v1 v2 1 1)`. Stronger Gram-form statement: `qformInt G v = v ⬝ᵥ (G *ᵥ v)`, `even_qform_gram_diag_even : (∀ v : Fin n → ℤ, Even (qformInt G v)) → ∀ i, Even (G i i)` (evaluate at the standard basis vector). Real lift: `toRealVec`, `dotR_toRealVec`, `gramMatrix_toRealVec_eq_map_gramInt`, `evenLattice_realGram_diagonal_even` giving `∃ m : ℤ, gramMatrix (toRealVec v1) (toRealVec v2) 0 0 = 2*m` and similarly for `1 1`.

**Even-lattice nuance.** `v·v = ∑ v_i²` is congruent to `∑ v_i` modulo 2, so an arbitrary pair of integer vectors does **not** have even squared norm. The theorem is therefore stated for vectors in an even lattice (`∀ v ∈ L, Even (dotInt v v)`) or for a Gram form with `∀ v, Even (qformInt G v)`; under that hypothesis the diagonal entries are even, while the off-diagonal entries need not be (e.g. the `A_2` Gram matrix has diagonal `2` and off-diagonal `-1`). The module does not claim every lattice is even.

## 5. Integration and hygiene

- `BerggrenZeta.lean` imports `BerggrenZeta.QuaternionX015` and `BerggrenZeta.QuaternionNormBounds` and documents Round 33 additions.
- `Prove2meBridge/NewmathLinks.lean` imports `Prove2meBridge.SiegelGramInvariance` and re-exports `siegel_cauchy_schwarz_sq`, `siegel_gram_posSemidef`, `siegel_gram_det_nonneg`, `siegel_gram_det_conj`, `siegel_gram_det_unimodular`, `siegel_evenLattice_gramInt_diag_even`, `siegel_even_qform_gram_diag_even`, `siegel_evenLattice_realGram_diagonal_even`.
- Both READMEs document the new modules and exact declarations.
- Forbidden-token scan over the three new files: `grep -nE "sorry|admit|native_decide|^axiom |[^a-zA-Z]axiom " ...` returned no matches (exit 1).
- The only build warnings are pre-existing project linter warnings in `BerggrenZeta/FiniteProduct.lean`, `Definitions/...`, `Prove2meBridge/FractionalTorusHeatTrace.lean`, and `Prove2meBridge/NewmathLinks.lean:86`.

## 6. Build and axiom audit (exact commands, exit codes)

```bash
cd ~/newmath/lean/berggren-zeta
lake build
# Build completed successfully (8049 jobs).
# EXIT:0
lake env lean scripts/check_axioms.lean
# 246 declarations checked; EXIT:0

cd ~/newmath/lean/prove2me-bridge
lake build
# Build completed successfully (8731 jobs).
# EXIT:0
lake env lean scripts/check_axioms.lean
# 117 declarations checked; EXIT:0
```

Axiom-set summary from the saved logs: `berggren-zeta` has 246 checked declarations with axiom sets `[propext]` (29), `[propext, Quot.sound]` (13), and `[propext, Classical.choice, Quot.sound]` (204, including line-wrapped output); `prove2me-bridge` has 117 checked declarations, all `[propext, Classical.choice, Quot.sound]` (line-wrapped in places). No `sorryAx` or nonstandard axiom appears in either log. Representative new lines:

```text
'BerggrenZeta.QuaternionX015.repCount_Q0_1' depends on axioms: [propext]
'BerggrenZeta.QuaternionX015.thetaDiff_values' depends on axioms: [propext]
'BerggrenZeta.QuaternionX015.normalizedDiff_values' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.QuaternionNormBounds.cauchy_schwarz_sq' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.QuaternionNormBounds.reduction_step_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.QuaternionNormBounds.Q15_0_coord_abs_le_of_le_four' depends on axioms: [propext, Classical.choice, Quot.sound]
'SiegelGramInvariance.det_conj_transpose_mul_eq_of_det_pm_one' depends on axioms: [propext, Classical.choice, Quot.sound]
'SiegelGramInvariance.even_qform_gram_diag_even' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.siegel_gram_det_unimodular' depends on axioms: [propext, Classical.choice, Quot.sound]
'NewmathBridge.siegel_evenLattice_realGram_diagonal_even' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## 7. Honest limitations and directive-baseline corrections

- **Level-15 counts now fixed from Round 31 output:** `Q15_0` (principal) has `r(1..4) = (4,4,0,12)`; `Q15_1` (nonprincipal) has `(0,8,4,16)`. Hence `thetaDiff = (4,-4,-4,-4) = 4 f15` and normalized `thetaDiff/4 = (1,-1,-1,-1)`. The directive's suggested `Q15_0?`/`Q15_1?` is resolved as this ordering, and the tuple `(1,-1,-1,-1)` is normalized, not the raw theta difference.
- **Only finite `n = 1..4` is kernel-checked.** The all-`n` theta identity, modularity of the forms, Eisenstein decompositions, Hecke multiplicativity, and analytic residues remain external to Lean (as in `QuaternionX011` and `QuaternionX014`).
- **Gram matrices for level 15 are half-integral in the Round 31 LLL output.** `QuaternionNormBounds` therefore uses the doubled integral Gram matrices for `4 Q15_0` and `8 Q15_1`; all reduction identities and bounds are exact integer statements with no division or floating point.
- **Even-lattice diagonals:** the theorem assumes the even-lattice predicate explicitly; it does not prove an arbitrary Gram matrix has even diagonal (counterexamples exist, and `A_2` has odd off-diagonal entries).
- **No SQIsign algorithm or cryptographic claim is formalized**, and no root-system/lattice classification is claimed in `SiegelGramInvariance`.
