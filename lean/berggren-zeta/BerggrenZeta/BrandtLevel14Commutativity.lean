import Mathlib
import BerggrenZeta.QuaternionX014

/-!
# Brandt matrices at level `14` (`X₀(14)`, `h = 2`) and Hecke commutativity

For the definite quaternion algebra `B = (-1,-1)` ramified at `{2, ∞}` and
the Eichler order `O₁₄ = ⟨1, 7i, 3i+j, h⟩` of level `7` (reduced
discriminant `14`), the class number is `h(O₁₄) = 2`; the two right-ideal
classes are represented by the norm forms `Q14_0` (principal) and `Q14_1`
(nonprincipal) of `BerggrenZeta.QuaternionX014`.

The exact Brandt matrices acting on class theta series are

```
B14(3) = [[1, 3], [3, 1]]
B14(5) = [[3, 3], [3, 3]]
```

They were derived by exact quaternion neighbor counting: for each class
representative (`O₁₄` and a norm-`3` right ideal `I₁`) we enumerated the
right ideals of index `p²` (`p + 1` of them) as `2`-dimensional right
`O/pO`-submodules and classified them by whether the ideal contains an element
of its reduced norm.  The reproducible script is
`~/newmath/round35/brandt_level14_check.py`; output is
`~/newmath/round35/output_brandt_level14_check.txt`.

The newform `f14 = η(τ) η(2τ) η(7τ) η(14τ)` has Hecke eigenvalues
`a₃(f14) = -2` and `a₅(f14) = 0` (its first coefficients are
`q - q² - 2q³ + q⁴ + 0q⁵ + 2q⁶ + ...`; see
`experiments/output_round31_gkp_lossy.txt`).  The finite truncated eta product
is formalized below (`f14Coeff`, `f14Coeff_values`).

## Formalized declarations

* `B14_3`, `B14_5`, `a3 = -2`, `a5 = 0`, `eisVec = (1,1)`, `cuspVec = (1,-1)`;
* `B14_3_mul_B14_5_eq_B14_5_mul_B14_3` (and `pairwise_commute`);
* `B14_3_mulVec_eisVec`, `B14_5_mulVec_eisVec`,
  `common_eisenstein_eigenvector` (eigenvalues `4 = 3 + 1` and `6 = 5 + 1`);
* `B14_3_mulVec_cuspVec`, `B14_5_mulVec_cuspVec`,
  `common_cusp_eigenvector` (eigenvalues `a3 = -2` and `a5 = 0`);
* `eisVec_cuspVec_linIndep : Matrix.det !![1,1;1,-1] = -2`;
* traces/determinants `B14_3_trace = 2`, `B14_3_det = -8`,
  `B14_5_trace = 6`, `B14_5_det = 0`, plus
  `trace_eq_p_add_one_add_ap` and `det_eq_p_add_one_mul_ap`;
* Ramanujan–Petersson bounds `a3² ≤ 4·3`, `a5² ≤ 4·5`;
* finite eta-product coefficients `f14Coeff 3 = -2`, `f14Coeff 5 = 0`,
  matching `a3`, `a5`, and the link
  `(a3 : ℚ) = BerggrenZeta.QuaternionX014.normalizedDiff 3`;
* theta-vector identities `B14_3 *ᵥ ![6,0] = ![6,18]` (matching
  `QuaternionX014.repCount Q0 3 = 6`, `Q1 3 = 18`) and
  `B14_5 *ᵥ ![6,0] = ![18,18]`.

## Honest scope

Only the finite matrix algebra, eigenvector identities, finite eta-product
coefficients, and the finite representation counts at `n = 3` are formalized.
The analytic Hecke theory and modularity of the theta series are classical
inputs not proved here.  The level-14 matrices are derived by the exact Python
neighbor count, not re-proved inside Lean from the quaternion order.
-/

namespace BerggrenZeta.BrandtLevel14Commutativity

open Matrix
open scoped BigOperators

/-! ## Matrices, eigenvalues and eigenvectors -/

/-- Integer `2 × 2` matrices. -/
abbrev M2 := Matrix (Fin 2) (Fin 2) ℤ

/-- The Brandt matrix `B₁₄(3)` at `p = 3`. -/
def B14_3 : M2 := !![1, 3; 3, 1]

/-- The Brandt matrix `B₁₄(5)` at `p = 5`. -/
def B14_5 : M2 := !![3, 3; 3, 3]

/-- The Hecke eigenvalue `a₃(f14) = -2` of `f14 = η(τ)η(2τ)η(7τ)η(14τ)`. -/
def a3 : ℤ := -2

/-- The Hecke eigenvalue `a₅(f14) = 0` of `f14 = η(τ)η(2τ)η(7τ)η(14τ)`. -/
def a5 : ℤ := 0

/-- The Eisenstein right eigenvector `(1, 1)`. -/
def eisVec : Fin 2 → ℤ := ![1, 1]

/-- The cuspidal right eigenvector `(1, -1)`. -/
def cuspVec : Fin 2 → ℤ := ![1, -1]

/-- Left Eisenstein eigenvector `(1, 1)` (matrices are symmetric). -/
def eisDualVec : Fin 2 → ℤ := ![1, 1]

/-- Left cuspidal eigenvector `(1, -1)`. -/
def cuspDualVec : Fin 2 → ℤ := ![1, -1]

/-! ## Pairwise commutativity -/

theorem B14_3_mul_B14_5_eq_B14_5_mul_B14_3 : B14_3 * B14_5 = B14_5 * B14_3 := by
  decide

/-- The level-14 Brandt matrices commute. -/
theorem pairwise_commute : B14_3 * B14_5 = B14_5 * B14_3 :=
  B14_3_mul_B14_5_eq_B14_5_mul_B14_3

/-! ## Common right eigenvectors -/

theorem B14_3_mulVec_eisVec : B14_3 *ᵥ eisVec = 4 • eisVec := by decide

theorem B14_5_mulVec_eisVec : B14_5 *ᵥ eisVec = 6 • eisVec := by decide

/-- `(1,1)` is a common right eigenvector with eigenvalue `p + 1`. -/
theorem common_eisenstein_eigenvector :
    B14_3 *ᵥ eisVec = (3 + 1) • eisVec ∧
    B14_5 *ᵥ eisVec = (5 + 1) • eisVec :=
  ⟨B14_3_mulVec_eisVec, B14_5_mulVec_eisVec⟩

theorem B14_3_mulVec_cuspVec : B14_3 *ᵥ cuspVec = a3 • cuspVec := by decide

theorem B14_5_mulVec_cuspVec : B14_5 *ᵥ cuspVec = a5 • cuspVec := by decide

/-- `(1,-1)` is a common right eigenvector with eigenvalue `a_p(f14)`. -/
theorem common_cusp_eigenvector :
    B14_3 *ᵥ cuspVec = a3 • cuspVec ∧
    B14_5 *ᵥ cuspVec = a5 • cuspVec :=
  ⟨B14_3_mulVec_cuspVec, B14_5_mulVec_cuspVec⟩

/-- The two right eigenvectors are linearly independent:
`det [[1,1],[1,-1]] = -2 ≠ 0`. -/
theorem eisVec_cuspVec_linIndep :
    Matrix.det !![eisVec 0, cuspVec 0; eisVec 1, cuspVec 1] = -2 := by decide

theorem eisVec_cuspVec_linIndep_ne_zero :
    Matrix.det !![eisVec 0, cuspVec 0; eisVec 1, cuspVec 1] ≠ 0 := by
  rw [eisVec_cuspVec_linIndep]
  norm_num

/-! ## Common left (theta-coefficient) eigenvectors -/

theorem B14_3_transpose_mulVec_eisDual :
    B14_3.transpose *ᵥ eisDualVec = 4 • eisDualVec := by decide

theorem B14_5_transpose_mulVec_eisDual :
    B14_5.transpose *ᵥ eisDualVec = 6 • eisDualVec := by decide

theorem B14_3_transpose_mulVec_cuspDual :
    B14_3.transpose *ᵥ cuspDualVec = a3 • cuspDualVec := by decide

theorem B14_5_transpose_mulVec_cuspDual :
    B14_5.transpose *ᵥ cuspDualVec = a5 • cuspDualVec := by decide

theorem common_eisenstein_left_eigenvector :
    B14_3.transpose *ᵥ eisDualVec = (3 + 1) • eisDualVec ∧
    B14_5.transpose *ᵥ eisDualVec = (5 + 1) • eisDualVec :=
  ⟨B14_3_transpose_mulVec_eisDual, B14_5_transpose_mulVec_eisDual⟩

theorem common_cusp_left_eigenvector :
    B14_3.transpose *ᵥ cuspDualVec = a3 • cuspDualVec ∧
    B14_5.transpose *ᵥ cuspDualVec = a5 • cuspDualVec :=
  ⟨B14_3_transpose_mulVec_cuspDual, B14_5_transpose_mulVec_cuspDual⟩

/-! ## Traces, determinants, and Hecke eigenvalues -/

theorem B14_3_trace : B14_3.trace = 2 := by decide
theorem B14_3_det : B14_3.det = -8 := by decide
theorem B14_5_trace : B14_5.trace = 6 := by decide
theorem B14_5_det : B14_5.det = 0 := by decide

/-- `trace B₁₄(p) = p + 1 + a_p(f14)`. -/
theorem trace_eq_p_add_one_add_ap :
    B14_3.trace = 3 + 1 + a3 ∧ B14_5.trace = 5 + 1 + a5 := by
  rw [B14_3_trace, B14_5_trace]
  simp [a3, a5]

/-- `det B₁₄(p) = (p + 1) * a_p(f14)`. -/
theorem det_eq_p_add_one_mul_ap :
    B14_3.det = (3 + 1) * a3 ∧ B14_5.det = (5 + 1) * a5 := by
  rw [B14_3_det, B14_5_det]
  simp [a3, a5]

/-! ## Ramanujan–Petersson bounds `a_p² ≤ 4p` -/

theorem ramanujan_petersson_3 : a3 ^ 2 ≤ 4 * 3 := by norm_num [a3]

theorem ramanujan_petersson_5 : a5 ^ 2 ≤ 4 * 5 := by norm_num [a5]

theorem ramanujan_petersson_all : a3 ^ 2 ≤ 4 * 3 ∧ a5 ^ 2 ≤ 4 * 5 :=
  ⟨ramanujan_petersson_3, ramanujan_petersson_5⟩

/-! ## Finite eta-product coefficients of `f14` up to `q⁵` -/

/-- Truncated product of two polynomials of degree `≤ 5`, represented by their
coefficients in `Fin 6 → ℤ`. -/
def mulTrunc (a b : Fin 6 → ℤ) : Fin 6 → ℤ :=
  fun n => ∑ i : Fin 6,
    if h : i.val ≤ n.val then a i * b ⟨n.val - i.val, by omega⟩ else 0

/-- The factor `1 - q^k` truncated to degree `5`. -/
def fac (k : ℕ) : Fin 6 → ℤ :=
  fun i => if i.val = 0 then 1 else if i.val = k then -1 else 0

/-- The product `∏_{m≥1}(1-q^m)(1-q^{2m})(1-q^{7m})(1-q^{14m})` truncated to
degree `5` (the factors with `k = 7, 14` start at `q⁷, q¹⁴`). -/
def etaProd14 : Fin 6 → ℤ :=
  mulTrunc (mulTrunc (mulTrunc (mulTrunc (mulTrunc (mulTrunc (mulTrunc (fac 0)
    (fac 1)) (fac 2)) (fac 3)) (fac 4)) (fac 5)) (fac 2)) (fac 4)

/-- Coefficient of `q^n` in `f14 = q · etaProd14` for `n ≤ 5`. -/
def f14Coeff (n : Fin 6) : ℤ :=
  if n.val = 0 then 0 else etaProd14 ⟨n.val - 1, by omega⟩

/-- First coefficients `(f14(0), …, f14(5)) = (0,1,-1,-2,1,0)`. -/
theorem f14Coeff_values :
    (List.finRange 6).map f14Coeff = [0, 1, -1, -2, 1, 0] := by decide

theorem f14Coeff_3 : f14Coeff 3 = -2 := by decide

theorem f14Coeff_5 : f14Coeff 5 = 0 := by decide

theorem a3_eq_f14Coeff3 : a3 = f14Coeff 3 := by
  rw [f14Coeff_3]
  rfl

theorem a5_eq_f14Coeff5 : a5 = f14Coeff 5 := by
  rw [f14Coeff_5]
  rfl

/-- The `n = 3` coefficient matches `QuaternionX014.normalizedDiff 3`, the
class-number-two norm-form difference normalized by `6`. -/
theorem a3_eq_normalizedDiff3 : (a3 : ℚ) = BerggrenZeta.QuaternionX014.normalizedDiff 3 := by
  rw [BerggrenZeta.QuaternionX014.normalizedDiff_values.2.2.1]
  norm_num [a3]

/-! ## Theta vectors at `n = 1, 3, 5` -/

/-- `(Θ(Q14_0)(1), Θ(Q14_1)(1)) = (6, 0)`. -/
def thetaAt1 : Fin 2 → ℤ := ![6, 0]

/-- `(Θ(Q14_0)(3), Θ(Q14_1)(3)) = (6, 18)`. -/
def thetaVec3 : Fin 2 → ℤ := ![6, 18]

/-- `(Θ(Q14_0)(5), Θ(Q14_1)(5)) = (18, 18)`. -/
def thetaVec5 : Fin 2 → ℤ := ![18, 18]

theorem thetaVec3_eq_repCount :
    thetaVec3 =
      ![ (BerggrenZeta.QuaternionX014.repCount BerggrenZeta.QuaternionX014.Q0 3 : ℤ),
         (BerggrenZeta.QuaternionX014.repCount BerggrenZeta.QuaternionX014.Q1 3 : ℤ)] := by
  simp [thetaVec3, BerggrenZeta.QuaternionX014.repCount_Q0_3,
    BerggrenZeta.QuaternionX014.repCount_Q1_3]

theorem B14_3_mulVec_thetaAt1 : B14_3 *ᵥ thetaAt1 = thetaVec3 := by decide

theorem B14_5_mulVec_thetaAt1 : B14_5 *ᵥ thetaAt1 = thetaVec5 := by decide

/-- First column of `B₁₄(p)` is `Θ(p) / Θ(1)` since `Θ_0(1) = 6` and
`Θ_1(1) = 0`. -/
theorem first_column_from_theta :
    B14_3 *ᵥ thetaAt1 = ![6, 18] ∧ B14_5 *ᵥ thetaAt1 = ![18, 18] :=
  ⟨B14_3_mulVec_thetaAt1, B14_5_mulVec_thetaAt1⟩

end BerggrenZeta.BrandtLevel14Commutativity
