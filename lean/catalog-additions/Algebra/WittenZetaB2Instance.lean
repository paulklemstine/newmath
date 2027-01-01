import Algebra.WittenZetaLeadingResidue

/-!
# B₂ instance of the universal Witten-zeta leading-residue formula

This file instantiates `WittenZeta.RootInvariants` for the root system `B₂`
(rank `2`, Coxeter number `4`, exponents `1,3`, degrees `2,4`, Weyl group
order `8`, Cartan determinant `2`, so the proper degree list is `[2]`).

For `B₂` the universal quotient of Matuzas evaluated by
`WittenZeta.RootInvariants.universalLeadingResidue` is

* `π^(3/2) √2 / (8 Γ(3/4)^2)` directly from the definition, and
* `Γ(1/4)^2 / (8 √(2π))` after Euler's reflection formula.

The latter is `Res_{s=1/2} A_all(s)` for the area Witten zeta function
`A_all = ξ_{B₂}`.  The file also records the `K = 6` normalization transfer
`ζ_{so(5)}(s) = 6^s A_all(s)` via
`WittenZeta.ordinary_residue_from_normalized`, giving
`√3 Γ(1/4)^2 / (8 √π)`.
-/

open scoped BigOperators Topology
open Filter Finset

namespace WittenZeta

/-- The numerical invariants of the root system `B₂`. -/
noncomputable def b2 : RootInvariants where
  rank := 2
  rank_pos := by norm_num
  coxeter := 4
  coxeter_gt_one := by norm_num
  properDegrees := fun _ => 2
  properDegrees_pos := by intro i; norm_num
  properDegrees_lt := by intro i; norm_num
  weylOrder := 8
  weylOrder_pos := by norm_num
  cartanDet := 2
  cartanDet_pos := by norm_num

@[simp] theorem b2_rank : b2.rank = 2 := rfl
@[simp] theorem b2_coxeter : b2.coxeter = 4 := rfl
@[simp] theorem b2_weylOrder : b2.weylOrder = 8 := rfl
@[simp] theorem b2_cartanDet : b2.cartanDet = 2 := rfl

@[simp] theorem b2_properDegrees (i : Fin (b2.rank - 1)) : b2.properDegrees i = 2 := rfl

/-- The critical exponent of `B₂` is `2/4 = 1/2`. -/
theorem b2_criticalExponent : b2.criticalExponent = (1 : ℝ) / 2 := by
  unfold RootInvariants.criticalExponent
  norm_num [b2]

/-- The gamma quotient for `B₂` is `Γ(1/2) / Γ(3/4)^2 = √π / Γ(3/4)^2`. -/
theorem b2_gammaQuotient :
    b2.gammaQuotient = Real.sqrt Real.pi / Real.Gamma (3 / 4 : ℝ) ^ 2 := by
  unfold RootInvariants.gammaQuotient
  simp only [b2_properDegrees, b2_coxeter, b2_rank]
  norm_num
  rw [Real.Gamma_one_half_eq]

/-- The universal leading residue evaluated directly from its definition. -/
theorem b2_universalLeadingResidue_gamma34 :
    b2.universalLeadingResidue =
      Real.pi ^ (3 / 2 : ℝ) * Real.sqrt 2 / (8 * Real.Gamma (3 / 4 : ℝ) ^ 2) := by
  unfold RootInvariants.universalLeadingResidue
  rw [b2_gammaQuotient]
  simp only [b2_rank, b2_coxeter, b2_weylOrder, b2_cartanDet]
  norm_num
  have hpi32 : Real.pi ^ (3 / 2 : ℝ) = Real.pi * Real.sqrt Real.pi := by
    rw [Real.rpow_div_two_eq_sqrt (3 : ℝ) (le_of_lt Real.pi_pos)]
    have h3 : (3 : ℝ) = ((3 : ℕ) : ℝ) := by norm_num
    rw [h3, Real.rpow_natCast]
    rw [show Real.sqrt Real.pi ^ 3 = Real.sqrt Real.pi ^ 2 * Real.sqrt Real.pi by ring]
    rw [Real.sq_sqrt (le_of_lt Real.pi_pos)]
  rw [hpi32]
  field_simp [Real.pi_ne_zero,
    (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 3 / 4)).ne']
  ring

/-- Euler reflection for the pair `(1/4, 3/4)`: `Γ(1/4) Γ(3/4) = π √2`. -/
theorem gamma_quarter_mul_gamma_three_quarters :
    Real.Gamma (1 / 4 : ℝ) * Real.Gamma (3 / 4 : ℝ) = Real.pi * Real.sqrt 2 := by
  have h := Real.Gamma_mul_Gamma_one_sub (1 / 4 : ℝ)
  norm_num at h
  rw [h]
  rw [show (Real.pi * (1 / 4 : ℝ)) = Real.pi / 4 by ring]
  rw [Real.sin_pi_div_four]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hsqrt2 : Real.sqrt 2 ≠ 0 := by positivity
  field_simp [hpi, hsqrt2]
  rw [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]

/-- The B₂ universal leading residue in the form matching `Res_{s=1/2} A_all(s)`. -/
theorem b2_universalLeadingResidue :
    b2.universalLeadingResidue =
      Real.Gamma (1 / 4 : ℝ) ^ 2 / (8 * Real.sqrt (2 * Real.pi)) := by
  rw [b2_universalLeadingResidue_gamma34]
  have href := gamma_quarter_mul_gamma_three_quarters
  have hgam34 : Real.Gamma (3 / 4 : ℝ) ≠ 0 :=
    (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 3 / 4)).ne'
  have hgam14 : Real.Gamma (1 / 4 : ℝ) ≠ 0 :=
    (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 1 / 4)).ne'
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hsqrt2 : Real.sqrt 2 ≠ 0 := by positivity
  have hsqrtpi : Real.sqrt Real.pi ≠ 0 := by positivity
  -- From reflection, `Γ(3/4)^2 = (π √2)^2 / Γ(1/4)^2 = 2 π^2 / Γ(1/4)^2`.
  have hgam34_sq : Real.Gamma (3 / 4 : ℝ) ^ 2 =
      2 * Real.pi ^ 2 / Real.Gamma (1 / 4 : ℝ) ^ 2 := by
    have h := congrArg (fun x => x ^ 2) href
    field_simp [hgam14, hpi, hsqrt2] at h ⊢
    nlinarith [h, sq_nonneg (Real.sqrt 2), Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]
  have hpi32 : Real.pi ^ (3 / 2 : ℝ) = Real.pi * Real.sqrt Real.pi := by
    rw [Real.rpow_div_two_eq_sqrt (3 : ℝ) (le_of_lt Real.pi_pos)]
    have h3 : (3 : ℝ) = ((3 : ℕ) : ℝ) := by norm_num
    rw [h3, Real.rpow_natCast]
    rw [show Real.sqrt Real.pi ^ 3 = Real.sqrt Real.pi ^ 2 * Real.sqrt Real.pi by ring]
    rw [Real.sq_sqrt (le_of_lt Real.pi_pos)]
  have hsqrt2pi : Real.sqrt (2 * Real.pi) = Real.sqrt 2 * Real.sqrt Real.pi := by
    rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
  rw [hpi32, hgam34_sq, hsqrt2pi]
  field_simp [hgam14, hpi, hsqrt2, hsqrtpi]
  try rw [Real.sq_sqrt (le_of_lt Real.pi_pos)]
  try rw [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]
  try ring

/-- Normalization transfer for B₂: if `ξ` has leading residue equal to the universal B₂ value at
`s = 1/2`, then `ζ(s) = 6^s ξ(s)` has leading residue `6^(1/2)` times that value.  This is the
`K = 6` instance of `ordinary_residue_from_normalized`. -/
theorem b2_residue_transfer_six (ξ ζ : ℝ → ℝ)
    (hnorm : ∀ s, ζ s = (6 : ℝ) ^ s * ξ s)
    (hξ : HasLeadingResidueAt ξ (1 / 2 : ℝ) b2.universalLeadingResidue) :
    HasLeadingResidueAt ζ (1 / 2 : ℝ)
      ((6 : ℝ) ^ (1 / 2 : ℝ) * b2.universalLeadingResidue) :=
  ordinary_residue_from_normalized (by norm_num : (0 : ℝ) < 6) hnorm hξ

/-- The transferred `ζ_{so(5)}` residue in closed form:
`√6 · Γ(1/4)^2/(8√(2π)) = √3 Γ(1/4)^2/(8√π)`. -/
theorem b2_so5LeadingResidue_value :
    (6 : ℝ) ^ (1 / 2 : ℝ) * b2.universalLeadingResidue =
      Real.sqrt 3 * Real.Gamma (1 / 4 : ℝ) ^ 2 / (8 * Real.sqrt Real.pi) := by
  rw [b2_universalLeadingResidue, ← Real.sqrt_eq_rpow]
  have hsqrt6 : Real.sqrt 6 = Real.sqrt 2 * Real.sqrt 3 := by
    rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
    norm_num
  have hsqrt2pi : Real.sqrt (2 * Real.pi) = Real.sqrt 2 * Real.sqrt Real.pi := by
    rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
  rw [hsqrt6, hsqrt2pi]
  have hsqrt2 : Real.sqrt 2 ≠ 0 := by positivity
  have hsqrtpi : Real.sqrt Real.pi ≠ 0 := by positivity
  field_simp [hsqrt2, hsqrtpi]

/-- The B₂ counting constant at `K = 6`:
`(4/2) · 6^(1/2) · universalLeadingResidue = √3 Γ(1/4)^2 / (4√π)`. -/
theorem b2_countingConstant_six :
    b2.countingConstant 6 =
      Real.sqrt 3 * Real.Gamma (1 / 4 : ℝ) ^ 2 / (4 * Real.sqrt Real.pi) := by
  unfold RootInvariants.countingConstant
  rw [b2_criticalExponent, b2_coxeter, b2_so5LeadingResidue_value]
  norm_num
  field_simp [Real.pi_ne_zero, (Real.sqrt_pos.mpr Real.pi_pos).ne']
  ring

end WittenZeta
