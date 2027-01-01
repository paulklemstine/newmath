import Algebra.WittenZetaLeadingResidue

/-!
# G₂ instance of the universal Witten-zeta leading-residue formula

This file instantiates `WittenZeta.RootInvariants` for the root system `G₂`
(rank `2`, Coxeter number `6`, exponents `1,5` → degrees `2,6`, Weyl group
order `12`, Cartan determinant `1`, so the proper degree list is `[2]`).

For `G₂` the universal quotient of Matuzas evaluated by
`WittenZeta.RootInvariants.universalLeadingResidue` is

* `(π / 18) * Γ(2/3) / Γ(5/6)^2` directly from the definition, and
* `Γ(1/3)^3 / (2^(8/3) 3^(3/2) π)` after Euler reflection and Legendre
  duplication.

The latter is `Res_{s=1/3} A_{G₂}(s) = Res_{s=1/3} ξ_{G₂}(s)`.  The file also
records the `K = 120` normalization transfer `ζ_{G₂}(s) = 120^s ξ_{G₂}(s)`
via `WittenZeta.ordinary_residue_from_normalized`.
-/

open scoped BigOperators Topology
open Filter Finset

namespace WittenZeta

/-- The numerical invariants of the root system `G₂`. -/
noncomputable def g2 : RootInvariants where
  rank := 2
  rank_pos := by norm_num
  coxeter := 6
  coxeter_gt_one := by norm_num
  properDegrees := fun _ => 2
  properDegrees_pos := by intro i; norm_num
  properDegrees_lt := by intro i; norm_num
  weylOrder := 12
  weylOrder_pos := by norm_num
  cartanDet := 1
  cartanDet_pos := by norm_num

@[simp] theorem g2_rank : g2.rank = 2 := rfl
@[simp] theorem g2_coxeter : g2.coxeter = 6 := rfl
@[simp] theorem g2_weylOrder : g2.weylOrder = 12 := rfl
@[simp] theorem g2_cartanDet : g2.cartanDet = 1 := rfl

@[simp] theorem g2_properDegrees (i : Fin (g2.rank - 1)) : g2.properDegrees i = 2 := rfl

/-- The critical exponent of `G₂` is `2/6 = 1/3`. -/
theorem g2_criticalExponent : g2.criticalExponent = (1 : ℝ) / 3 := by
  unfold RootInvariants.criticalExponent
  norm_num [g2]

/-- The gamma quotient for `G₂` is `Γ(2/3) / Γ(5/6)^2`. -/
theorem g2_gammaQuotient :
    g2.gammaQuotient = Real.Gamma (2 / 3 : ℝ) / Real.Gamma (5 / 6 : ℝ) ^ 2 := by
  unfold RootInvariants.gammaQuotient
  simp only [g2_properDegrees, g2_coxeter, g2_rank]
  norm_num

/-- The universal leading residue evaluated directly from its definition. -/
theorem g2_universalLeadingResidue_gamma :
    g2.universalLeadingResidue =
      (Real.pi / 18) * Real.Gamma (2 / 3 : ℝ) / Real.Gamma (5 / 6 : ℝ) ^ 2 := by
  unfold RootInvariants.universalLeadingResidue
  rw [g2_gammaQuotient]
  simp only [g2_rank, g2_coxeter, g2_weylOrder, g2_cartanDet]
  norm_num
  field_simp [Real.pi_ne_zero,
    (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 5 / 6)).ne']
  ring

/-- Euler reflection for `(1/3, 2/3)`: `Γ(1/3) Γ(2/3) = 2π / √3`. -/
theorem gamma_third_mul_gamma_two_thirds :
    Real.Gamma (1 / 3 : ℝ) * Real.Gamma (2 / 3 : ℝ) =
      2 * Real.pi / Real.sqrt 3 := by
  have h := Real.Gamma_mul_Gamma_one_sub (1 / 3 : ℝ)
  rw [show (1 : ℝ) - 1 / 3 = 2 / 3 by norm_num] at h
  rw [show Real.pi * (1 / 3 : ℝ) = Real.pi / 3 by ring, Real.sin_pi_div_three] at h
  have hsqrt3 : Real.sqrt 3 ≠ 0 := by positivity
  field_simp [hsqrt3] at h ⊢
  linarith

/-- Legendre duplication for `(1/3, 5/6)`:
`Γ(1/3) Γ(5/6) = 2^(1/3) √π Γ(2/3)`. -/
theorem gamma_third_mul_gamma_five_sixths :
    Real.Gamma (1 / 3 : ℝ) * Real.Gamma (5 / 6 : ℝ) =
      (2 : ℝ) ^ (1 / 3 : ℝ) * Real.sqrt Real.pi * Real.Gamma (2 / 3 : ℝ) := by
  have h := Real.Gamma_mul_Gamma_add_half (1 / 3 : ℝ)
  norm_num at h
  -- `h : Γ(1/3) * Γ(5/6) = Γ(2/3) * 2^(1/3) * √π`
  rw [h]
  ring

/-- The universal leading residue in the Matuzas form `(π/18) Γ(2/3)/Γ(5/6)^2`. -/
theorem g2_universalLeadingResidue_gamma23 :
    g2.universalLeadingResidue =
      (Real.pi / 18) * Real.Gamma (2 / 3 : ℝ) / Real.Gamma (5 / 6 : ℝ) ^ 2 :=
  g2_universalLeadingResidue_gamma

/-- The G₂ universal leading residue in the closed form matching
`Res_{s=1/3} ξ_{G₂}(s)`: `Γ(1/3)^3 / (2^(8/3) 3^(3/2) π)`. -/
theorem g2_universalLeadingResidue :
    g2.universalLeadingResidue =
      Real.Gamma (1 / 3 : ℝ) ^ 3 /
        ((2 : ℝ) ^ (8 / 3 : ℝ) * (3 : ℝ) ^ (3 / 2 : ℝ) * Real.pi) := by
  rw [g2_universalLeadingResidue_gamma]
  have h1 := gamma_third_mul_gamma_two_thirds
  have h2 := gamma_third_mul_gamma_five_sixths
  set G1 : ℝ := Real.Gamma (1 / 3 : ℝ)
  set G2 : ℝ := Real.Gamma (2 / 3 : ℝ)
  set G5 : ℝ := Real.Gamma (5 / 6 : ℝ)
  have hG1 : G1 ≠ 0 := (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 1 / 3)).ne'
  have hG2 : G2 ≠ 0 := (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 2 / 3)).ne'
  have hG5 : G5 ≠ 0 := (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 5 / 6)).ne'
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hsqrt3 : Real.sqrt 3 ≠ 0 := by positivity
  have hsqrtpi : Real.sqrt Real.pi ≠ 0 := by positivity
  have hsqrt3sq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hsqrtpisq : Real.sqrt Real.pi ^ 2 = Real.pi := Real.sq_sqrt (le_of_lt Real.pi_pos)
  -- Rewrite the reflection and duplication identities in terms of G1, G2, G5.
  have h1' : G1 * G2 = 2 * Real.pi / Real.sqrt 3 := h1
  have h2' : G1 * G5 = (2 : ℝ) ^ (1 / 3 : ℝ) * Real.sqrt Real.pi * G2 := h2
  -- `G2 = 2π / (√3 G1)`.
  have hG2eq : G2 = 2 * Real.pi / (Real.sqrt 3 * G1) := by
    rw [eq_div_iff (mul_ne_zero hsqrt3 hG1)]
    calc G2 * (Real.sqrt 3 * G1) = Real.sqrt 3 * (G1 * G2) := by ring
      _ = Real.sqrt 3 * (2 * Real.pi / Real.sqrt 3) := by rw [h1']
      _ = 2 * Real.pi := by field_simp [hsqrt3]
  -- `G5 = 2^(1/3) √π G2 / G1`.
  have hG5eq : G5 =
      (2 : ℝ) ^ (1 / 3 : ℝ) * Real.sqrt Real.pi * G2 / G1 := by
    rw [eq_div_iff hG1]
    calc G5 * G1 = G1 * G5 := by ring
      _ = (2 : ℝ) ^ (1 / 3 : ℝ) * Real.sqrt Real.pi * G2 := by rw [h2']
  -- Square `hG2eq` and `hG5eq`.
  have hG5sq : G5 ^ 2 =
      (2 : ℝ) ^ (8 / 3 : ℝ) * Real.pi ^ 3 / (3 * G1 ^ 4) := by
    have h2pow : ((2 : ℝ) ^ (1 / 3 : ℝ)) ^ (2 : ℕ) = (2 : ℝ) ^ (2 / 3 : ℝ) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 2)]
      norm_num
    have h2_83 : (2 : ℝ) ^ (8 / 3 : ℝ) = 4 * (2 : ℝ) ^ (2 / 3 : ℝ) := by
      rw [show (8 / 3 : ℝ) = 2 + 2 / 3 by norm_num,
        Real.rpow_add (by norm_num : (0 : ℝ) < 2)]
      rw [Real.rpow_two]
      ring
    rw [hG5eq, hG2eq]
    field_simp [hG1, hG2, hsqrt3, hpi]
    -- after clearing denominators, rewrite the powers
    rw [h2pow, h2_83]
    field_simp [hG1, hsqrt3, hpi]
    rw [hsqrt3sq, hsqrtpisq]
    ring
  -- Rewrite the target using the power identity `3^(3/2) = 3 √3`.
  have h3_32 : (3 : ℝ) ^ (3 / 2 : ℝ) = 3 * Real.sqrt 3 := by
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num,
      Real.rpow_add (by norm_num : (0 : ℝ) < 3)]
    rw [Real.rpow_one]
    rw [Real.sqrt_eq_rpow]
  rw [hG2eq, hG5sq, h3_32]
  field_simp [hG1, hG2, hG5, hsqrt3, hpi, (by positivity : (2 : ℝ) ^ (2 / 3 : ℝ) ≠ 0)]
  try rw [hsqrt3sq]
  try rw [hsqrtpisq]
  ring

/-- Normalization transfer for `G₂`: if `ξ` has leading residue equal to the
universal G₂ value at `s = 1/3`, then `ζ(s) = 120^s ξ(s)` has leading residue
`120^(1/3)` times that value (`K = 120` instance of
`ordinary_residue_from_normalized`). -/
theorem g2_residue_transfer_120 (ξ ζ : ℝ → ℝ)
    (hnorm : ∀ s, ζ s = (120 : ℝ) ^ s * ξ s)
    (hξ : HasLeadingResidueAt ξ (1 / 3 : ℝ) g2.universalLeadingResidue) :
    HasLeadingResidueAt ζ (1 / 3 : ℝ)
      ((120 : ℝ) ^ (1 / 3 : ℝ) * g2.universalLeadingResidue) :=
  ordinary_residue_from_normalized (by norm_num : (0 : ℝ) < 120) hnorm hξ

/-- The G₂ counting constant at `K = 120`:
`(6/2) · 120^(1/3) · universalLeadingResidue`. -/
theorem g2_countingConstant_120 :
    g2.countingConstant 120 =
      (120 : ℝ) ^ (1 / 3 : ℝ) * Real.Gamma (1 / 3 : ℝ) ^ 3 /
        ((2 : ℝ) ^ (8 / 3 : ℝ) * Real.sqrt 3 * Real.pi) := by
  unfold RootInvariants.countingConstant
  rw [g2_criticalExponent, g2_coxeter, g2_universalLeadingResidue]
  have h3_32 : (3 : ℝ) ^ (3 / 2 : ℝ) = 3 * Real.sqrt 3 := by
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num,
      Real.rpow_add (by norm_num : (0 : ℝ) < 3)]
    rw [Real.rpow_one, Real.sqrt_eq_rpow]
  rw [h3_32]
  have hG1 : Real.Gamma (1 / 3 : ℝ) ≠ 0 :=
    (Real.Gamma_pos_of_pos (by norm_num : (0 : ℝ) < 1 / 3)).ne'
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hsqrt3 : Real.sqrt 3 ≠ 0 := by positivity
  have h2pow : (2 : ℝ) ^ (8 / 3 : ℝ) ≠ 0 := by positivity
  field_simp [hG1, hpi, hsqrt3, h2pow]
  ring

end WittenZeta
