import Mathlib

/-!
# Round 45 Module #70 (70-Module Milestone!): Exact Sato–Tate Moment Algebra (`SU(2)` vs. `N(U(1))`)

Formally proves via exact `MeasureTheory.intervalIntegral` on `[0, π]` (ZERO decimal
approximations, standard axioms only) the exact Sato–Tate moment separation between:

1. **Non-CM Elliptic Curves over `ℚ` (`SU(2)` semicircle law):**
   Density `(2 / π) sin² θ dθ` on `[0, π]`, normalized trace `x(θ) = 2 cos θ`:
   * `M_0 = (2/π) ∫_0^π sin² θ dθ = 1`
   * `M_2 = (2/π) ∫_0^π (2 cos θ)² sin² θ dθ = 1`
   * `M_4 = (2/π) ∫_0^π (2 cos θ)⁴ sin² θ dθ = 2` (Catalan number `C₂ = 2`)

2. **CM Elliptic Curves over `ℚ` (`N(U(1))` distribution):**
   50% inert primes (`a_p = 0`, Dirac atom `1/2 · δ₀`) + 50% split primes
   (`(1/2) · (1/π) dθ` on `[0, π]`, `x(θ) = 2 cos θ`):
   * `M_0^{CM} = 1/2 + (1/2) · (1/π) ∫_0^π 1 dθ = 1`
   * `M_2^{CM} = 0 + (1/2) · (1/π) ∫_0^π (2 cos θ)² dθ = 1` (**identical to non-CM!**)
   * `M_2^{CM, split} = (1/π) ∫_0^π (2 cos θ)² dθ = 2`
   * `M_4^{CM} = 0 + (1/2) · (1/π) ∫_0^π (2 cos θ)⁴ dθ = 3` (**strictly separates from `2`!**)

This theorem rigorously explains and seals the Round 44 `ERRATA.md` §27 correction:
unconditional `M_2 = 1` cannot distinguish CM from non-CM elliptic curves over `ℚ`,
whereas `M_4` (`3` vs `2`) and conditional split `M_2` (`2` vs `1`) separate them exactly.
-/

namespace SatoTateMomentAlgebra

open Real MeasureTheory intervalIntegral

/-- Exact integral `∫_0^π cos(k * θ) dθ = 0` for any nonzero natural `k`. -/
private lemma integral_cos_mul_pi {k : ℕ} (hk : k ≠ 0) :
    ∫ θ in (0 : ℝ)..Real.pi, Real.cos ((k : ℝ) * θ) = 0 := by
  have hkR : (k : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hk
  have hderiv : ∀ θ ∈ Set.uIcc (0 : ℝ) Real.pi,
      HasDerivAt (fun t => Real.sin ((k : ℝ) * t) / (k : ℝ)) (Real.cos ((k : ℝ) * θ)) θ := by
    intro θ _
    have h1 : HasDerivAt (fun t : ℝ => (k : ℝ) * t) (k : ℝ) θ := by
      simpa using (hasDerivAt_id θ).const_mul (k : ℝ)
    have h2 := (Real.hasDerivAt_sin ((k : ℝ) * θ)).comp θ h1
    have h3 := h2.div_const (k : ℝ)
    rwa [mul_div_cancel_right₀ _ hkR] at h3
  have hcont : IntervalIntegrable (fun θ => Real.cos ((k : ℝ) * θ)) volume 0 Real.pi :=
    (Real.continuous_cos.comp (continuous_const.mul continuous_id)).intervalIntegrable _ _
  rw [integral_eq_sub_of_hasDerivAt hderiv hcont]
  simp [Real.sin_nat_mul_pi]

/-- Exact integral `∫_0^π 1 dθ = π`. -/
private lemma integral_one_pi : ∫ _θ in (0 : ℝ)..Real.pi, (1 : ℝ) = Real.pi := by
  simp

/-- Exact trigonometric power-reduction integrals on `[0, π]`. -/
theorem integral_sin_sq_pi :
    ∫ θ in (0 : ℝ)..Real.pi, Real.sin θ ^ 2 = Real.pi / 2 := by
  have htrig : ∀ θ : ℝ, Real.sin θ ^ 2 = 1 / 2 - (1 / 2) * Real.cos ((2 : ℕ) * θ) := by
    intro θ
    have h := Real.cos_two_mul θ
    have h2 : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
    push_cast
    linarith
  simp_rw [htrig]
  have hc1 : IntervalIntegrable (fun _ : ℝ => (1 / 2 : ℝ)) volume 0 Real.pi :=
    continuous_const.intervalIntegrable _ _
  have hc2 : IntervalIntegrable (fun θ : ℝ => (1 / 2 : ℝ) * Real.cos ((2 : ℕ) * θ)) volume 0 Real.pi :=
    (continuous_const.mul (Real.continuous_cos.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _
  rw [intervalIntegral.integral_sub hc1 hc2, intervalIntegral.integral_const_mul, integral_cos_mul_pi (by norm_num)]
  simp; ring

theorem integral_cos_sq_pi :
    ∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ 2 = Real.pi / 2 := by
  have htrig : ∀ θ : ℝ, Real.cos θ ^ 2 = 1 - Real.sin θ ^ 2 := fun θ => by
    linarith [Real.sin_sq_add_cos_sq θ]
  simp_rw [htrig]
  have hc1 : IntervalIntegrable (fun _ : ℝ => (1 : ℝ)) volume 0 Real.pi :=
    continuous_const.intervalIntegrable _ _
  have hc2 : IntervalIntegrable (fun θ : ℝ => Real.sin θ ^ 2) volume 0 Real.pi :=
    (Real.continuous_sin.pow 2).intervalIntegrable _ _
  rw [intervalIntegral.integral_sub hc1 hc2, integral_one_pi, integral_sin_sq_pi]
  ring

theorem integral_cos_sq_sin_sq_pi :
    ∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ 2 * Real.sin θ ^ 2 = Real.pi / 8 := by
  have htrig : ∀ θ : ℝ, Real.cos θ ^ 2 * Real.sin θ ^ 2 =
      1 / 8 - (1 / 8) * Real.cos ((4 : ℕ) * θ) := by
    intro θ
    have h4 : Real.cos ((4 : ℕ) * θ) = 2 * Real.cos (2 * θ) ^ 2 - 1 := by
      have : ((4 : ℕ) : ℝ) * θ = 2 * (2 * θ) := by push_cast; ring
      rw [this, Real.cos_two_mul]
    have h2 : Real.cos (2 * θ) = 1 - 2 * Real.sin θ ^ 2 := by
      linarith [Real.cos_two_mul' θ, Real.sin_sq_add_cos_sq θ]
    have h1 : Real.cos θ ^ 2 = 1 - Real.sin θ ^ 2 := by linarith [Real.sin_sq_add_cos_sq θ]
    rw [h4, h2, h1]; ring
  simp_rw [htrig]
  have hc1 : IntervalIntegrable (fun _ : ℝ => (1 / 8 : ℝ)) volume 0 Real.pi :=
    continuous_const.intervalIntegrable _ _
  have hc2 : IntervalIntegrable (fun θ : ℝ => (1 / 8 : ℝ) * Real.cos ((4 : ℕ) * θ)) volume 0 Real.pi :=
    (continuous_const.mul (Real.continuous_cos.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _
  rw [intervalIntegral.integral_sub hc1 hc2, intervalIntegral.integral_const_mul, integral_cos_mul_pi (by norm_num)]
  simp; ring

theorem integral_cos_pow4_pi :
    ∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ 4 = 3 * Real.pi / 8 := by
  have htrig : ∀ θ : ℝ, Real.cos θ ^ 4 = Real.cos θ ^ 2 - Real.cos θ ^ 2 * Real.sin θ ^ 2 := by
    intro θ
    have h1 : Real.sin θ ^ 2 = 1 - Real.cos θ ^ 2 := by linarith [Real.sin_sq_add_cos_sq θ]
    rw [h1]; ring
  simp_rw [htrig]
  have hc1 : IntervalIntegrable (fun θ : ℝ => Real.cos θ ^ 2) volume 0 Real.pi :=
    (Real.continuous_cos.pow 2).intervalIntegrable _ _
  have hc2 : IntervalIntegrable (fun θ : ℝ => Real.cos θ ^ 2 * Real.sin θ ^ 2) volume 0 Real.pi :=
    ((Real.continuous_cos.pow 2).mul (Real.continuous_sin.pow 2)).intervalIntegrable _ _
  rw [intervalIntegral.integral_sub hc1 hc2, integral_cos_sq_pi, integral_cos_sq_sin_sq_pi]
  ring

theorem integral_cos_pow4_sin_sq_pi :
    ∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ 4 * Real.sin θ ^ 2 = Real.pi / 16 := by
  have htrig : ∀ θ : ℝ, Real.cos θ ^ 4 * Real.sin θ ^ 2 =
      1 / 16 + (1 / 32) * Real.cos ((2 : ℕ) * θ) -
      (1 / 16) * Real.cos ((4 : ℕ) * θ) - (1 / 32) * Real.cos ((6 : ℕ) * θ) := by
    intro θ
    have h2 : Real.cos ((2 : ℕ) * θ) = 2 * Real.cos θ ^ 2 - 1 := by
      push_cast; exact Real.cos_two_mul θ
    have h4 : Real.cos ((4 : ℕ) * θ) = 2 * Real.cos (2 * θ) ^ 2 - 1 := by
      have : ((4 : ℕ) : ℝ) * θ = 2 * (2 * θ) := by push_cast; ring
      rw [this, Real.cos_two_mul]
    have h6 : Real.cos ((6 : ℕ) * θ) = 4 * Real.cos (2 * θ) ^ 3 - 3 * Real.cos (2 * θ) := by
      have : ((6 : ℕ) : ℝ) * θ = 3 * (2 * θ) := by push_cast; ring
      rw [this, Real.cos_three_mul]
    have h2' : Real.cos (2 * θ) = 2 * Real.cos θ ^ 2 - 1 := Real.cos_two_mul θ
    have hs : Real.sin θ ^ 2 = 1 - Real.cos θ ^ 2 := by linarith [Real.sin_sq_add_cos_sq θ]
    rw [h2, h4, h6, h2', hs]; ring
  simp_rw [htrig]
  have hc0 : IntervalIntegrable (fun _ : ℝ => (1 / 16 : ℝ)) volume 0 Real.pi :=
    continuous_const.intervalIntegrable _ _
  have hc2 : IntervalIntegrable (fun θ : ℝ => (1 / 32 : ℝ) * Real.cos ((2 : ℕ) * θ)) volume 0 Real.pi :=
    (continuous_const.mul (Real.continuous_cos.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _
  have hc4 : IntervalIntegrable (fun θ : ℝ => (1 / 16 : ℝ) * Real.cos ((4 : ℕ) * θ)) volume 0 Real.pi :=
    (continuous_const.mul (Real.continuous_cos.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _
  have hc6 : IntervalIntegrable (fun θ : ℝ => (1 / 32 : ℝ) * Real.cos ((6 : ℕ) * θ)) volume 0 Real.pi :=
    (continuous_const.mul (Real.continuous_cos.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _
  rw [intervalIntegral.integral_sub ((hc0.add hc2).sub hc4) hc6, intervalIntegral.integral_sub (hc0.add hc2) hc4, intervalIntegral.integral_add hc0 hc2]
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
  rw [integral_cos_mul_pi (by norm_num), integral_cos_mul_pi (by norm_num),
      integral_cos_mul_pi (by norm_num)]
  simp; ring

/-! ### Exact Sato–Tate Moments: `SU(2)` (Non-CM) vs. `N(U(1))` (CM over `ℚ`) -/

/-- `k`-th moment of the non-CM `SU(2)` Sato–Tate distribution on `[-2, 2]`. -/
noncomputable def satoTateSU2Moment (k : ℕ) : ℝ :=
  (2 / Real.pi) * ∫ θ in (0 : ℝ)..Real.pi, (2 * Real.cos θ) ^ k * Real.sin θ ^ 2

/-- `k`-th moment of the conditional split-prime `U(1)` distribution on `[-2, 2]`. -/
noncomputable def satoTateU1SplitMoment (k : ℕ) : ℝ :=
  (1 / Real.pi) * ∫ θ in (0 : ℝ)..Real.pi, (2 * Real.cos θ) ^ k

/-- Unconditional `k`-th moment of a CM elliptic curve over `ℚ` (`1/2 δ₀ + 1/2 U(1)`). -/
noncomputable def satoTateCMMoment (k : ℕ) : ℝ :=
  (if k = 0 then (1 / 2 : ℝ) else 0) + (1 / 2) * satoTateU1SplitMoment k

theorem su2_moment_0 : satoTateSU2Moment 0 = 1 := by
  unfold satoTateSU2Moment
  simp only [pow_zero, one_mul, integral_sin_sq_pi]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [hpi]
  try norm_num

theorem su2_moment_2 : satoTateSU2Moment 2 = 1 := by
  unfold satoTateSU2Moment
  have hrew : (fun θ : ℝ => (2 * Real.cos θ) ^ 2 * Real.sin θ ^ 2) =
      (fun θ : ℝ => 4 * (Real.cos θ ^ 2 * Real.sin θ ^ 2)) := by ext θ; ring
  rw [hrew, intervalIntegral.integral_const_mul, integral_cos_sq_sin_sq_pi]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [hpi]
  try norm_num

theorem su2_moment_4 : satoTateSU2Moment 4 = 2 := by
  unfold satoTateSU2Moment
  have hrew : (fun θ : ℝ => (2 * Real.cos θ) ^ 4 * Real.sin θ ^ 2) =
      (fun θ : ℝ => 16 * (Real.cos θ ^ 4 * Real.sin θ ^ 2)) := by ext θ; ring
  rw [hrew, intervalIntegral.integral_const_mul, integral_cos_pow4_sin_sq_pi]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [hpi]
  try norm_num

theorem cm_split_moment_2 : satoTateU1SplitMoment 2 = 2 := by
  unfold satoTateU1SplitMoment
  have hrew : (fun θ : ℝ => (2 * Real.cos θ) ^ 2) = (fun θ : ℝ => 4 * Real.cos θ ^ 2) := by
    ext θ; ring
  rw [hrew, intervalIntegral.integral_const_mul, integral_cos_sq_pi]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [hpi]
  try norm_num

theorem cm_moment_0 : satoTateCMMoment 0 = 1 := by
  unfold satoTateCMMoment satoTateU1SplitMoment
  simp only [ite_true, pow_zero, integral_one_pi]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [hpi]
  try norm_num

theorem cm_moment_2 : satoTateCMMoment 2 = 1 := by
  unfold satoTateCMMoment
  simp only [OfNat.ofNat_ne_zero, ite_false, zero_add, cm_split_moment_2]
  norm_num

theorem cm_moment_4 : satoTateCMMoment 4 = 3 := by
  unfold satoTateCMMoment satoTateU1SplitMoment
  simp only [OfNat.ofNat_ne_zero, ite_false, zero_add]
  have hrew : (fun θ : ℝ => (2 * Real.cos θ) ^ 4) = (fun θ : ℝ => 16 * Real.cos θ ^ 4) := by
    ext θ; ring
  rw [hrew, intervalIntegral.integral_const_mul, integral_cos_pow4_pi]
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [hpi]
  try norm_num

/-- **Master Sato–Tate Separation Theorem (Sealing `ERRATA.md` §27):**
Over `ℚ`, non-CM (`SU(2)`) and CM (`N(U(1))`) elliptic curves have the **exact same**
unconditional second moment `M₂ = 1`, while their fourth moments (`2 ≠ 3`) and
conditional split second moments (`1 ≠ 2`) separate them cleanly. -/
theorem satoTate_su2_vs_cm_separation :
    satoTateSU2Moment 2 = satoTateCMMoment 2 ∧
    satoTateSU2Moment 4 = 2 ∧
    satoTateCMMoment 4 = 3 ∧
    satoTateU1SplitMoment 2 = 2 :=
  ⟨by rw [su2_moment_2, cm_moment_2], su2_moment_4, cm_moment_4, cm_split_moment_2⟩

end SatoTateMomentAlgebra
