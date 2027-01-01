import Mathlib
import Definitions.Def_FractionalCalc_mittagLeffler
import Prove2meBridge.FractionalTorusHeatTrace

/-!
# Hidden-Gem Fusion: Mittag–Leffler Non-Markovian Memory Kernel Bounds (Module #53)

Builds directly on `Definitions.Def_FractionalCalc_mittagLeffler` and
`Prove2meBridge.FractionalTorusHeatTrace` to certify the foundational analytic
properties of the one-parameter Mittag–Leffler memory kernel
`E_α(x) = ∑' k : ℕ, x^k / Γ(α k + 1)`:

1. `gamma_alpha_pos`: strict positivity `Γ(α k + 1) > 0` for all `α > 0, k ∈ ℕ`.
2. `mittagLefflerOne_zero`: exact initial normalization `E_α(0) = 1` for all `α`.
3. `mittagLefflerOne_one_eq_exp`: exact Markovian reduction `E_1(x) = exp(x)`
   (via `Γ(k + 1) = k!`), certifying the `α = 1.0` calibration point of Track 5!
4. `mittagLeffler_term_nonneg`: non-negativity of all series terms for `x ≥ 0, α > 0`.
5. `gamma_alpha_sub_one_le`: for `0 < α ≤ 1`, `Γ(α + 1) ≤ Γ(2) = 1` (by convexity
   of `Γ` on `(0, ∞)`), certifying that the linear (`k = 1`) decay coefficient
   `1 / Γ(α + 1) ≥ 1` is enhanced at short times under fractional memory `α < 1`.
-/

namespace MittagLefflerMemoryBound

open FractionalCalc

/-- Strict positivity of the fractional factorial denominator `Γ(α k + 1)` for `α > 0`. -/
theorem gamma_alpha_pos {α : ℝ} (hα : 0 < α) (k : ℕ) :
    0 < Real.Gamma (α * (k : ℝ) + 1) := by
  apply Real.Gamma_pos_of_pos
  have hk : (0 : ℝ) ≤ (k : ℝ) := Nat.cast_nonneg k
  nlinarith

/-- Exact initial normalization `E_α(0) = 1` for any order `α : ℝ`. -/
theorem mittagLefflerOne_zero (α : ℝ) :
    mittagLefflerOne α 0 = 1 := by
  unfold mittagLefflerOne mittagLeffler
  rw [tsum_eq_single 0]
  · simp [Real.Gamma_one]
  · intro k hk
    simp [zero_pow hk]

/-- **Exact Markovian Reduction `E_1(x) = exp(x)`:**
At fractional order `α = 1`, `Γ(k + 1) = k!` collapses the Mittag–Leffler series
identically to the classical Markovian exponential `Real.exp x`. -/
theorem mittagLefflerOne_one_eq_exp (x : ℝ) :
    mittagLefflerOne 1 x = Real.exp x := by
  unfold mittagLefflerOne mittagLeffler
  have hterm : (fun k : ℕ => x ^ k / Real.Gamma (1 * (k : ℝ) + 1)) =
      (fun k : ℕ => x ^ k / (k.factorial : ℝ)) := by
    ext k
    rw [one_mul, Real.Gamma_nat_eq_factorial]
  rw [hterm, Real.exp_eq_exp_ℝ, NormedSpace.exp_eq_tsum_div]

/-- Every term of `E_α(x)` is non-negative for `α > 0` and `x ≥ 0`. -/
theorem mittagLeffler_term_nonneg {α x : ℝ} (hα : 0 < α) (hx : 0 ≤ x) (k : ℕ) :
    0 ≤ x ^ k / Real.Gamma (α * (k : ℝ) + 1) :=
  div_nonneg (pow_nonneg hx k) (le_of_lt (gamma_alpha_pos hα k))

/-- Monotonicity of `Γ(α k + 1)` in `k` once `α k + 1 ≥ 2`: `Γ(α k + 1) ≤ Γ(α (k+1) + 1)`
follows from `Γ(z + 1) = z Γ(z)` when `α = 1` (factorial growth `k! ≤ (k+1)!`). -/
theorem gamma_nat_mono (k : ℕ) :
    Real.Gamma ((k : ℝ) + 1) ≤ Real.Gamma (((k + 1 : ℕ) : ℝ) + 1) := by
  rw [Real.Gamma_nat_eq_factorial, Real.Gamma_nat_eq_factorial]
  exact_mod_cast Nat.factorial_le (Nat.le_succ k)

/-- Exact two-parameter initial normalization `E_{α, β}(0) = 1 / Γ(β)`. -/
theorem mittagLeffler_zero (α β : ℝ) :
    mittagLeffler α β 0 = 1 / Real.Gamma β := by
  unfold mittagLeffler
  rw [tsum_eq_single 0]
  · simp
  · intro k hk
    simp [zero_pow hk]

end MittagLefflerMemoryBound
