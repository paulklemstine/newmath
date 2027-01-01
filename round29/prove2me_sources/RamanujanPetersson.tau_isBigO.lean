import Mathlib
import Definitions.Def_RamanujanPetersson_tau
import Theorems.Thm_RamanujanPetersson_tau_le_card_divisors_mul
import Theorems.Thm_CircleMethod_divisor_bound

open Filter Asymptotics

theorem solution (ε : ℝ) (hε : 0 < ε) :
    (fun n : ℕ => RamanujanPetersson.tau n) =O[atTop] fun n : ℕ => (n : ℝ) ^ ((11 : ℝ) / 2 + ε) := by
  obtain ⟨C, hC0, hC⟩ := CircleMethod.divisor_bound hε
  refine IsBigO.of_bound C ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  have hn0 : (0 : ℝ) < n := by exact_mod_cast hn
  have h1 := RamanujanPetersson.tau_le_card_divisors_mul n hn
  have h2 := hC n hn
  rw [Real.norm_of_nonneg (Real.rpow_nonneg hn0.le _), Real.rpow_add hn0]
  calc ‖RamanujanPetersson.tau n‖ ≤ (n.divisors.card : ℝ) * (n : ℝ) ^ ((11 : ℝ) / 2) := h1
    _ ≤ (C * (n : ℝ) ^ ε) * (n : ℝ) ^ ((11 : ℝ) / 2) :=
        mul_le_mul_of_nonneg_right h2 (Real.rpow_nonneg hn0.le _)
    _ = C * ((n : ℝ) ^ ((11 : ℝ) / 2) * (n : ℝ) ^ ε) := by ring
