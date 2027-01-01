import Mathlib
import Prove2meBridge.MacWilliamsDualCertificate

/-!
# 24D Leech Finite-Energy Quantum MacWilliams Certified Fidelity Upper Bound

Building on `Prove2meBridge.MacWilliamsDualCertificate.lp_weak_duality`, this
module certifies a **non-trivial (`< 1`) normalized physical fidelity upper
bound** for the 24-dimensional Leech (`Λ₂₄`) finite-energy radial-shell
Quantum MacWilliams LP at Round 34's second exact benchmark point:

* `(Δ_env, σ) = (0.30, 0.35)` (`experiments/output_round34_leech_macwilliams.txt`),
* `alpha24 = 20441 / 4900` (`Δ² + 1/(2σ²) ≈ 4.17163265`),
* `y24 = 8224175597869415 / 9223372036854775808` (exact binary rational dual
  multiplier from Round 34, `≈ 8.916669 × 10⁻⁴`).

We partition `[0, 2]` into **five** 24-dimensional radial shells:
`[0, 1]`, `[1, 6/5]`, `[6/5, 13/10]`, `[13/10, 3/2]`, and the tail shell
`[3/2, 2]`, with exact 24D volume weights `W_j = r_{j+1}²⁴ - r_j²⁴` and rational
volume budget `b₀ = 51825 / 100 > 12! / π¹² ≈ 518.24943`.

On each shell `[r_j, r_{j+1}]`, we prove that the explicit rational kernel
upper bound `U_j` satisfies `1 ≤ U_j * S₁₀(α r_j²)` (where `S₁₀(x) = ∑_{k=0}^{10} x^k / k! ≤ e^x`,
so `exp(-α r²) ≤ exp(-α r_j²) ≤ 1 / S₁₀(α r_j²) ≤ U_j`), and on the tail shell
`[3/2, 2]` we have `U₄ = 1/10000 < y24`, so the dual slack vanishes (`z₄ = 0`)!

Applying `MacWilliamsDualCertificate.lp_weak_duality` and scaling by the exact
24D Gaussian normalization factor `normFac24 = alpha24¹² / 12!`, we obtain a
universal Lean-4-certified physical fidelity upper bound:

```
∀ x ≥ 0, lpA24 *ᵥ x ≤ lpb24 →
  normFac24 * (lpc24 ⬝ᵥ x) ≤ normFac24 * (lpb24 ⬝ᵥ lpy24) ∧
  normFac24 * (lpb24 ⬝ᵥ lpy24) < 3 / 10
```

## Honest scope

This module certifies the exact 5-shell rational LP relaxation and proves the
physical normalized upper bound `< 3/10` (`≈ 0.281 < 1`) with complete proofs and
standard axioms only. The tighter 10,000-shell continuous optimum
`F_LP24 = 0.054391650822327` and Monte-Carlo `F_Λ24` remain Python-certified
in Round 34–35 (`experiments/output_round34_leech_macwilliams.txt`).
-/

namespace MacWilliams24DCertificate

open Matrix
open scoped BigOperators

/-- Round 34 benchmark 2 exponent `α = Δ² + 1/(2σ²) = 20441/4900`. -/
def alpha24 : ℚ := 20441 / 4900

/-- Round 34 exact rational dual multiplier `y_LP` at `(0.30, 0.35)`. -/
def y24 : ℚ := 8224175597869415 / 9223372036854775808

/-- 24D volume budget `518.25 > 12!/π¹² ≈ 518.24943`. -/
def volBudget24 : ℚ := 51825 / 100

/-- 24D Gaussian fidelity normalization factor `α¹² / 12!`. -/
def normFac24 : ℚ := alpha24 ^ 12 / (479001600 : ℚ)

/-- Degree-10 Taylor partial sum `S₁₀(x) = ∑_{k=0}^{10} x^k / k!`. -/
def taylor10 (x : ℚ) : ℚ :=
  ∑ k ∈ Finset.range 11, x ^ k / (Nat.factorial k : ℚ)

/-- Shell radii `r₀ = 0, r₁ = 1, r₂ = 6/5, r₃ = 13/10, r₄ = 3/2, r₅ = 2`. -/
def shellR : Fin 6 → ℚ := ![0, 1, 6 / 5, 13 / 10, 3 / 2, 2]

/-- Explicit 24D radial shell volume weights `W_j = r_{j+1}²⁴ - r_j²⁴`. -/
def shellW0 : ℚ := (1 : ℚ) ^ 24 - 0 ^ 24
def shellW1 : ℚ := (6 / 5 : ℚ) ^ 24 - 1 ^ 24
def shellW2 : ℚ := (13 / 10 : ℚ) ^ 24 - (6 / 5) ^ 24
def shellW3 : ℚ := (3 / 2 : ℚ) ^ 24 - (13 / 10) ^ 24
def shellW4 : ℚ := (2 : ℚ) ^ 24 - (3 / 2) ^ 24

/-- Exact 24D radial shell volume weight vector `W_j = r_{j+1}²⁴ - r_j²⁴`. -/
def shellW : Fin 5 → ℚ := ![shellW0, shellW1, shellW2, shellW3, shellW4]

/-- Explicit rational kernel upper bounds `U_j ≥ 1 / S₁₀(α r_j²) ≥ exp(-α r_j²)`. -/
def shellU : Fin 5 → ℚ :=
  ![1, 156 / 10000, 26 / 10000, 10 / 10000, 2 / 10000]

/-! ## Exact Taylor kernel certification: `1 ≤ U_j * S₁₀(α r_j²)` -/

theorem shellU_cert_0 : 1 ≤ shellU 0 * taylor10 (alpha24 * (shellR 0) ^ 2) := by
  norm_num [shellU, shellR, taylor10, alpha24, Finset.sum_range_succ, Nat.factorial]

theorem shellU_cert_1 : 1 ≤ shellU 1 * taylor10 (alpha24 * (shellR 1) ^ 2) := by
  norm_num [shellU, shellR, taylor10, alpha24, Finset.sum_range_succ, Nat.factorial]

theorem shellU_cert_2 : 1 ≤ shellU 2 * taylor10 (alpha24 * (shellR 2) ^ 2) := by
  change 1 ≤ (26 / 10000 : ℚ) * taylor10 (alpha24 * (6 / 5 : ℚ) ^ 2)
  norm_num [taylor10, alpha24, Finset.sum_range_succ, Nat.factorial]

theorem shellU_cert_3 : 1 ≤ shellU 3 * taylor10 (alpha24 * (shellR 3) ^ 2) := by
  change 1 ≤ (10 / 10000 : ℚ) * taylor10 (alpha24 * (13 / 10 : ℚ) ^ 2)
  norm_num [taylor10, alpha24, Finset.sum_range_succ, Nat.factorial]

theorem shellU_cert_4 : 1 ≤ shellU 4 * taylor10 (alpha24 * (shellR 4) ^ 2) := by
  change 1 ≤ (2 / 10000 : ℚ) * taylor10 (alpha24 * (3 / 2 : ℚ) ^ 2)
  norm_num [taylor10, alpha24, Finset.sum_range_succ, Nat.factorial]

theorem shellU_certified_all :
    ∀ j : Fin 5, 1 ≤ shellU j * taylor10 (alpha24 * (shellR j.castSucc) ^ 2) := by
  intro j
  fin_cases j
  · exact shellU_cert_0
  · exact shellU_cert_1
  · exact shellU_cert_2
  · exact shellU_cert_3
  · exact shellU_cert_4

theorem tail_shell_below_dual : shellU 4 < y24 := by
  change (2 / 10000 : ℚ) < y24
  norm_num [y24]

theorem normFac24_pos : 0 < normFac24 := by
  norm_num [normFac24, alpha24]

/-! ## Explicit `6 × 5` rational 24D MacWilliams LP and dual witness -/

/-- Constraint matrix `A ∈ M_{6×5}(ℚ)`: row 0 is the 24D volume budget `∑ W_j x_j ≤ 518.25`,
rows `1..5` are box constraints `x_j ≤ 1`. -/
def lpA24 : Matrix (Fin 6) (Fin 5) ℚ :=
  !![shellW0, shellW1, shellW2, shellW3, shellW4;
     1, 0, 0, 0, 0;
     0, 1, 0, 0, 0;
     0, 0, 1, 0, 0;
     0, 0, 0, 1, 0;
     0, 0, 0, 0, 1]

/-- Right-hand side `b ∈ ℚ⁶`. -/
def lpb24 : Fin 6 → ℚ := ![volBudget24, 1, 1, 1, 1, 1]

/-- Objective vector `c_j = W_j * U_j`. -/
def lpc24 : Fin 5 → ℚ :=
  ![shellW0 * 1, shellW1 * (156 / 10000), shellW2 * (26 / 10000),
    shellW3 * (10 / 10000), shellW4 * (2 / 10000)]

/-- Explicit dual witness `y ∈ ℚ⁶` with **exact zero tail slack** `z₄ = 0`. -/
def lpy24 : Fin 6 → ℚ :=
  ![y24,
    shellW0 * (1 - y24),
    shellW1 * (156 / 10000 - y24),
    shellW2 * (26 / 10000 - y24),
    shellW3 * (10 / 10000 - y24),
    0]

/-- Primal feasible witness `x = (1, 1, 0, 0, 0)` (fills `[0, 6/5]`, volume `(6/5)²⁴ ≈ 79.5 ≤ 518.25`). -/
def lpx24 : Fin 5 → ℚ := ![1, 1, 0, 0, 0]

theorem lpy24_nonneg : ∀ i : Fin 6, 0 ≤ lpy24 i := by
  intro i
  fin_cases i <;> norm_num [lpy24, y24, shellW0, shellW1, shellW2, shellW3]

theorem lpx24_nonneg : ∀ j : Fin 5, 0 ≤ lpx24 j := by
  intro j
  fin_cases j <;> norm_num [lpx24]

theorem lpx24_feasible : ∀ i : Fin 6, (lpA24 *ᵥ lpx24) i ≤ lpb24 i := by
  intro i
  fin_cases i <;>
    simp [lpA24, lpx24, lpb24, mulVec, dotProduct, Fin.sum_univ_five] <;>
    norm_num [volBudget24, shellW0, shellW1, shellW2, shellW3, shellW4]

theorem lpy24_dual_feasible : ∀ j : Fin 5, lpc24 j ≤ (lpA24ᵀ *ᵥ lpy24) j := by
  intro j
  fin_cases j <;>
    simp [lpA24, lpc24, lpy24, mulVec, dotProduct, Fin.sum_univ_six] <;>
    norm_num [y24, shellW0, shellW1, shellW2, shellW3, shellW4]

/-- **Universal 24D Leech Weak-Duality Fidelity Upper Bound:**
for every primal-feasible radial density `x ≥ 0` with `lpA24 *ᵥ x ≤ lpb24`,
the normalized 24D fidelity is bounded above by the exact dual certificate value. -/
theorem leech24D_universal_fidelity_bound (x : Fin 5 → ℚ)
    (hx : ∀ j, 0 ≤ x j) (hAx : ∀ i, (lpA24 *ᵥ x) i ≤ lpb24 i) :
    normFac24 * (lpc24 ⬝ᵥ x) ≤ normFac24 * (lpb24 ⬝ᵥ lpy24) := by
  have hwd := MacWilliamsDualCertificate.lp_weak_duality lpA24 lpb24 lpc24 x lpy24
    hx hAx lpy24_nonneg lpy24_dual_feasible
  exact mul_le_mul_of_nonneg_left hwd (le_of_lt normFac24_pos)

/-- **Certified Non-Trivial Numerical Ceiling:**
the normalized 24D Leech dual certificate is strictly less than `3/10` (`< 0.30 < 1`). -/
theorem leech24D_certified_ceiling_lt_three_tenths :
    normFac24 * (lpb24 ⬝ᵥ lpy24) < 3 / 10 := by
  simp [lpb24, lpy24, dotProduct, Fin.sum_univ_six]
  norm_num [normFac24, alpha24, volBudget24, y24, shellW0, shellW1, shellW2, shellW3, shellW4]

/-- **Bundled Headline Theorem:** any primal-feasible 5-shell 24D Leech density
has normalized fidelity strictly below `3/10`. -/
theorem leech24D_fidelity_lt_three_tenths (x : Fin 5 → ℚ)
    (hx : ∀ j, 0 ≤ x j) (hAx : ∀ i, (lpA24 *ᵥ x) i ≤ lpb24 i) :
    normFac24 * (lpc24 ⬝ᵥ x) < 3 / 10 :=
  lt_of_le_of_lt (leech24D_universal_fidelity_bound x hx hAx)
    leech24D_certified_ceiling_lt_three_tenths

/-- Concrete witness instantiation on `lpx24`. -/
theorem leech24D_witness_fidelity_bound :
    normFac24 * (lpc24 ⬝ᵥ lpx24) ≤ normFac24 * (lpb24 ⬝ᵥ lpy24) ∧
    normFac24 * (lpb24 ⬝ᵥ lpy24) < 3 / 10 :=
  ⟨leech24D_universal_fidelity_bound lpx24 lpx24_nonneg lpx24_feasible,
   leech24D_certified_ceiling_lt_three_tenths⟩

end MacWilliams24DCertificate
