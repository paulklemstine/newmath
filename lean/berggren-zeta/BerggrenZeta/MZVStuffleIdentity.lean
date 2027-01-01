import Mathlib

/-!
# Hidden-Gem 6 Fusion: Multiple Zeta Value Stuffle Multiplication Identity (Module #55)

Fuses our Round 22 Multiple Zeta Value (MZV) archive into the active Lean 4 core
by defining exact rational finite harmonic sums `H(s, N)` and nested double harmonic
sums `H₂(s₁, s₂, N)` and proving by induction on `N` the universal stuffle algebra
multiplication law:

```
H(s₁, N) * H(s₂, N) = H₂(s₁, s₂, N) + H₂(s₂, s₁, N) + H(s₁ + s₂, N)
```

for all exponents `s₁, s₂ ∈ ℕ` and all truncation depths `N ∈ ℕ`, with explicit
instantiations at `(s₁, s₂) = (2, 2)` and `(2, 3)` and exact rational evaluations.
-/

namespace BerggrenZeta.MZVStuffleIdentity

open Finset

/-- Finite harmonic sum `H(s, N) = ∑_{n=1}^N n^(-s)` over `ℚ`. -/
def harmSum (s N : ℕ) : ℚ :=
  ∑ n ∈ Finset.range N, ((n + 1 : ℚ) ^ s)⁻¹

/-- Finite nested double harmonic sum `H₂(s₁, s₂, N) = ∑_{1 ≤ n₂ < n₁ ≤ N} n₁^(-s₁) n₂^(-s₂)` over `ℚ`. -/
def doubleHarmSum (s1 s2 N : ℕ) : ℚ :=
  ∑ n1 ∈ Finset.range N,
    ∑ n2 ∈ Finset.range n1, ((n1 + 1 : ℚ) ^ s1)⁻¹ * ((n2 + 1 : ℚ) ^ s2)⁻¹

theorem harmSum_zero (s : ℕ) : harmSum s 0 = 0 := by
  simp [harmSum]

theorem doubleHarmSum_zero (s1 s2 : ℕ) : doubleHarmSum s1 s2 0 = 0 := by
  simp [doubleHarmSum]

theorem harmSum_succ (s N : ℕ) :
    harmSum s (N + 1) = harmSum s N + ((N + 1 : ℚ) ^ s)⁻¹ := by
  simp [harmSum, Finset.sum_range_succ]

theorem doubleHarmSum_succ (s1 s2 N : ℕ) :
    doubleHarmSum s1 s2 (N + 1) =
    doubleHarmSum s1 s2 N + ((N + 1 : ℚ) ^ s1)⁻¹ * harmSum s2 N := by
  simp only [doubleHarmSum, harmSum, Finset.sum_range_succ, Finset.mul_sum]

/-- **Universal MZV Stuffle Multiplication Identity (all `s₁, s₂, N ∈ ℕ`):**
`H(s₁, N) * H(s₂, N) = H₂(s₁, s₂, N) + H₂(s₂, s₁, N) + H(s₁ + s₂, N)`. -/
theorem mzv_stuffle_identity (s1 s2 N : ℕ) :
    harmSum s1 N * harmSum s2 N =
    doubleHarmSum s1 s2 N + doubleHarmSum s2 s1 N + harmSum (s1 + s2) N := by
  induction N with
  | zero =>
    simp [harmSum_zero, doubleHarmSum_zero]
  | succ k ih =>
    rw [harmSum_succ, harmSum_succ, doubleHarmSum_succ, doubleHarmSum_succ, harmSum_succ]
    have hpow : (((k + 1 : ℚ) ^ (s1 + s2))⁻¹) = ((k + 1 : ℚ) ^ s1)⁻¹ * ((k + 1 : ℚ) ^ s2)⁻¹ := by
      rw [pow_add, mul_inv]
    rw [hpow]
    linear_combination ih

/-- Symmetric-weight corollary: `H(s, N)² = 2 H₂(s, s, N) + H(2s, N)`. -/
theorem mzv_stuffle_sq (s N : ℕ) :
    harmSum s N ^ 2 = 2 * doubleHarmSum s s N + harmSum (s + s) N := by
  have h := mzv_stuffle_identity s s N
  linear_combination h

/-- Explicit `(s₁, s₂) = (2, 2)` instantiation: `H(2, N)² = 2 H₂(2, 2, N) + H(4, N)`. -/
theorem mzv_stuffle_2_2 (N : ℕ) :
    harmSum 2 N ^ 2 = 2 * doubleHarmSum 2 2 N + harmSum 4 N :=
  mzv_stuffle_sq 2 N

/-- Explicit `(s₁, s₂) = (2, 3)` instantiation: `H(2, N) H(3, N) = H₂(2, 3, N) + H₂(3, 2, N) + H(5, N)`. -/
theorem mzv_stuffle_2_3 (N : ℕ) :
    harmSum 2 N * harmSum 3 N =
    doubleHarmSum 2 3 N + doubleHarmSum 3 2 N + harmSum 5 N :=
  mzv_stuffle_identity 2 3 N

/-- Concrete exact rational witness at `N = 3`, `(2, 2)`: `H(2, 3) = 49/36`, `H(4, 3) = 1393/1296`. -/
theorem harmSum_2_3_val : harmSum 2 3 = 49 / 36 := by
  simp [harmSum, Finset.sum_range_succ]
  norm_num

theorem doubleHarmSum_2_2_3_val : doubleHarmSum 2 2 3 = 504 / 1296 := by
  simp [doubleHarmSum, Finset.sum_range_succ]
  norm_num

end BerggrenZeta.MZVStuffleIdentity
