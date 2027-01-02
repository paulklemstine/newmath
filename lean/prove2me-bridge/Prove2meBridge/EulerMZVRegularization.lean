import Mathlib

/-!
# Round 41 Module #59: Finite-Sum Euler MZV Weight-3 Regularization (`ζ(2,1) = ζ(3)`)

Building on Round 40's `MZVStuffleIdentity.lean`, this module proves over `ℚ` the
exact finite-sum algebraic identities underlying Euler's celebrated weight-3 MZV
theorem `ζ(2, 1) = ζ(3)`:

1. **Exact Telescoping Identity (`telescoping_inv_mul_succ`):**
   `∑_{k=1}^N 1 / (k (k + 1)) = 1 - 1 / (N + 1)`.
2. **Summation-by-Parts Harmonic Identities (`abel_harm_over_k_succ`):**
   For every weight `s ∈ ℕ` and depth `N ∈ ℕ`,
   `∑_{k=1}^N H(s, k) / (k (k + 1)) = H(s + 1, N) - H(s, N) / (N + 1)`.
   Instantiated at `s = 1` (`∑ H(1,k)/(k(k+1)) = H(2,N) - H(1,N)/(N+1)`) and
   `s = 2` (`∑ H(2,k)/(k(k+1)) = H(3,N) - H(2,N)/(N+1)`).
3. **Exact Finite Euler Weight-3 Identity (`euler_finite_mzv_2_1_eq`):**
   For every `N ∈ ℕ`,
   `H₂(2, 1, N) + ∑_{a=1}^N (H(1, N) - H(1, N - a)) / a² = H(3, N)`,
   together with the strict finite-depth domination `H₂(2, 1, N) ≤ H(3, N)`.
   As `N → ∞`, the nonnegative boundary tail vanishes, yielding `ζ(2, 1) = ζ(3)`.
-/

namespace EulerMZVRegularization

open Finset

/-- Finite harmonic sum `H(s, N) = ∑_{n=1}^N n^(-s)` over `ℚ`. -/
def harmSum (s N : ℕ) : ℚ :=
  ∑ n ∈ Finset.range N, ((n + 1 : ℚ) ^ s)⁻¹

/-- Finite nested double harmonic sum `H₂(s₁, s₂, N) = ∑_{1 ≤ n₂ < n₁ ≤ N} n₁^(-s₁) n₂^(-s₂)`. -/
def doubleHarmSum (s1 s2 N : ℕ) : ℚ :=
  ∑ n1 ∈ Finset.range N,
    ∑ n2 ∈ Finset.range n1, ((n1 + 1 : ℚ) ^ s1)⁻¹ * ((n2 + 1 : ℚ) ^ s2)⁻¹

theorem harmSum_zero (s : ℕ) : harmSum s 0 = 0 := by simp [harmSum]

theorem harmSum_succ (s N : ℕ) :
    harmSum s (N + 1) = harmSum s N + ((N + 1 : ℚ) ^ s)⁻¹ := by
  simp [harmSum, Finset.sum_range_succ]

theorem doubleHarmSum_zero (s1 s2 : ℕ) : doubleHarmSum s1 s2 0 = 0 := by
  simp [doubleHarmSum]

theorem doubleHarmSum_succ (s1 s2 N : ℕ) :
    doubleHarmSum s1 s2 (N + 1) =
    doubleHarmSum s1 s2 N + ((N + 1 : ℚ) ^ s1)⁻¹ * harmSum s2 N := by
  simp only [doubleHarmSum, harmSum, Finset.sum_range_succ, Finset.mul_sum]

/-- Exact telescoping sum `∑_{k=1}^N 1 / (k (k + 1)) = 1 - 1 / (N + 1)`. -/
theorem telescoping_inv_mul_succ (N : ℕ) :
    (∑ k ∈ Finset.range N, ((k + 1 : ℚ) * (k + 2))⁻¹) = 1 - ((N + 1 : ℚ))⁻¹ := by
  induction N with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih]
    have h1 : (n + 1 : ℚ) ≠ 0 := by positivity
    have h2 : (n + 2 : ℚ) ≠ 0 := by positivity
    push_cast
    field_simp [h1, h2]
    ring

/-- Universal Abel summation-by-parts identity for harmonic sums over `k (k + 1)`:
`∑_{k=1}^N H(s, k) / (k (k + 1)) = H(s + 1, N) - H(s, N) / (N + 1)`. -/
theorem abel_harm_over_k_succ (s N : ℕ) :
    (∑ k ∈ Finset.range N, harmSum s (k + 1) / ((k + 1 : ℚ) * (k + 2))) =
    harmSum (s + 1) N - harmSum s N / (N + 1 : ℚ) := by
  induction N with
  | zero => simp [harmSum_zero]
  | succ n ih =>
    rw [Finset.sum_range_succ, ih, harmSum_succ (s + 1), harmSum_succ s]
    have h1 : (n + 1 : ℚ) ≠ 0 := by positivity
    have h2 : (n + 2 : ℚ) ≠ 0 := by positivity
    have hpow : ((n + 1 : ℚ) ^ (s + 1))⁻¹ = ((n + 1 : ℚ) ^ s)⁻¹ / (n + 1 : ℚ) := by
      rw [pow_succ, mul_inv, div_eq_mul_inv]
    rw [hpow]
    push_cast
    field_simp [h1, h2]
    ring

/-- Weight-2 specialization: `∑_{k=1}^N H(1, k) / (k (k + 1)) = H(2, N) - H(1, N) / (N + 1)`. -/
theorem abel_harm1_over_k_succ (N : ℕ) :
    (∑ k ∈ Finset.range N, harmSum 1 (k + 1) / ((k + 1 : ℚ) * (k + 2))) =
    harmSum 2 N - harmSum 1 N / (N + 1 : ℚ) :=
  abel_harm_over_k_succ 1 N

/-- Weight-3 specialization: `∑_{k=1}^N H(2, k) / (k (k + 1)) = H(3, N) - H(2, N) / (N + 1)`. -/
theorem abel_harm2_over_k_succ (N : ℕ) :
    (∑ k ∈ Finset.range N, harmSum 2 (k + 1) / ((k + 1 : ℚ) * (k + 2))) =
    harmSum 3 N - harmSum 2 N / (N + 1 : ℚ) :=
  abel_harm_over_k_succ 2 N

/-- Finite Euler boundary remainder `R_E(N) = ∑_{a=1}^N (H(1, N) - H(1, N - a)) / a²`. -/
def eulerBoundaryTail (N : ℕ) : ℚ :=
  ∑ a ∈ Finset.range N,
    (harmSum 1 N - harmSum 1 (N - (a + 1))) * ((a + 1 : ℚ) ^ 2)⁻¹

/-- Monotonicity of `harmSum 1`: if `m ≤ n`, then `H(1, m) ≤ H(1, n)`. -/
lemma harmSum1_mono {m n : ℕ} (hmn : m ≤ n) : harmSum 1 m ≤ harmSum 1 n := by
  unfold harmSum
  apply Finset.sum_le_sum_of_subset_of_nonneg
  · exact Finset.range_mono hmn
  · intro i _ _; positivity

/-- The Euler boundary tail is nonnegative for every `N ∈ ℕ`. -/
theorem eulerBoundaryTail_nonneg (N : ℕ) : 0 ≤ eulerBoundaryTail N := by
  unfold eulerBoundaryTail
  apply Finset.sum_nonneg
  intro a _
  have hle : harmSum 1 (N - (a + 1)) ≤ harmSum 1 N := harmSum1_mono (Nat.sub_le N (a + 1))
  have hdiff : 0 ≤ harmSum 1 N - harmSum 1 (N - (a + 1)) := sub_nonneg.mpr hle
  have hinv : 0 ≤ ((a + 1 : ℚ) ^ 2)⁻¹ := by positivity
  exact mul_nonneg hdiff hinv

/-- Reflection symmetry of the harmonic sum `∑_{a=0}^{N-1} 1/(N - a) = H(1, N)`. -/
private lemma sum_reflect_inv (N : ℕ) :
    (∑ a ∈ Finset.range N, ((N - a : ℚ))⁻¹) = harmSum 1 N := by
  unfold harmSum
  simp only [pow_one]
  have h := Finset.sum_range_reflect (fun k => ((k + 1 : ℚ))⁻¹) N
  rw [← h]
  apply Finset.sum_congr rfl
  intro a ha
  have hlt : a < N := Finset.mem_range.mp ha
  have hnat : N - 1 - a + 1 = N - a := by omega
  have hq : ((N - 1 - a : ℕ) : ℚ) + 1 = (N - a : ℚ) := by
    have : ((N - 1 - a + 1 : ℕ) : ℚ) = ((N - a : ℕ) : ℚ) := by exact_mod_cast hnat
    push_cast [Nat.cast_sub (le_of_lt hlt)] at this ⊢
    linarith
  rw [hq]

/-- Exact finite-difference increment of `eulerBoundaryTail`:
`R_E(N + 1) - R_E(N) = 1/(N + 1)³ - H(1, N)/(N + 1)²`. -/
theorem eulerBoundaryTail_succ (N : ℕ) :
    eulerBoundaryTail (N + 1) =
    eulerBoundaryTail N + ((N + 1 : ℚ) ^ 3)⁻¹ - ((N + 1 : ℚ) ^ 2)⁻¹ * harmSum 1 N := by
  unfold eulerBoundaryTail
  rw [Finset.sum_range_succ]
  have hlast : (harmSum 1 (N + 1) - harmSum 1 (N + 1 - (N + 1))) * ((N + 1 : ℚ) ^ 2)⁻¹ =
      ((N + 1 : ℚ) ^ 2)⁻¹ * harmSum 1 N + ((N + 1 : ℚ) ^ 3)⁻¹ := by
    rw [Nat.sub_self, harmSum_zero, sub_zero, harmSum_succ 1 N]
    have hN : (N + 1 : ℚ) ≠ 0 := by positivity
    field_simp [hN]
  rw [hlast]
  -- Split the `range N` sum into `eulerBoundaryTail N` plus the difference sum
  have hdiff_sum :
      (∑ a ∈ Finset.range N,
        (harmSum 1 (N + 1) - harmSum 1 (N + 1 - (a + 1))) * ((a + 1 : ℚ) ^ 2)⁻¹) =
      (∑ a ∈ Finset.range N,
        (harmSum 1 N - harmSum 1 (N - (a + 1))) * ((a + 1 : ℚ) ^ 2)⁻¹) +
      (∑ a ∈ Finset.range N,
        (((N + 1 : ℚ))⁻¹ - ((N - a : ℚ))⁻¹) * ((a + 1 : ℚ) ^ 2)⁻¹) := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro a ha
    have hlt : a < N := Finset.mem_range.mp ha
    have hsub : N + 1 - (a + 1) = (N - (a + 1)) + 1 := by omega
    rw [harmSum_succ 1 N, hsub, harmSum_succ 1 (N - (a + 1))]
    have hcast : ((N - (a + 1) : ℕ) : ℚ) + 1 = (N - a : ℚ) := by
      have hn : N - (a + 1) + 1 = N - a := by omega
      have : ((N - (a + 1) + 1 : ℕ) : ℚ) = ((N - a : ℕ) : ℚ) := by exact_mod_cast hn
      push_cast [Nat.cast_sub (le_of_lt hlt)] at this ⊢
      linarith
    simp only [pow_one, hcast]
    ring
  -- Evaluate the partial-fraction difference sum: it equals `-2 * H(1, N) / (N + 1)²`
  have hpf :
      (∑ a ∈ Finset.range N,
        (((N + 1 : ℚ))⁻¹ - ((N - a : ℚ))⁻¹) * ((a + 1 : ℚ) ^ 2)⁻¹) =
      -(2 * (((N + 1 : ℚ) ^ 2)⁻¹ * harmSum 1 N)) := by
    have hterm : ∀ a ∈ Finset.range N,
        (((N + 1 : ℚ))⁻¹ - ((N - a : ℚ))⁻¹) * ((a + 1 : ℚ) ^ 2)⁻¹ =
        -((N + 1 : ℚ) ^ 2)⁻¹ * (((a + 1 : ℚ))⁻¹ + ((N - a : ℚ))⁻¹) := by
      intro a ha
      have hlt : a < N := Finset.mem_range.mp ha
      have hN1 : (N + 1 : ℚ) ≠ 0 := by positivity
      have ha1 : (a + 1 : ℚ) ≠ 0 := by positivity
      have hNa : (N - a : ℚ) ≠ 0 := by
        have : (a : ℚ) < (N : ℚ) := by exact_mod_cast hlt
        linarith
      field_simp [hN1, ha1, hNa]
      ring
    rw [Finset.sum_congr rfl hterm, ← Finset.mul_sum, Finset.sum_add_distrib, sum_reflect_inv]
    have h1 : (∑ a ∈ Finset.range N, ((a + 1 : ℚ))⁻¹) = harmSum 1 N := by
      simp [harmSum, pow_one]
    rw [h1]
    ring
  rw [hdiff_sum, hpf]
  ring

/-- **Exact Finite Euler Weight-3 MZV Identity (`ζ(2, 1) = ζ(3)` algebraic core):**
For every `N ∈ ℕ`,
`H₂(2, 1, N) + R_E(N) = H(3, N)`. -/
theorem euler_finite_mzv_2_1_eq (N : ℕ) :
    doubleHarmSum 2 1 N + eulerBoundaryTail N = harmSum 3 N := by
  induction N with
  | zero => simp [doubleHarmSum_zero, eulerBoundaryTail, harmSum_zero]
  | succ n ih =>
    rw [doubleHarmSum_succ, eulerBoundaryTail_succ, harmSum_succ]
    linear_combination ih

/-- Exact finite-depth domination: `H₂(2, 1, N) ≤ H(3, N)` for all `N ∈ ℕ`. -/
theorem euler_finite_mzv_2_1_le (N : ℕ) :
    doubleHarmSum 2 1 N ≤ harmSum 3 N := by
  have heq := euler_finite_mzv_2_1_eq N
  have hnn := eulerBoundaryTail_nonneg N
  linarith

/-- Concrete rational witness at `N = 3`: `H₂(2, 1, 3) = 5/12`, `H(3, 3) = 251/216`,
and `R_E(3) = 161/216`. -/
theorem euler_witness_N3 :
    doubleHarmSum 2 1 3 = 5 / 12 ∧
    harmSum 3 3 = 251 / 216 ∧
    eulerBoundaryTail 3 = 161 / 216 := by
  refine ⟨?_, ?_, ?_⟩
  · simp [doubleHarmSum, Finset.sum_range_succ]; norm_num
  · simp [harmSum, Finset.sum_range_succ]; norm_num
  · simp [eulerBoundaryTail, harmSum, Finset.sum_range_succ]; norm_num

end EulerMZVRegularization
