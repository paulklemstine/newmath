import Mathlib

/-!
# Hidden-Gem 7 Fusion: Hyperbolic Silver-Ratio Pell Spine of the Berggren Tree (Module #56)

Fuses our early `BerggrenZetaSilver.lean` archive into the active core by certifying
the hyperbolic central branch `B` of the Berggren tree:

1. `M_B = !![2, 1; 1, 0]` satisfies `det(M_B) = -1`, `tr(M_B) = 2`, and `M_B² = 2 M_B + I`.
2. The Silver Ratio `δ_S = 1 + √2` satisfies `δ_S² = 2 δ_S + 1` and is an exact
   eigenvalue of `M_B` with eigenvector `(δ_S, 1)` (`MB_silver_eigenvector`).
3. The hypotenuse scaling eigenvalue is `λ_B = δ_S² = 3 + 2√2` (`silver_hypotenuse_eigenvalue`).
4. Iterating the Berggren `B`-matrix on the root Pythagorean triple `(3, 4, 5)`
   preserves BOTH the Pythagorean equation `a_k² + b_k² = c_k²` AND the exact
   near-isosceles Pell invariant `a_k - b_k = (-1)^(k + 1)` (`|a_k - b_k| = 1`)
   for all `k ∈ ℕ`!
-/

namespace BerggrenZeta.SilverRatioPellSpine

open Matrix

/-- Hyperbolic Berggren Euclid-parameter matrix `M_B = [[2, 1], [1, 0]]` over `ℤ`. -/
def MB : Matrix (Fin 2) (Fin 2) ℤ :=
  !![2, 1; 1, 0]

/-- Real embedding of `M_B`. -/
def MB_real : Matrix (Fin 2) (Fin 2) ℝ :=
  !![2, 1; 1, 0]

/-- The Silver Ratio `δ_S = 1 + √2`. -/
noncomputable def deltaS : ℝ := 1 + Real.sqrt 2

private lemma sq_sqrt2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)

theorem MB_det : Matrix.det MB = -1 := by decide
theorem MB_trace : Matrix.trace MB = 2 := by decide
theorem MB_cayley_hamilton : MB * MB = (2 : ℤ) • MB + 1 := by decide

theorem deltaS_pos : 0 < deltaS := by
  unfold deltaS
  linarith [Real.sqrt_nonneg 2]

/-- Quadratic equation `δ_S² = 2 δ_S + 1`. -/
theorem deltaS_sq : deltaS ^ 2 = 2 * deltaS + 1 := by
  unfold deltaS
  nlinarith [sq_sqrt2]

/-- Hypotenuse scaling eigenvalue `λ_B = δ_S² = 3 + 2√2`. -/
theorem silver_hypotenuse_eigenvalue : deltaS ^ 2 = 3 + 2 * Real.sqrt 2 := by
  unfold deltaS
  nlinarith [sq_sqrt2]

/-- Exact eigenvector equation `M_B *ᵥ ![δ_S, 1] = δ_S • ![δ_S, 1]`. -/
theorem MB_silver_eigenvector :
    MB_real.mulVec ![deltaS, 1] = deltaS • ![deltaS, 1] := by
  ext i
  fin_cases i
  · simp [MB_real, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    linarith [deltaS_sq]
  · simp [MB_real, Matrix.mulVec, dotProduct, Fin.sum_univ_two]

/-! ### Berggren `B`-Branch Pythagorean Triple Iteration & Pell Invariant `|a_k - b_k| = 1` -/

/-- One step of the central Berggren `B` transformation on a triple `(a, b, c)`. -/
def stepB (t : ℤ × ℤ × ℤ) : ℤ × ℤ × ℤ :=
  let (a, b, c) := t
  (a + 2 * b + 2 * c, 2 * a + b + 2 * c, 2 * a + 2 * b + 3 * c)

/-- The `k`-th triple along the central `B`-spine starting from `(3, 4, 5)`. -/
def bTriple : ℕ → ℤ × ℤ × ℤ
  | 0 => (3, 4, 5)
  | k + 1 => stepB (bTriple k)

theorem bTriple_0 : bTriple 0 = (3, 4, 5) := rfl
theorem bTriple_1 : bTriple 1 = (21, 20, 29) := by decide
theorem bTriple_2 : bTriple 2 = (119, 120, 169) := by decide

/-- Every triple along the `B`-spine is Pythagorean: `a_k² + b_k² = c_k²`. -/
theorem bTriple_pythagorean (k : ℕ) :
    let (a, b, c) := bTriple k
    a ^ 2 + b ^ 2 = c ^ 2 := by
  induction k with
  | zero =>
    simp [bTriple]
  | succ n ih =>
    rcases h : bTriple n with ⟨a, b, c⟩
    rw [h] at ih
    simp only [bTriple, h, stepB]
    linear_combination ih

/-- **Alternating Pell Leg-Difference Invariant:** `a_k - b_k = (-1)^(k + 1)` for all `k ∈ ℕ`. -/
theorem bTriple_leg_diff_alternating (k : ℕ) :
    let (a, b, _) := bTriple k
    a - b = (-1 : ℤ) ^ (k + 1) := by
  induction k with
  | zero =>
    simp [bTriple]
  | succ n ih =>
    rcases h : bTriple n with ⟨a, b, c⟩
    rw [h] at ih
    simp only [bTriple, h, stepB]
    rw [pow_succ]
    linear_combination -ih

/-- **Exact Near-Isosceles Spine Invariant:** `|a_k - b_k| = 1` for all `k ∈ ℕ`. -/
theorem bTriple_leg_diff_abs_one (k : ℕ) :
    let (a, b, _) := bTriple k
    |a - b| = 1 := by
  have h := bTriple_leg_diff_alternating k
  rcases hEq : bTriple k with ⟨a, b, c⟩
  simp only [hEq] at h ⊢
  rw [h, abs_pow, abs_neg, abs_one, one_pow]

end BerggrenZeta.SilverRatioPellSpine
