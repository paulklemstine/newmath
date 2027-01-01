import Mathlib
import BerggrenZeta.BrandtIharaRamanujanBridge

/-!
# Genus-2 Irrational Brandt–Hecke Algebra & Ihara Graph RH at Level 23

This module elevates our Round 34–36 certified genus-1 Brandt–Hecke trilogy
(`X₀(11)`, `X₀(14)`, `X₀(15)`) to **genus-2 prime level `N = 23`**, where the
cusp space `S₂(Γ₀(23))` is 2-dimensional and irreducible over `ℚ` with irrational
Hecke eigenvalues in the real quadratic field `ℚ(√5)`.

We define the explicit `3 × 3` integer Brandt matrices `B₂₃(2)`, `B₂₃(3)`, `B₂₃(5)`
with unit weights `w = (3, 2, 1)` (mass `1/3 + 1/2 + 1 = 11/6 = (23 - 1)/12`) and
prove:
1. Exact pairwise commutativity `B₂₃(p) B₂₃(q) = B₂₃(q) B₂₃(p)` for `p, q ∈ {2, 3, 5}`;
2. Exact detailed balance `(B₂₃(p) · diag(3, 2, 1))ᵀ = B₂₃(p) · diag(3, 2, 1)`;
3. Exact Eisenstein eigenvector `v_E = (1, 1, 1)` with eigenvalue `p + 1`;
4. Exact factored Cayley–Hamilton identities isolating the quadratic minimal
   polynomials `x² + x - 1` (`p = 2`), `x² - 5` (`p = 3`), and `x² + 2x - 4` (`p = 5`);
5. Deligne's Ramanujan–Petersson bound `λ² ≤ 4p` for all **six** irrational
   eigenvalues in `ℚ(√5)`;
6. Direct instantiation of `BrandtIharaRamanujanBridge.root_normSq_of_ramanujan`,
   machine-certifying the **Ihara Graph Riemann Hypothesis** (`normSq u = p⁻¹`)
   on a genus-2 irrational SQIsign isogeny graph.
-/

namespace BerggrenZeta.BrandtGenus2D23

open Matrix BerggrenZeta.BrandtIharaRamanujanBridge

/-- Brandt matrix `B₂₃(2)` of level 23, degree 3 (`p = 2`). -/
def B23_2 : Matrix (Fin 3) (Fin 3) ℤ :=
  !![0, 0, 3; 0, 1, 2; 1, 1, 1]

/-- Brandt matrix `B₂₃(3)` of level 23, degree 4 (`p = 3`). -/
def B23_3 : Matrix (Fin 3) (Fin 3) ℤ :=
  !![1, 3, 0; 2, 0, 2; 0, 1, 3]

/-- Brandt matrix `B₂₃(5)` of level 23, degree 6 (`p = 5`). -/
def B23_5 : Matrix (Fin 3) (Fin 3) ℤ :=
  !![0, 0, 6; 0, 2, 4; 2, 2, 2]

/-- Unit-group weight matrix `diag(3, 2, 1)` for `B_{23, ∞}`. -/
def W23 : Matrix (Fin 3) (Fin 3) ℤ :=
  !![3, 0, 0; 0, 2, 0; 0, 0, 1]

/-- Eisenstein right eigenvector `(1, 1, 1)`. -/
def vEis23 : Fin 3 → ℤ := ![1, 1, 1]

/-- Exact Eichler mass formula `1/3 + 1/2 + 1/1 = (23 - 1)/12` over `ℚ`. -/
theorem eichler_mass_23 : (1 : ℚ) / 3 + 1 / 2 + 1 / 1 = (23 - 1 : ℚ) / 12 := by norm_num

/-- Pairwise commutativity of `B₂₃(2)`, `B₂₃(3)`, `B₂₃(5)`. -/
theorem B23_2_3_comm : B23_2 * B23_3 = B23_3 * B23_2 := by decide
theorem B23_2_5_comm : B23_2 * B23_5 = B23_5 * B23_2 := by decide
theorem B23_3_5_comm : B23_3 * B23_5 = B23_5 * B23_3 := by decide

/-- Exact detailed balance `(B₂₃(p) * W₂₃)ᵀ = B₂₃(p) * W₂₃`. -/
theorem B23_2_detailed_balance : (B23_2 * W23)ᵀ = B23_2 * W23 := by decide
theorem B23_3_detailed_balance : (B23_3 * W23)ᵀ = B23_3 * W23 := by decide
theorem B23_5_detailed_balance : (B23_5 * W23)ᵀ = B23_5 * W23 := by decide

/-- Eisenstein eigenvalue `p + 1` on `vEis23 = (1, 1, 1)`. -/
theorem B23_2_eis : B23_2.mulVec vEis23 = (3 : ℤ) • vEis23 := by decide
theorem B23_3_eis : B23_3.mulVec vEis23 = (4 : ℤ) • vEis23 := by decide
theorem B23_5_eis : B23_5.mulVec vEis23 = (6 : ℤ) • vEis23 := by decide

/-- Exact factored Cayley–Hamilton identities isolating the quadratic minimal polynomials
of the irrational `ℚ(√5)` cusp eigenvalues. -/
theorem B23_2_charpoly_factored :
    (B23_2 - (3 : ℤ) • (1 : Matrix (Fin 3) (Fin 3) ℤ)) *
    (B23_2 * B23_2 + B23_2 - (1 : Matrix (Fin 3) (Fin 3) ℤ)) = 0 := by decide

theorem B23_3_charpoly_factored :
    (B23_3 - (4 : ℤ) • (1 : Matrix (Fin 3) (Fin 3) ℤ)) *
    (B23_3 * B23_3 - (5 : ℤ) • (1 : Matrix (Fin 3) (Fin 3) ℤ)) = 0 := by decide

theorem B23_5_charpoly_factored :
    (B23_5 - (6 : ℤ) • (1 : Matrix (Fin 3) (Fin 3) ℤ)) *
    (B23_5 * B23_5 + (2 : ℤ) • B23_5 - (4 : ℤ) • (1 : Matrix (Fin 3) (Fin 3) ℤ)) = 0 := by decide

/-! ### Explicit Irrational Cusp Eigenvalues in `ℚ(√5)` & Ramanujan Bounds -/

noncomputable def a23_2_plus : ℝ := (-1 + Real.sqrt 5) / 2
noncomputable def a23_2_minus : ℝ := (-1 - Real.sqrt 5) / 2
noncomputable def a23_3_plus : ℝ := Real.sqrt 5
noncomputable def a23_3_minus : ℝ := -Real.sqrt 5
noncomputable def a23_5_plus : ℝ := -1 + Real.sqrt 5
noncomputable def a23_5_minus : ℝ := -1 - Real.sqrt 5

private lemma sq_sqrt_five : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)

private lemma sqrt_five_bounds : 2 < Real.sqrt 5 ∧ Real.sqrt 5 < 3 := by
  constructor
  · have h : (2 : ℝ) ^ 2 < 5 := by norm_num
    nlinarith [sq_sqrt_five, Real.sqrt_nonneg 5]
  · have h : 5 < (3 : ℝ) ^ 2 := by norm_num
    nlinarith [sq_sqrt_five, Real.sqrt_nonneg 5]

theorem a23_2_plus_minpoly : a23_2_plus ^ 2 + a23_2_plus - 1 = 0 := by
  unfold a23_2_plus; nlinarith [sq_sqrt_five]

theorem a23_2_minus_minpoly : a23_2_minus ^ 2 + a23_2_minus - 1 = 0 := by
  unfold a23_2_minus; nlinarith [sq_sqrt_five]

theorem a23_3_plus_minpoly : a23_3_plus ^ 2 - 5 = 0 := by
  unfold a23_3_plus; linarith [sq_sqrt_five]

theorem a23_3_minus_minpoly : a23_3_minus ^ 2 - 5 = 0 := by
  unfold a23_3_minus; nlinarith [sq_sqrt_five]

theorem a23_5_plus_minpoly : a23_5_plus ^ 2 + 2 * a23_5_plus - 4 = 0 := by
  unfold a23_5_plus; nlinarith [sq_sqrt_five]

theorem a23_5_minus_minpoly : a23_5_minus ^ 2 + 2 * a23_5_minus - 4 = 0 := by
  unfold a23_5_minus; nlinarith [sq_sqrt_five]

theorem a23_2_plus_ramanujan : a23_2_plus ^ 2 ≤ 4 * 2 := by
  unfold a23_2_plus; nlinarith [sq_sqrt_five, sqrt_five_bounds.1, sqrt_five_bounds.2]

theorem a23_2_minus_ramanujan : a23_2_minus ^ 2 ≤ 4 * 2 := by
  unfold a23_2_minus; nlinarith [sq_sqrt_five, sqrt_five_bounds.1, sqrt_five_bounds.2]

theorem a23_3_plus_ramanujan : a23_3_plus ^ 2 ≤ 4 * 3 := by
  unfold a23_3_plus; nlinarith [sq_sqrt_five]

theorem a23_3_minus_ramanujan : a23_3_minus ^ 2 ≤ 4 * 3 := by
  unfold a23_3_minus; nlinarith [sq_sqrt_five]

theorem a23_5_plus_ramanujan : a23_5_plus ^ 2 ≤ 4 * 5 := by
  unfold a23_5_plus; nlinarith [sq_sqrt_five, sqrt_five_bounds.1, sqrt_five_bounds.2]

theorem a23_5_minus_ramanujan : a23_5_minus ^ 2 ≤ 4 * 5 := by
  unfold a23_5_minus; nlinarith [sq_sqrt_five, sqrt_five_bounds.1, sqrt_five_bounds.2]

/-! ### Genus-2 Irrational Ihara Graph Riemann Hypothesis (`N = 23`) -/

/-- **Genus-2 Irrational SQIsign Graph Riemann Hypothesis (`X₀(23)`):**
Every complex root `u` of the local Ihara zeta factor `1 - λ u + p u² = 0` for
all six irrational `ℚ(√5)` cuspidal eigenvalues of `B₂₃(2)`, `B₂₃(3)`, `B₂₃(5)`
lies strictly on the critical circle `normSq u = p⁻¹`. -/
theorem brandt_level23_graph_RH :
    (∀ u : ℂ, iharaLocalFactor 2 a23_2_plus u = 0 → Complex.normSq u = (2 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 2 a23_2_minus u = 0 → Complex.normSq u = (2 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 3 a23_3_plus u = 0 → Complex.normSq u = (3 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 3 a23_3_minus u = 0 → Complex.normSq u = (3 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 5 a23_5_plus u = 0 → Complex.normSq u = (5 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 5 a23_5_minus u = 0 → Complex.normSq u = (5 : ℝ)⁻¹) :=
  ⟨fun _ hu => root_normSq_of_ramanujan (by norm_num) a23_2_plus_ramanujan hu,
   fun _ hu => root_normSq_of_ramanujan (by norm_num) a23_2_minus_ramanujan hu,
   fun _ hu => root_normSq_of_ramanujan (by norm_num) a23_3_plus_ramanujan hu,
   fun _ hu => root_normSq_of_ramanujan (by norm_num) a23_3_minus_ramanujan hu,
   fun _ hu => root_normSq_of_ramanujan (by norm_num) a23_5_plus_ramanujan hu,
   fun _ hu => root_normSq_of_ramanujan (by norm_num) a23_5_minus_ramanujan hu⟩

end BerggrenZeta.BrandtGenus2D23
