import Mathlib

/-!
# Non-Hermitian Exceptional-Point Jordan Block & `√ε` Splitting (Module #50 — Golden Jubilee)

This module formally certifies the algebraic mechanism behind Non-Hermitian
Exceptional-Point (EP) square-root sensitivity enhancement (`Δλ = 2√ε` vs.
Hermitian linear splitting `Δλ = 2ε`):

1. Defines the `2 × 2` perturbed Jordan block `H(ε) = !![λ₀, 1; ε, λ₀]` over `ℂ`.
2. Proves the exact characteristic polynomial
   `det(λ I - H(ε)) = (λ - λ₀)² - ε`.
3. Proves that every eigenvalue `λ` of `H(ε)` satisfies `(λ - λ₀)² = ε`.
4. Proves that at `ε = 0` (the Exceptional Point), every eigenvector has second
   component `0` (geometric multiplicity 1 < algebraic multiplicity 2 — true
   eigenvector coalescence).
5. Constructs explicit nonzero eigenvectors for `λ± = λ₀ ± √ε` when `ε ≥ 0` and
   proves the exact square-root splitting `‖λ₊ - λ₋‖ = 2 √ε`.
6. Contrasts formally against the diagonal Hermitian perturbation
   `diag(λ₀ + ε, λ₀ - ε)` whose splitting is linear `2 ε`, and proves
   `2 ε < 2 √ε` for all `0 < ε < 1`.
-/

namespace ExceptionalPointJordanBlock

open Matrix

/-- Perturbed `2 × 2` Non-Hermitian Exceptional-Point Jordan block `[[λ₀, 1], [ε, λ₀]]`. -/
def jordanEP (lam0 eps : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![lam0, 1; eps, lam0]

/-- Diagonal Hermitian linear-perturbation control `diag(λ₀ + ε, λ₀ - ε)`. -/
def hermDiag (lam0 eps : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![lam0 + eps, 0; 0, lam0 - eps]

/-- Exact characteristic determinant `det(λ I - H(ε)) = (λ - λ₀)² - ε`. -/
theorem jordanEP_det_charpoly (lam0 eps lam : ℂ) :
    Matrix.det (lam • (1 : Matrix (Fin 2) (Fin 2) ℂ) - jordanEP lam0 eps) =
    (lam - lam0) ^ 2 - eps := by
  simp [jordanEP, Matrix.det_fin_two]
  ring

/-- Every eigenvalue `λ` of `jordanEP lam0 eps` (with a nonzero eigenvector `v`)
satisfies `(λ - λ₀)² = ε`. -/
theorem jordanEP_eigenvalue_sq {lam0 eps lam : ℂ} {v : Fin 2 → ℂ}
    (hv : v ≠ 0) (heig : (jordanEP lam0 eps).mulVec v = lam • v) :
    (lam - lam0) ^ 2 = eps := by
  have h0 : lam0 * v 0 + v 1 = lam * v 0 := by
    have := congrFun heig 0
    simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two] at this
    exact this
  have h1 : eps * v 0 + lam0 * v 1 = lam * v 1 := by
    have := congrFun heig 1
    simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two] at this
    exact this
  have hv1 : v 1 = (lam - lam0) * v 0 := by linear_combination h0
  have hv0_ne : v 0 ≠ 0 := by
    intro h0z
    apply hv
    ext i
    fin_cases i
    · exact h0z
    · simp [hv1, h0z]
  have hmul : ((lam - lam0) ^ 2 - eps) * v 0 = 0 := by
    rw [hv1] at h1
    linear_combination -h1
  rcases mul_eq_zero.mp hmul with h | h
  · exact sub_eq_zero.mp h
  · exact absurd h hv0_ne

/-- At the unperturbed Exceptional Point `ε = 0`, every eigenvector has `v 1 = 0`
(defective 1-dimensional eigenspace — geometric multiplicity 1). -/
theorem jordanEP_zero_coalescence {lam0 lam : ℂ} {v : Fin 2 → ℂ}
    (hv : v ≠ 0) (heig : (jordanEP lam0 0).mulVec v = lam • v) :
    lam = lam0 ∧ v 1 = 0 := by
  have hsq : (lam - lam0) ^ 2 = 0 := jordanEP_eigenvalue_sq hv heig
  have hlam : lam = lam0 := sub_eq_zero.mp (sq_eq_zero_iff.mp hsq)
  have h0 : lam0 * v 0 + v 1 = lam * v 0 := by
    have := congrFun heig 0
    simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two] at this
    exact this
  exact ⟨hlam, by rw [hlam] at h0; linear_combination h0⟩

/-- Explicit positive-branch eigenvector `![1, √ε]` for `λ₊ = λ₀ + √ε` when `ε ≥ 0`. -/
theorem jordanEP_eigvec_plus (lam0 : ℂ) {eps : ℝ} (heps : 0 ≤ eps) :
    (jordanEP lam0 (eps : ℂ)).mulVec ![1, (Real.sqrt eps : ℂ)] =
    (lam0 + (Real.sqrt eps : ℂ)) • ![1, (Real.sqrt eps : ℂ)] := by
  have hsq : (Real.sqrt eps : ℂ) * (Real.sqrt eps : ℂ) = (eps : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt heps
  ext i
  fin_cases i
  · simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  · simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    linear_combination -hsq

/-- Explicit negative-branch eigenvector `![1, -√ε]` for `λ₋ = λ₀ - √ε` when `ε ≥ 0`. -/
theorem jordanEP_eigvec_minus (lam0 : ℂ) {eps : ℝ} (heps : 0 ≤ eps) :
    (jordanEP lam0 (eps : ℂ)).mulVec ![1, -(Real.sqrt eps : ℂ)] =
    (lam0 - (Real.sqrt eps : ℂ)) • ![1, -(Real.sqrt eps : ℂ)] := by
  have hsq : (Real.sqrt eps : ℂ) * (Real.sqrt eps : ℂ) = (eps : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt heps
  ext i
  fin_cases i
  · simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    ring
  · simp [jordanEP, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    linear_combination -hsq

/-- Exact square-root eigenvalue splitting `‖λ₊ - λ₋‖ = 2 √ε` for `ε ≥ 0`. -/
theorem jordanEP_sqrt_splitting (lam0 : ℂ) {eps : ℝ} (_heps : 0 ≤ eps) :
    ‖(lam0 + (Real.sqrt eps : ℂ)) - (lam0 - (Real.sqrt eps : ℂ))‖ = 2 * Real.sqrt eps := by
  have hsub : (lam0 + (Real.sqrt eps : ℂ)) - (lam0 - (Real.sqrt eps : ℂ)) =
      ((2 * Real.sqrt eps : ℝ) : ℂ) := by push_cast; ring
  rw [hsub, Complex.norm_real, Real.norm_of_nonneg (by positivity)]

/-- Diagonal Hermitian control eigenvalues `λ₀ + ε` and `λ₀ - ε`. -/
theorem hermDiag_eigvec_plus (lam0 eps : ℂ) :
    (hermDiag lam0 eps).mulVec ![1, 0] = (lam0 + eps) • ![1, 0] := by
  ext i; fin_cases i <;> simp [hermDiag, Matrix.mulVec, dotProduct, Fin.sum_univ_two]

theorem hermDiag_eigvec_minus (lam0 eps : ℂ) :
    (hermDiag lam0 eps).mulVec ![0, 1] = (lam0 - eps) • ![0, 1] := by
  ext i; fin_cases i <;> simp [hermDiag, Matrix.mulVec, dotProduct, Fin.sum_univ_two]

/-- Linear eigenvalue splitting `‖(λ₀ + ε) - (λ₀ - ε)‖ = 2 ε` for the Hermitian control. -/
theorem hermDiag_linear_splitting (lam0 : ℂ) {eps : ℝ} (heps : 0 ≤ eps) :
    ‖(lam0 + (eps : ℂ)) - (lam0 - (eps : ℂ))‖ = 2 * eps := by
  have hsub : (lam0 + (eps : ℂ)) - (lam0 - (eps : ℂ)) = ((2 * eps : ℝ) : ℂ) := by
    push_cast; ring
  rw [hsub, Complex.norm_real, Real.norm_of_nonneg (by positivity)]

/-- **Exceptional-Point Sensor Enhancement Theorem:**
For every small perturbation `0 < ε < 1`, the EP Jordan-block splitting `2 √ε`
strictly exceeds the Hermitian linear splitting `2 ε`. -/
theorem ep_splitting_gt_hermitian {eps : ℝ} (hpos : 0 < eps) (hlt : eps < 1) :
    2 * eps < 2 * Real.sqrt eps := by
  have hsq : eps ^ 2 < Real.sqrt eps ^ 2 := by
    rw [Real.sq_sqrt (le_of_lt hpos)]
    nlinarith
  have hlt_sqrt : eps < Real.sqrt eps := by
    nlinarith [Real.sqrt_nonneg eps]
  linarith

end ExceptionalPointJordanBlock
