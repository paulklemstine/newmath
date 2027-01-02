import Mathlib

/-!
# Round 42 Module #60 (60th-Module Diamond Milestone!): Simplicial Hodge Complex & Homological CSS

Formally certifies the algebraic and homological foundations of 2D simplicial
Ramanujan complexes (Higher-Dimensional Expanders) and homological qLDPC codes:

1. **Discrete 1-Form Hodge Laplacian (`hodgeLaplacian1`):**
   For real boundary matrices `∂₁ : M_{V × E}(ℝ)` and `∂₂ : M_{E × F}(ℝ)` with
   `∂₁ ∂₂ = 0`, we define `Δ₁ = ∂₁ᵀ ∂₁ + ∂₂ ∂₂ᵀ` and prove:
   * Symmetry: `Δ₁ᵀ = Δ₁` (`hodgeLaplacian1_symm`);
   * Exact quadratic-form decomposition:
     `⟨x, Δ₁ x⟩ = ‖∂₁ x‖² + ‖∂₂ᵀ x‖² ≥ 0` (`hodgeLaplacian1_quadForm`, `hodgeLaplacian1_quadForm_nonneg`);
   * **Discrete Hodge Kernel Theorem (`hodge_kernel_iff`):**
     `Δ₁ x = 0 ↔ ∂₁ x = 0 ∧ ∂₂ᵀ x = 0`;
   * **Hodge Orthogonality (`down_up_orthogonal`):**
     `∂₁ ∂₂ = 0 → (∂₁ᵀ ∂₁) (∂₂ ∂₂ᵀ) = 0`.
2. **Homological CSS Orthogonality over `𝔽₂` (`homological_css_orthogonality`):**
   For `∂₁ : M_{V × E}(ZMod 2)` and `∂₂ : M_{E × F}(ZMod 2)` with `∂₁ ∂₂ = 0`,
   setting `H_X = ∂₁` and `H_Z = ∂₂ᵀ` satisfies `H_X H_Zᵀ = 0` in `M_{V × F}(ZMod 2)`.
-/

namespace BerggrenZeta.SimplicialHodgeComplex

open Matrix

section RealHodge

variable {V E F : Type*} [Fintype V] [Fintype E] [Fintype F]
variable [DecidableEq V] [DecidableEq E] [DecidableEq F]

/-- The discrete 1-form Hodge Laplacian `Δ₁ = ∂₁ᵀ ∂₁ + ∂₂ ∂₂ᵀ`. -/
def hodgeLaplacian1 (d1 : Matrix V E ℝ) (d2 : Matrix E F ℝ) : Matrix E E ℝ :=
  d1ᵀ * d1 + d2 * d2ᵀ

/-- Symmetry of the 1-form Hodge Laplacian: `Δ₁ᵀ = Δ₁`. -/
theorem hodgeLaplacian1_symm (d1 : Matrix V E ℝ) (d2 : Matrix E F ℝ) :
    (hodgeLaplacian1 d1 d2)ᵀ = hodgeLaplacian1 d1 d2 := by
  unfold hodgeLaplacian1
  simp [Matrix.transpose_add, Matrix.transpose_mul]

/-- Helper: `dotProduct x (Aᵀ *ᵥ y) = dotProduct (A *ᵥ x) y`. -/
private lemma dotProduct_transpose_mulVec {m n : Type*} [Fintype m] [Fintype n]
    (A : Matrix m n ℝ) (x : n → ℝ) (y : m → ℝ) :
    dotProduct x (Aᵀ *ᵥ y) = dotProduct (A *ᵥ x) y := by
  simp only [dotProduct, Matrix.mulVec, Matrix.transpose_apply, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- Quadratic form of the 1-form Hodge Laplacian:
`⟨x, Δ₁ x⟩ = ⟨∂₁ x, ∂₁ x⟩ + ⟨∂₂ᵀ x, ∂₂ᵀ x⟩`. -/
theorem hodgeLaplacian1_quadForm (d1 : Matrix V E ℝ) (d2 : Matrix E F ℝ) (x : E → ℝ) :
    dotProduct x (hodgeLaplacian1 d1 d2 *ᵥ x) =
    dotProduct (d1 *ᵥ x) (d1 *ᵥ x) + dotProduct (d2ᵀ *ᵥ x) (d2ᵀ *ᵥ x) := by
  unfold hodgeLaplacian1
  rw [Matrix.add_mulVec, dotProduct_add, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
  rw [dotProduct_transpose_mulVec d1 x (d1 *ᵥ x)]
  have h2 : dotProduct x (d2 *ᵥ (d2ᵀ *ᵥ x)) = dotProduct (d2ᵀ *ᵥ x) (d2ᵀ *ᵥ x) := by
    simpa [Matrix.transpose_transpose] using dotProduct_transpose_mulVec d2ᵀ x (d2ᵀ *ᵥ x)
  rw [h2]

/-- Self-dot-product on `ℝ^n` is nonnegative. -/
lemma dotProduct_self_nonneg {n : Type*} [Fintype n] (v : n → ℝ) :
    0 ≤ dotProduct v v := by
  unfold dotProduct
  exact Finset.sum_nonneg (fun i _ => mul_self_nonneg (v i))

/-- Self-dot-product vanishes iff the vector is identically zero. -/
lemma dotProduct_self_eq_zero_iff {n : Type*} [Fintype n] (v : n → ℝ) :
    dotProduct v v = 0 ↔ v = 0 := by
  constructor
  · intro h
    unfold dotProduct at h
    have hall := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => mul_self_nonneg (v i))).mp h
    ext i
    have hi := hall i (Finset.mem_univ i)
    exact mul_self_eq_zero.mp hi
  · intro h
    simp [h]

/-- Non-negativity of the Hodge Laplacian quadratic form: `⟨x, Δ₁ x⟩ ≥ 0`. -/
theorem hodgeLaplacian1_quadForm_nonneg (d1 : Matrix V E ℝ) (d2 : Matrix E F ℝ) (x : E → ℝ) :
    0 ≤ dotProduct x (hodgeLaplacian1 d1 d2 *ᵥ x) := by
  rw [hodgeLaplacian1_quadForm]
  exact add_nonneg (dotProduct_self_nonneg _) (dotProduct_self_nonneg _)

/-- **Discrete Hodge Kernel Theorem:**
A 1-cochain `x` is harmonic (`Δ₁ x = 0`) if and only if it is both closed (`∂₂ᵀ x = 0`)
and coclosed (`∂₁ x = 0`). -/
theorem hodge_kernel_iff (d1 : Matrix V E ℝ) (d2 : Matrix E F ℝ) (x : E → ℝ) :
    hodgeLaplacian1 d1 d2 *ᵥ x = 0 ↔ d1 *ᵥ x = 0 ∧ d2ᵀ *ᵥ x = 0 := by
  constructor
  · intro h
    have hq : dotProduct (d1 *ᵥ x) (d1 *ᵥ x) + dotProduct (d2ᵀ *ᵥ x) (d2ᵀ *ᵥ x) = 0 := by
      rw [← hodgeLaplacian1_quadForm, h, dotProduct_zero]
    have h1nn := dotProduct_self_nonneg (d1 *ᵥ x)
    have h2nn := dotProduct_self_nonneg (d2ᵀ *ᵥ x)
    have h1z : dotProduct (d1 *ᵥ x) (d1 *ᵥ x) = 0 := by linarith
    have h2z : dotProduct (d2ᵀ *ᵥ x) (d2ᵀ *ᵥ x) = 0 := by linarith
    exact ⟨(dotProduct_self_eq_zero_iff _).mp h1z, (dotProduct_self_eq_zero_iff _).mp h2z⟩
  · rintro ⟨h1, h2⟩
    unfold hodgeLaplacian1
    rw [Matrix.add_mulVec, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, h1, h2]
    simp

/-- **Hodge Decomposition Orthogonality:**
Whenever `∂₁ ∂₂ = 0`, the down-Laplacian `∂₁ᵀ ∂₁` and up-Laplacian `∂₂ ∂₂ᵀ` annihilate each other. -/
theorem down_up_orthogonal (d1 : Matrix V E ℝ) (d2 : Matrix E F ℝ)
    (hchain : d1 * d2 = 0) :
    (d1ᵀ * d1) * (d2 * d2ᵀ) = 0 := by
  calc
    (d1ᵀ * d1) * (d2 * d2ᵀ) = d1ᵀ * (d1 * d2) * d2ᵀ := by simp only [Matrix.mul_assoc]
    _ = d1ᵀ * (0 : Matrix V F ℝ) * d2ᵀ := by rw [hchain]
    _ = 0 := by simp

end RealHodge

section HomologicalCSS

variable {V E F : Type*} [Fintype E]

/-- **Homological CSS Orthogonality over `𝔽₂`:**
If `∂₁ ∂₂ = 0` in `M_{V × F}(ZMod 2)`, then the parity-check matrices
`H_X = ∂₁` and `H_Z = ∂₂ᵀ` define a valid CSS quantum code (`H_X H_Zᵀ = 0`). -/
theorem homological_css_orthogonality (d1 : Matrix V E (ZMod 2)) (d2 : Matrix E F (ZMod 2))
    (hchain : d1 * d2 = 0) :
    d1 * (d2ᵀ)ᵀ = 0 := by
  simpa [Matrix.transpose_transpose] using hchain

end HomologicalCSS

end BerggrenZeta.SimplicialHodgeComplex
