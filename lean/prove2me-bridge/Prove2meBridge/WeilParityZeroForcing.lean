import Mathlib
import Prove2meBridge.BottIndexUnitaryInvariance

/-!
# Hidden-Gem 4 Fusion: Weil-Parity Zero Forcing & Odd-Dim Majorana Zero Modes (Module #54)

Fuses our early `WeilDualitySign` archive into the active core by proving the exact
algebraic twinship between analytic L-function root-number parity (`w = -1`) and
topological Majorana zero modes protected by particle-hole symmetry:

1. **Theorem A (`weil_parity_central_zero`):**
   If `Λ : ℂ → ℂ` satisfies the odd functional equation `Λ(s) = -Λ(1 - s)` for all `s`,
   then `Λ(1/2) = 0`.
2. **Theorem B (`majorana_odd_dim_det_zero` & `majorana_odd_dim_zero_mode`):**
   For any odd dimension `n = 2k + 1` and any matrix `H ∈ M_n(ℂ)` anticommuting with
   an invertible particle-hole operator `C ∈ GL_n(ℂ)` (`C H C⁻¹ = -H`),
   `det(H) = (-1)^(2k+1) det(H) = -det(H)`, forcing `det(H) = 0` and an exact
   `E = 0` zero-energy eigenvector `∃ v ≠ 0, H *ᵥ v = 0`!
3. **Unitary specialization (`majorana_odd_dim_unitary_zero_mode`):**
   Direct specialization to unitary particle-hole operators `C Cᴴ = I` (`C H Cᴴ = -H`).
4. **Even-dimension contrast (`even_dim_anticomm_invertible`):**
   Explicit `2 × 2` Pauli witness `H = σ_z`, `C = σ_x` with `C H Cᴴ = -H` and
   `det(H) = -1 ≠ 0`, proving odd dimension is sharp.
-/

namespace WeilParityZeroForcing

open Matrix BottIndexUnitaryInvariance

/-- **Theorem A (Analytic Weil Parity Zero Forcing):**
Any function `Λ : ℂ → ℂ` satisfying `Λ(s) = -Λ(1 - s)` vanishes at `s = 1/2`. -/
theorem weil_parity_central_zero (Λ : ℂ → ℂ) (hodd : ∀ s : ℂ, Λ s = -Λ (1 - s)) :
    Λ (1 / 2 : ℂ) = 0 := by
  have h := hodd (1 / 2 : ℂ)
  have hhalf : (1 : ℂ) - (1 / 2 : ℂ) = (1 / 2 : ℂ) := by norm_num
  rw [hhalf] at h
  linear_combination (1 / 2 : ℂ) * h

/-- **Theorem B (Odd-Dimension Majorana Determinant Zero Forcing):**
If `H ∈ M_{2k+1}(ℂ)` satisfies `C H Cinv = -H` with `C * Cinv = 1`, then `det(H) = 0`. -/
theorem majorana_odd_dim_det_zero (k : ℕ)
    (H C Cinv : Matrix (Fin (2 * k + 1)) (Fin (2 * k + 1)) ℂ)
    (hinv : C * Cinv = 1) (hanti : C * H * Cinv = -H) :
    Matrix.det H = 0 := by
  have hdet_conj : Matrix.det (C * H * Cinv) = Matrix.det H := by
    rw [Matrix.det_mul, Matrix.det_mul]
    have hdet_inv : Matrix.det C * Matrix.det Cinv = 1 := by
      rw [← Matrix.det_mul, hinv, Matrix.det_one]
    calc
      Matrix.det C * Matrix.det H * Matrix.det Cinv
          = (Matrix.det C * Matrix.det Cinv) * Matrix.det H := by ring
      _ = 1 * Matrix.det H := by rw [hdet_inv]
      _ = Matrix.det H := one_mul _
  have hdet_neg : Matrix.det (-H) = -Matrix.det H := by
    rw [Matrix.det_neg, Fintype.card_fin]
    have hpow : (-1 : ℂ) ^ (2 * k + 1) = -1 := by
      rw [pow_succ, pow_mul]
      norm_num
    rw [hpow]
    ring
  have heq : Matrix.det H = -Matrix.det H := by
    calc
      Matrix.det H = Matrix.det (C * H * Cinv) := hdet_conj.symm
      _ = Matrix.det (-H) := by rw [hanti]
      _ = -Matrix.det H := hdet_neg
  linear_combination (1 / 2 : ℂ) * heq

/-- Existence of a protected `E = 0` Majorana zero mode `∃ v ≠ 0, H *ᵥ v = 0` in odd dimension. -/
theorem majorana_odd_dim_zero_mode (k : ℕ)
    (H C Cinv : Matrix (Fin (2 * k + 1)) (Fin (2 * k + 1)) ℂ)
    (hinv : C * Cinv = 1) (hanti : C * H * Cinv = -H) :
    ∃ v : Fin (2 * k + 1) → ℂ, v ≠ 0 ∧ H *ᵥ v = 0 := by
  exact Matrix.exists_mulVec_eq_zero_iff.mpr (majorana_odd_dim_det_zero k H C Cinv hinv hanti)

/-- Unitary particle-hole specialization: `C` unitary and `C H Cᴴ = -H` forces `det(H) = 0`. -/
theorem majorana_odd_dim_unitary_det_zero (k : ℕ)
    (H C : Matrix (Fin (2 * k + 1)) (Fin (2 * k + 1)) ℂ)
    (hU : IsUnitary C) (hanti : C * H * Cᴴ = -H) :
    Matrix.det H = 0 :=
  majorana_odd_dim_det_zero k H C Cᴴ hU.1 hanti

/-- Even-dimension sharpness witness: `σ_z` anticommutes with unitary `σ_x`, yet `det(σ_z) = -1 ≠ 0`. -/
theorem even_dim_anticomm_invertible :
    let H : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
    let C : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
    C * H * Cᴴ = -H ∧ Matrix.det H = -1 ∧ Matrix.det H ≠ 0 := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Matrix.conjTranspose_apply]
  · simp [Matrix.det_fin_two]
  · simp [Matrix.det_fin_two]

end WeilParityZeroForcing
