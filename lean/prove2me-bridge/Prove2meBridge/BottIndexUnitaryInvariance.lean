import Mathlib

/-!
# Algebraic Unitary Invariance of the Real-Space Bott Commutator

In real-space topological band theory (Round 35–36 Track 5: 2D Hofstadter–Chern
lattices in Berggren cavities), the Bott index is extracted from the projected
position-operator commutator

```
C(U_X, U_Y) = U_X U_Y U_X† U_Y†
```

via `B = (1 / 2π) Im(tr(log C(U_X, U_Y)))`.

This module certifies the exact finite-dimensional matrix-algebra foundation of
Bott-index gauge/basis invariance over `ℂ`:
1. `bottCommutator_conj_unitary`: for any unitary matrix `W` (`W * Wᴴ = 1`, `Wᴴ * W = 1`),
   `C(W U_X Wᴴ, W U_Y Wᴴ) = W C(U_X, U_Y) Wᴴ`.
2. `bottCommutator_trace_conj_unitary`: `tr(C(W U_X Wᴴ, W U_Y Wᴴ)) = tr(C(U_X, U_Y))`.
3. `bottCommutator_pow_conj_unitary`: `(C(W U_X Wᴴ, W U_Y Wᴴ))^k = W (C(U_X, U_Y))^k Wᴴ`
   and trace invariance for every power `k` (hence for every polynomial/analytic
   functional calculus approximation of `log`).
4. `bottCommutator_eq_one_of_commute`: if `U_X` and `U_Y` are unitary and commute
   (`U_X * U_Y = U_Y * U_X`), then `C(U_X, U_Y) = 1` (trivial Bott index `B = 0`).
5. `bottCommutator_isUnitary`: if `U_X` and `U_Y` are unitary, then `C(U_X, U_Y)`
   is unitary (`C * Cᴴ = 1` and `Cᴴ * C = 1`), and `det(C(U_X, U_Y)) = 1`.
-/

namespace BottIndexUnitaryInvariance

open Matrix

/-- The real-space Bott commutator `C(U_X, U_Y) = U_X U_Y U_Xᴴ U_Yᴴ`. -/
def bottCommutator {n : Type*} [Fintype n] [DecidableEq n]
    (UX UY : Matrix n n ℂ) : Matrix n n ℂ :=
  UX * UY * UXᴴ * UYᴴ

/-- Predicate that a complex square matrix is unitary. -/
def IsUnitary {n : Type*} [Fintype n] [DecidableEq n] (W : Matrix n n ℂ) : Prop :=
  W * Wᴴ = 1 ∧ Wᴴ * W = 1

/-- **Unitary conjugation equivariance of the Bott commutator:**
`C(W U_X Wᴴ, W U_Y Wᴴ) = W C(U_X, U_Y) Wᴴ`. -/
theorem bottCommutator_conj_unitary {n : Type*} [Fintype n] [DecidableEq n]
    (W UX UY : Matrix n n ℂ) (hW : IsUnitary W) :
    bottCommutator (W * UX * Wᴴ) (W * UY * Wᴴ) = W * bottCommutator UX UY * Wᴴ := by
  unfold bottCommutator
  have h1 : (W * UX * Wᴴ)ᴴ = W * UXᴴ * Wᴴ := by
    simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  have h2 : (W * UY * Wᴴ)ᴴ = W * UYᴴ * Wᴴ := by
    simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  rw [h1, h2]
  have hWW : Wᴴ * W = 1 := hW.2
  calc
    W * UX * Wᴴ * (W * UY * Wᴴ) * (W * UXᴴ * Wᴴ) * (W * UYᴴ * Wᴴ)
      = W * UX * (Wᴴ * W) * UY * (Wᴴ * W) * UXᴴ * (Wᴴ * W) * UYᴴ * Wᴴ := by
          simp only [Matrix.mul_assoc]
    _ = W * UX * 1 * UY * 1 * UXᴴ * 1 * UYᴴ * Wᴴ := by
          rw [hWW]
    _ = W * (UX * UY * UXᴴ * UYᴴ) * Wᴴ := by
          simp only [Matrix.mul_one, Matrix.mul_assoc]

/-- **Trace invariance of the Bott commutator under unitary conjugation.** -/
theorem bottCommutator_trace_conj_unitary {n : Type*} [Fintype n] [DecidableEq n]
    (W UX UY : Matrix n n ℂ) (hW : IsUnitary W) :
    Matrix.trace (bottCommutator (W * UX * Wᴴ) (W * UY * Wᴴ)) =
      Matrix.trace (bottCommutator UX UY) := by
  rw [bottCommutator_conj_unitary W UX UY hW]
  rw [Matrix.trace_mul_cycle, hW.2, Matrix.one_mul]

/-- **Power conjugation equivariance:** `(W C Wᴴ)^k = W C^k Wᴴ`. -/
theorem conj_unitary_pow {n : Type*} [Fintype n] [DecidableEq n]
    (W C : Matrix n n ℂ) (hW : IsUnitary W) :
    ∀ k : ℕ, (W * C * Wᴴ) ^ k = W * C ^ k * Wᴴ
  | 0 => by
      simp [pow_zero, hW.1]
  | k + 1 => by
      rw [pow_succ, pow_succ, conj_unitary_pow W C hW k]
      calc
        W * C ^ k * Wᴴ * (W * C * Wᴴ)
          = W * C ^ k * (Wᴴ * W) * C * Wᴴ := by simp only [Matrix.mul_assoc]
        _ = W * (C ^ k * C) * Wᴴ := by rw [hW.2]; simp only [Matrix.mul_one, Matrix.mul_assoc]

/-- **Trace invariance of all powers of the Bott commutator** (covering every
polynomial functional-calculus approximation of `log C`). -/
theorem bottCommutator_pow_trace_conj_unitary {n : Type*} [Fintype n] [DecidableEq n]
    (W UX UY : Matrix n n ℂ) (hW : IsUnitary W) (k : ℕ) :
    Matrix.trace ((bottCommutator (W * UX * Wᴴ) (W * UY * Wᴴ)) ^ k) =
      Matrix.trace ((bottCommutator UX UY) ^ k) := by
  rw [bottCommutator_conj_unitary W UX UY hW, conj_unitary_pow W _ hW k]
  rw [Matrix.trace_mul_cycle, hW.2, Matrix.one_mul]

/-- **Commuting unitaries give the trivial Bott commutator `C(U_X, U_Y) = 1`**
(corresponding to Bott index `B = 0`). -/
theorem bottCommutator_eq_one_of_commute {n : Type*} [Fintype n] [DecidableEq n]
    (UX UY : Matrix n n ℂ) (hX : IsUnitary UX) (hY : IsUnitary UY)
    (hcomm : UX * UY = UY * UX) :
    bottCommutator UX UY = 1 := by
  unfold bottCommutator
  calc
    UX * UY * UXᴴ * UYᴴ
      = UY * UX * UXᴴ * UYᴴ := by rw [hcomm]
    _ = UY * (UX * UXᴴ) * UYᴴ := by simp only [Matrix.mul_assoc]
    _ = UY * 1 * UYᴴ := by rw [hX.1]
    _ = UY * UYᴴ := by rw [Matrix.mul_one]
    _ = 1 := hY.1

/-- **Unitarity of the Bott commutator:** if `U_X` and `U_Y` are unitary, then
`C(U_X, U_Y)` is unitary. -/
theorem bottCommutator_isUnitary {n : Type*} [Fintype n] [DecidableEq n]
    (UX UY : Matrix n n ℂ) (hX : IsUnitary UX) (hY : IsUnitary UY) :
    IsUnitary (bottCommutator UX UY) := by
  unfold IsUnitary bottCommutator
  have hdag : (UX * UY * UXᴴ * UYᴴ)ᴴ = UY * UX * UYᴴ * UXᴴ := by
    simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  rw [hdag]
  constructor
  · calc
      UX * UY * UXᴴ * UYᴴ * (UY * UX * UYᴴ * UXᴴ)
        = UX * UY * UXᴴ * (UYᴴ * UY) * UX * UYᴴ * UXᴴ := by simp only [Matrix.mul_assoc]
      _ = UX * UY * (UXᴴ * UX) * UYᴴ * UXᴴ := by rw [hY.2]; simp only [Matrix.mul_one, Matrix.mul_assoc]
      _ = UX * (UY * UYᴴ) * UXᴴ := by rw [hX.2]; simp only [Matrix.mul_one, Matrix.mul_assoc]
      _ = UX * UXᴴ := by rw [hY.1, Matrix.mul_one]
      _ = 1 := hX.1
  · calc
      UY * UX * UYᴴ * UXᴴ * (UX * UY * UXᴴ * UYᴴ)
        = UY * UX * UYᴴ * (UXᴴ * UX) * UY * UXᴴ * UYᴴ := by simp only [Matrix.mul_assoc]
      _ = UY * UX * (UYᴴ * UY) * UXᴴ * UYᴴ := by rw [hX.2]; simp only [Matrix.mul_one, Matrix.mul_assoc]
      _ = UY * (UX * UXᴴ) * UYᴴ := by rw [hY.2]; simp only [Matrix.mul_one, Matrix.mul_assoc]
      _ = UY * UYᴴ := by rw [hX.1, Matrix.mul_one]
      _ = 1 := hY.1

/-- **Determinant unity of the Bott commutator** for unitary `U_X, U_Y`
(necessary condition for integer quantization of `(1/2π) Im(tr(log C))`). -/
theorem bottCommutator_det_eq_one {n : Type*} [Fintype n] [DecidableEq n]
    (UX UY : Matrix n n ℂ) (hX : IsUnitary UX) (hY : IsUnitary UY) :
    Matrix.det (bottCommutator UX UY) = 1 := by
  unfold bottCommutator
  have hdX : Matrix.det UX * Matrix.det UXᴴ = 1 := by
    rw [← Matrix.det_mul, hX.1, Matrix.det_one]
  have hdY : Matrix.det UY * Matrix.det UYᴴ = 1 := by
    rw [← Matrix.det_mul, hY.1, Matrix.det_one]
  simp only [Matrix.det_mul]
  calc
    Matrix.det UX * Matrix.det UY * Matrix.det UXᴴ * Matrix.det UYᴴ
      = (Matrix.det UX * Matrix.det UXᴴ) * (Matrix.det UY * Matrix.det UYᴴ) := by ring
    _ = 1 * 1 := by rw [hdX, hdY]
    _ = 1 := one_mul 1

end BottIndexUnitaryInvariance
