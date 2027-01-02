import Mathlib

/-!
# Round 43 Module #63: Lewis–Zagier Period Cocycle & `SL₂(ℤ)` Parity Involution

Formally certifies the algebraic structure of the `SL₂(ℤ)` generators and the
Lewis–Zagier 3-term period function equation underlying Round 42's 16-digit
Maass cusp eigenvalue recovery:

1. **`SL₂(ℤ)` Matrix Relations:**
   `S = [[0, -1], [1, 0]]`, `T = [[1, 1], [0, 1]]`, `U = S T = [[0, -1], [1, 1]]`
   satisfy `S² = -I`, `U³ = -I`, and `det S = det T = det U = 1`.
2. **Lewis–Zagier 3-Term Parity Involution:**
   For any `s : ℂ` and `ψ : ℝ → ℂ` satisfying the Lewis–Zagier 3-term equation
   `ψ(x) = ψ(x + 1) + (x + 1)^{-2s} ψ(x / (x + 1))` for all `x > 0`,
   the `S`-transformed partner `ψ̃(x) = x^{-2s} ψ(1 / x)` is an involution
   (`(ψ̃)̃ = ψ`), preserves the 3-term equation (`slashS_preserves_LZ`), and
   its even/odd projections `ψ_± = (ψ ± ψ̃) / 2` decouple into independent
   `±1`-eigenspaces of `S` satisfying the same 3-term equation.
-/

namespace BerggrenZeta.LewisZagierPeriodCocycle

open Matrix Complex

/-- Modular inversion matrix `S = [[0, -1], [1, 0]]`. -/
def Smat : Matrix (Fin 2) (Fin 2) ℤ := !![0, -1; 1, 0]

/-- Modular translation matrix `T = [[1, 1], [0, 1]]`. -/
def Tmat : Matrix (Fin 2) (Fin 2) ℤ := !![1, 1; 0, 1]

/-- Order-3 elliptic generator `U = S * T = [[0, -1], [1, 1]]`. -/
def Umat : Matrix (Fin 2) (Fin 2) ℤ := Smat * Tmat

theorem Smat_sq : Smat * Smat = -1 := by decide
theorem Umat_explicit : Umat = !![0, -1; 1, 1] := by decide
theorem Umat_cube : Umat * Umat * Umat = -1 := by decide
theorem Smat_det : Smat.det = 1 := by decide
theorem Tmat_det : Tmat.det = 1 := by decide
theorem Umat_det : Umat.det = 1 := by decide

/-- Analytic complex power `x^a = exp(a * log x)` for positive real `x > 0`. -/
noncomputable def rpowC (x : ℝ) (a : ℂ) : ℂ :=
  Complex.exp (a * (Real.log x : ℂ))

lemma rpowC_mul {x y : ℝ} (hx : 0 < x) (hy : 0 < y) (a : ℂ) :
    rpowC (x * y) a = rpowC x a * rpowC y a := by
  unfold rpowC
  rw [Real.log_mul (ne_of_gt hx) (ne_of_gt hy), Complex.ofReal_add, mul_add, Complex.exp_add]

lemma rpowC_div {x y : ℝ} (hx : 0 < x) (hy : 0 < y) (a : ℂ) :
    rpowC (x / y) a = rpowC x a * (rpowC y a)⁻¹ := by
  unfold rpowC
  rw [Real.log_div (ne_of_gt hx) (ne_of_gt hy), Complex.ofReal_sub, mul_sub,
    Complex.exp_sub, div_eq_mul_inv]

lemma rpowC_one_div {x : ℝ} (_hx : 0 < x) (a : ℂ) :
    rpowC (1 / x) a = (rpowC x a)⁻¹ := by
  unfold rpowC
  rw [one_div, Real.log_inv, Complex.ofReal_neg, mul_neg, Complex.exp_neg]

lemma rpowC_ne_zero (x : ℝ) (a : ℂ) : rpowC x a ≠ 0 := Complex.exp_ne_zero _

/-- The `S`-slash operator `(ψ |_s S)(x) = x^{-2s} ψ(1 / x)`. -/
noncomputable def slashS (s : ℂ) (ψ : ℝ → ℂ) (x : ℝ) : ℂ :=
  rpowC x (-2 * s) * ψ (1 / x)

/-- The Lewis–Zagier 3-term period equation on `(0, ∞)`. -/
def IsLZPeriod (s : ℂ) (ψ : ℝ → ℂ) : Prop :=
  ∀ x : ℝ, 0 < x → ψ x = ψ (x + 1) + rpowC (x + 1) (-2 * s) * ψ (x / (x + 1))

/-- `slashS` is an involution on `(0, ∞)`: `((ψ |_s S) |_s S)(x) = ψ(x)`. -/
theorem slashS_involutive (s : ℂ) (ψ : ℝ → ℂ) {x : ℝ} (hx : 0 < x) :
    slashS s (slashS s ψ) x = ψ x := by
  unfold slashS
  rw [one_div_one_div, rpowC_one_div hx, ← mul_assoc,
    mul_inv_cancel₀ (rpowC_ne_zero x (-2 * s)), one_mul]

/-- **Lewis–Zagier `S`-Invariance Theorem:**
If `ψ` satisfies the Lewis–Zagier 3-term period equation, then so does `ψ |_s S`. -/
theorem slashS_preserves_LZ {s : ℂ} {ψ : ℝ → ℂ} (hψ : IsLZPeriod s ψ) :
    IsLZPeriod s (slashS s ψ) := by
  intro x hx
  have hx1 : 0 < x + 1 := by linarith
  have hinv : 0 < 1 / x := one_div_pos.mpr hx
  have hinv1 : 0 < 1 / x + 1 := by linarith
  have hxne : x ≠ 0 := ne_of_gt hx
  have hx1ne : x + 1 ≠ 0 := ne_of_gt hx1
  have h1 : 1 / (x + 1) = (1 / x) / (1 / x + 1) := by field_simp [hxne, hx1ne]; ring
  have h2 : 1 / (x / (x + 1)) = 1 / x + 1 := by field_simp [hxne, hx1ne]; ring
  have h3 : x + 1 = x * (1 / x + 1) := by field_simp [hxne]; ring
  have hr1 : rpowC (x + 1) (-2 * s) = rpowC x (-2 * s) * rpowC (1 / x + 1) (-2 * s) := by
    rw [h3, rpowC_mul hx hinv1]
  have hr2 : rpowC (x + 1) (-2 * s) * rpowC (x / (x + 1)) (-2 * s) = rpowC x (-2 * s) := by
    rw [rpowC_div hx hx1, mul_comm (rpowC x (-2 * s)), ← mul_assoc,
      mul_inv_cancel₀ (rpowC_ne_zero (x + 1) (-2 * s)), one_mul]
  unfold slashS
  rw [h1, h2, ← mul_assoc, hr2, hr1]
  have hstep := hψ (1 / x) hinv
  rw [hstep]
  ring

/-- Even (`+1`) and odd (`-1`) `S`-parity projections of a period function. -/
noncomputable def lzEven (s : ℂ) (ψ : ℝ → ℂ) (x : ℝ) : ℂ :=
  (ψ x + slashS s ψ x) / 2

noncomputable def lzOdd (s : ℂ) (ψ : ℝ → ℂ) (x : ℝ) : ℂ :=
  (ψ x - slashS s ψ x) / 2

theorem lz_parity_decomp (s : ℂ) (ψ : ℝ → ℂ) (x : ℝ) :
    ψ x = lzEven s ψ x + lzOdd s ψ x := by
  unfold lzEven lzOdd; ring

theorem slashS_lzEven (s : ℂ) (ψ : ℝ → ℂ) {x : ℝ} (hx : 0 < x) :
    slashS s (lzEven s ψ) x = lzEven s ψ x := by
  have hinv := slashS_involutive s ψ hx
  unfold lzEven slashS at hinv ⊢
  rw [mul_div_assoc', mul_add, hinv]
  ring

theorem slashS_lzOdd (s : ℂ) (ψ : ℝ → ℂ) {x : ℝ} (hx : 0 < x) :
    slashS s (lzOdd s ψ) x = -lzOdd s ψ x := by
  have hinv := slashS_involutive s ψ hx
  unfold lzOdd slashS at hinv ⊢
  rw [mul_div_assoc', mul_sub, hinv]
  ring

/-- Linear combinations of Lewis–Zagier period functions remain Lewis–Zagier period functions. -/
theorem lzEven_isLZPeriod {s : ℂ} {ψ : ℝ → ℂ} (hψ : IsLZPeriod s ψ) :
    IsLZPeriod s (lzEven s ψ) := by
  have hS := slashS_preserves_LZ hψ
  intro x hx
  unfold lzEven
  rw [hψ x hx, hS x hx]
  ring

theorem lzOdd_isLZPeriod {s : ℂ} {ψ : ℝ → ℂ} (hψ : IsLZPeriod s ψ) :
    IsLZPeriod s (lzOdd s ψ) := by
  have hS := slashS_preserves_LZ hψ
  intro x hx
  unfold lzOdd
  rw [hψ x hx, hS x hx]
  ring

end BerggrenZeta.LewisZagierPeriodCocycle
