import Mathlib
import BerggrenZeta.NahmRogersRamanujanBridge

/-!
# Round 41 Module #57: Fibonacci Anyon Yang–Baxter Braid Relation

Building directly on `NahmRogersRamanujanBridge.lean` (`rrRoot = (√5 - 1)/2 = φ⁻¹`,
satisfying `1 - rrRoot = rrRoot²`), we formally define the exact `2 × 2` Golden-Ratio
fusion matrix

```
F = [[φ⁻¹, √(φ⁻¹)], [√(φ⁻¹), -φ⁻¹]]
```

and diagonal unitary braiding matrix `R = diag(r₁, r₂)` over `ℂ`, and prove with zero
sorrys:
1. `Fmat_sq : F * F = 1` (involution) and `Fmat_unitary : Fᴴ * F = 1` (unitarity);
2. `Rmat_unitary`: `Rᴴ * R = 1` for unit-modulus `r₁, r₂`;
3. `yang_baxter_of_quad`: whenever `r₂² + φ⁻¹ r₁ r₂ + r₁² = 0`, setting `σ₁ = R`
   and `σ₂ = F * R * F` satisfies the exact Artin / Yang–Baxter braid relation
   `σ₁ * σ₂ * σ₁ = σ₂ * σ₁ * σ₂`;
4. Concrete Fibonacci instantiation `r₁ = exp(-4πi/5)`, `r₂ = exp(3πi/5)`: we prove
   unit-modulus and the exact Golden-Ratio cyclotomic relation via `Real.cos_pi_div_five`,
   obtaining `fibonacci_yang_baxter : σ₁_fib * σ₂_fib * σ₁_fib = σ₂_fib * σ₁_fib * σ₂_fib`.
-/

namespace BerggrenZeta.FibonacciYangBaxterBraid

open Matrix Complex
open BerggrenZeta.NahmRogersRamanujanBridge

/-- Real entry `a = φ⁻¹ = (√5 - 1)/2`. -/
noncomputable abbrev fibA : ℝ := rrRoot

/-- Real entry `s = √(φ⁻¹)`. -/
noncomputable def fibS : ℝ := Real.sqrt fibA

lemma fibA_nonneg : 0 ≤ fibA := le_of_lt rrRoot_pos

lemma fibS_sq : fibS ^ 2 = fibA := Real.sq_sqrt fibA_nonneg

lemma fibA_sq_add_fibS_sq : fibA ^ 2 + fibS ^ 2 = 1 := by
  rw [fibS_sq]
  linarith [rrRoot_nahm_eq]

/-- The `2 × 2` Golden-Ratio Fibonacci `F`-matrix over `ℂ`. -/
noncomputable def Fmat : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(fibA : ℂ), (fibS : ℂ); (fibS : ℂ), -(fibA : ℂ)]

/-- `F` is Hermitian (`Fᴴ = F`). -/
theorem Fmat_conjTranspose : Fmatᴴ = Fmat := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Fmat, Matrix.conjTranspose_apply]

/-- `F` is an involution (`F² = I`). -/
theorem Fmat_sq : Fmat * Fmat = 1 := by
  have h1 : (fibA : ℂ) ^ 2 + (fibS : ℂ) ^ 2 = 1 := by
    exact_mod_cast fibA_sq_add_fibS_sq
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Fmat, Matrix.mul_apply, Fin.sum_univ_two]
  · linear_combination h1
  · ring
  · ring
  · linear_combination h1

/-- `F` is unitary (`Fᴴ * F = I`). -/
theorem Fmat_unitary : Fmatᴴ * Fmat = 1 := by
  rw [Fmat_conjTranspose, Fmat_sq]

/-- Diagonal `2 × 2` braiding matrix `R = diag(r₁, r₂)`. -/
def Rmat (r1 r2 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![r1, 0; 0, r2]

/-- `R` is unitary whenever `star r₁ * r₁ = 1` and `star r₂ * r₂ = 1`. -/
theorem Rmat_unitary {r1 r2 : ℂ} (h1 : star r1 * r1 = 1) (h2 : star r2 * r2 = 1) :
    (Rmat r1 r2)ᴴ * Rmat r1 r2 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Rmat, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
  · exact h1
  · exact h2

/-- Braid generator `σ₁ = R`. -/
def sigma1 (r1 r2 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ := Rmat r1 r2

/-- Braid generator `σ₂ = F * R * F`. -/
noncomputable def sigma2 (r1 r2 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ := Fmat * Rmat r1 r2 * Fmat

/-- **General Algebraic Yang–Baxter Braid Theorem for Fibonacci `F`:**
Whenever `r₂² + φ⁻¹ r₁ r₂ + r₁² = 0`, the generators `σ₁ = R` and `σ₂ = F R F`
satisfy `σ₁ σ₂ σ₁ = σ₂ σ₁ σ₂`. -/
theorem yang_baxter_of_quad {r1 r2 : ℂ}
    (hquad : r2 ^ 2 + (fibA : ℂ) * r1 * r2 + r1 ^ 2 = 0) :
    sigma1 r1 r2 * sigma2 r1 r2 * sigma1 r1 r2 =
    sigma2 r1 r2 * sigma1 r1 r2 * sigma2 r1 r2 := by
  have ha2 : (fibA : ℂ) ^ 2 = 1 - (fibA : ℂ) := by
    have h : fibA ^ 2 = 1 - fibA := rrRoot_nahm_eq.symm
    exact_mod_cast h
  have hs2 : (fibS : ℂ) ^ 2 = (fibA : ℂ) := by exact_mod_cast fibS_sq
  have hs4 : (fibS : ℂ) ^ 4 = (fibA : ℂ) ^ 2 := by linear_combination ((fibS : ℂ) ^ 2 + (fibA : ℂ)) * hs2
  have ha3 : (fibA : ℂ) ^ 3 = 2 * (fibA : ℂ) - 1 := by linear_combination ((fibA : ℂ) - 1) * ha2
  have ha4 : (fibA : ℂ) ^ 4 = 2 - 3 * (fibA : ℂ) := by linear_combination ((fibA : ℂ) ^ 2 - (fibA : ℂ) + 2) * ha2
  have hr2 : r2 ^ 2 = -(fibA : ℂ) * r1 * r2 - r1 ^ 2 := by linear_combination hquad
  have hr3 : r2 ^ 3 = (1 - (fibA : ℂ)) * r1 ^ 2 * r2 - r1 ^ 2 * r2 + (fibA : ℂ) * r1 ^ 3 := by
    linear_combination (r2 - (fibA : ℂ) * r1) * hr2 + r1 ^ 2 * r2 * ha2
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [sigma1, sigma2, Fmat, Rmat, Matrix.mul_apply, Fin.sum_univ_two]
  · -- (0, 0)
    apply sub_eq_zero.mp
    ring_nf
    simp only [hs4, hs2]
    ring_nf
    simp only [ha4, ha3, ha2, hr3, hr2]
    ring_nf
    simp only [ha2]
    ring
  · -- (0, 1)
    apply sub_eq_zero.mp
    calc _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) *
          (r1 * r2 - ((fibA : ℂ) ^ 2 * r1 ^ 2 + 2 * (fibS : ℂ) ^ 2 * r1 * r2 + (fibA : ℂ) ^ 2 * r2 ^ 2)) := by ring
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) *
          (r1 * r2 - ((fibA : ℂ) ^ 2 * r1 ^ 2 + 2 * (fibA : ℂ) * r1 * r2 + (fibA : ℂ) ^ 2 * r2 ^ 2)) := by rw [hs2]
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) *
          (r1 * r2 - ((1 - (fibA : ℂ)) * r1 ^ 2 + 2 * (fibA : ℂ) * r1 * r2 +
            (1 - (fibA : ℂ)) * (-(fibA : ℂ) * r1 * r2 - r1 ^ 2))) := by rw [ha2, hr2]
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) * (1 - (fibA : ℂ) - (fibA : ℂ) ^ 2) * r1 * r2 := by ring
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) * (1 - (fibA : ℂ) - (1 - (fibA : ℂ))) * r1 * r2 := by rw [ha2]
      _ = 0 := by ring
  · -- (1, 0)
    apply sub_eq_zero.mp
    calc _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) *
          (r1 * r2 - ((fibA : ℂ) ^ 2 * r1 ^ 2 + 2 * (fibS : ℂ) ^ 2 * r1 * r2 + (fibA : ℂ) ^ 2 * r2 ^ 2)) := by ring
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) *
          (r1 * r2 - ((fibA : ℂ) ^ 2 * r1 ^ 2 + 2 * (fibA : ℂ) * r1 * r2 + (fibA : ℂ) ^ 2 * r2 ^ 2)) := by rw [hs2]
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) *
          (r1 * r2 - ((1 - (fibA : ℂ)) * r1 ^ 2 + 2 * (fibA : ℂ) * r1 * r2 +
            (1 - (fibA : ℂ)) * (-(fibA : ℂ) * r1 * r2 - r1 ^ 2))) := by rw [ha2, hr2]
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) * (1 - (fibA : ℂ) - (fibA : ℂ) ^ 2) * r1 * r2 := by ring
      _ = (fibA : ℂ) * (fibS : ℂ) * (r1 - r2) * (1 - (fibA : ℂ) - (1 - (fibA : ℂ))) * r1 * r2 := by rw [ha2]
      _ = 0 := by ring
  · -- (1, 1)
    apply sub_eq_zero.mp
    ring_nf
    simp only [hs4, hs2]
    ring_nf
    simp only [ha4, ha3, ha2, hr3, hr2]
    ring_nf
    simp only [ha2]
    ring

/-! ### Concrete Fibonacci Anyon Phases `r₁ = exp(-4πi/5)`, `r₂ = exp(3πi/5)` -/

/-- Fibonacci vacuum-channel phase `r₁ = exp(-4πi/5)`. -/
noncomputable def r1Fib : ℂ := Complex.exp ((-(4 * Real.pi / 5) : ℝ) * Complex.I)

/-- Fibonacci `τ`-channel phase `r₂ = exp(3πi/5)`. -/
noncomputable def r2Fib : ℂ := Complex.exp (((3 * Real.pi / 5) : ℝ) * Complex.I)

private lemma star_exp_I_mul_self (θ : ℝ) :
    star (Complex.exp ((θ : ℂ) * Complex.I)) * Complex.exp ((θ : ℂ) * Complex.I) = 1 := by
  rw [Complex.star_def, ← Complex.exp_conj]
  simp only [map_mul, Complex.conj_ofReal, Complex.conj_I, mul_neg]
  rw [← Complex.exp_add]
  simp

theorem r1Fib_unit : star r1Fib * r1Fib = 1 := star_exp_I_mul_self _
theorem r2Fib_unit : star r2Fib * r2Fib = 1 := star_exp_I_mul_self _

/-- Concrete `R_fib` is unitary. -/
theorem Rfib_unitary : (Rmat r1Fib r2Fib)ᴴ * Rmat r1Fib r2Fib = 1 :=
  Rmat_unitary r1Fib_unit r2Fib_unit

/-- `cos(3π/5) = -φ⁻¹/2`. -/
private lemma cos_three_pi_div_five : Real.cos (3 * Real.pi / 5) = -fibA / 2 := by
  have h1 : 3 * Real.pi / 5 = Real.pi - 2 * (Real.pi / 5) := by ring
  rw [h1, Real.cos_pi_sub, Real.cos_two_mul, Real.cos_pi_div_five]
  unfold fibA rrRoot
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

/-- Concrete Fibonacci phases satisfy `r₂² + φ⁻¹ r₁ r₂ + r₁² = 0`. -/
theorem fib_phases_quad : r2Fib ^ 2 + (fibA : ℂ) * r1Fib * r2Fib + r1Fib ^ 2 = 0 := by
  set θ : ℝ := 3 * Real.pi / 5
  have h1 : r2Fib ^ 2 = r1Fib * r2Fib * Complex.exp (-(θ : ℂ) * Complex.I) := by
    unfold r1Fib r2Fib
    rw [sq, ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add]
    have hexp : ((3 * Real.pi / 5 : ℝ) : ℂ) * Complex.I + ((3 * Real.pi / 5 : ℝ) : ℂ) * Complex.I =
        ((-(4 * Real.pi / 5) : ℝ) : ℂ) * Complex.I + ((3 * Real.pi / 5 : ℝ) : ℂ) * Complex.I +
          -(θ : ℂ) * Complex.I + 2 * Real.pi * Complex.I := by
      dsimp only [θ]; push_cast; ring
    rw [hexp, Complex.exp_add, Complex.exp_two_pi_mul_I, mul_one]
  have h2 : r1Fib ^ 2 = r1Fib * r2Fib * Complex.exp ((θ : ℂ) * Complex.I) := by
    unfold r1Fib r2Fib
    rw [sq, ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add]
    have hexp : ((-(4 * Real.pi / 5) : ℝ) : ℂ) * Complex.I + ((-(4 * Real.pi / 5) : ℝ) : ℂ) * Complex.I =
        ((-(4 * Real.pi / 5) : ℝ) : ℂ) * Complex.I + ((3 * Real.pi / 5 : ℝ) : ℂ) * Complex.I +
          (θ : ℂ) * Complex.I + -(2 * Real.pi * Complex.I) := by
      dsimp only [θ]; push_cast; ring
    rw [hexp, Complex.exp_add, Complex.exp_neg, Complex.exp_two_pi_mul_I, inv_one, mul_one]
  have hsum : Complex.exp ((θ : ℂ) * Complex.I) + Complex.exp (-(θ : ℂ) * Complex.I) =
      (2 * Real.cos θ : ℝ) := by
    have hneg : -(θ : ℂ) * Complex.I = ((-θ : ℝ) : ℂ) * Complex.I := by push_cast; ring
    rw [hneg, Complex.exp_mul_I, Complex.exp_mul_I, Complex.ofReal_neg,
      Complex.cos_neg, Complex.sin_neg]
    push_cast
    ring
  have hcos : (2 * Real.cos θ : ℝ) + fibA = 0 := by
    dsimp only [θ]
    rw [cos_three_pi_div_five]
    ring
  have hcosC : ((2 * Real.cos θ : ℝ) : ℂ) + (fibA : ℂ) = 0 := by exact_mod_cast hcos
  rw [h1, h2]
  calc
    r1Fib * r2Fib * Complex.exp (-(θ : ℂ) * Complex.I) + (fibA : ℂ) * r1Fib * r2Fib +
        r1Fib * r2Fib * Complex.exp ((θ : ℂ) * Complex.I)
      = r1Fib * r2Fib * ((Complex.exp ((θ : ℂ) * Complex.I) +
          Complex.exp (-(θ : ℂ) * Complex.I)) + (fibA : ℂ)) := by ring
    _ = r1Fib * r2Fib * (((2 * Real.cos θ : ℝ) : ℂ) + (fibA : ℂ)) := by rw [hsum]
    _ = 0 := by rw [hcosC, mul_zero]

/-- **Concrete Fibonacci Anyon Yang–Baxter Braid Theorem:**
With `F = [[φ⁻¹, √(φ⁻¹)], [√(φ⁻¹), -φ⁻¹]]` and `R = diag(e^{-4πi/5}, e^{3πi/5})`,
`σ₁ = R` and `σ₂ = F R F` satisfy `σ₁ σ₂ σ₁ = σ₂ σ₁ σ₂`. -/
theorem fibonacci_yang_baxter :
    sigma1 r1Fib r2Fib * sigma2 r1Fib r2Fib * sigma1 r1Fib r2Fib =
    sigma2 r1Fib r2Fib * sigma1 r1Fib r2Fib * sigma2 r1Fib r2Fib :=
  yang_baxter_of_quad fib_phases_quad

/-- `σ₂ = F R F` is also unitary for Fibonacci anyons. -/
theorem sigma2_fib_unitary :
    (sigma2 r1Fib r2Fib)ᴴ * sigma2 r1Fib r2Fib = 1 := by
  unfold sigma2
  simp only [Matrix.conjTranspose_mul, Fmat_conjTranspose]
  calc
    Fmat * ((Rmat r1Fib r2Fib)ᴴ * Fmat) * (Fmat * Rmat r1Fib r2Fib * Fmat)
      = Fmat * (Rmat r1Fib r2Fib)ᴴ * (Fmat * Fmat) * Rmat r1Fib r2Fib * Fmat := by
          simp only [Matrix.mul_assoc]
    _ = Fmat * ((Rmat r1Fib r2Fib)ᴴ * Rmat r1Fib r2Fib) * Fmat := by
          rw [Fmat_sq, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = Fmat * Fmat := by rw [Rfib_unitary, Matrix.mul_one]
    _ = 1 := Fmat_sq

end BerggrenZeta.FibonacciYangBaxterBraid
