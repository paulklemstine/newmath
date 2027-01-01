import Mathlib
import Prove2meBridge.BottIndexUnitaryInvariance

/-!
# Unitary Floquet Spectrum Lies on the Unit Circle (`|λ| = 1`)

In periodic Floquet quantum dynamics (Round 36–37 Track 5), a one-period
Floquet propagator `U_F ∈ M_n(ℂ)` is unitary (`U_Fᴴ * U_F = 1`), and its
eigenvalues `λ = exp(-i ε T)` determine the Floquet quasi-energies `ε`.

This module formally certifies over `ℂ`:
1. `inner_mulVec_unitary`: `star (U *ᵥ v) ⬝ᵥ (U *ᵥ v) = star v ⬝ᵥ v` for any
   unitary matrix `U` (`Uᴴ * U = 1`).
2. `star_dotProduct_self_ne_zero`: `star v ⬝ᵥ v ≠ 0` whenever `v ≠ 0`.
3. `unitary_eigenvalue_normSq_eq_one`: if `Uᴴ * U = 1`, `v ≠ 0`, and
   `U *ᵥ v = lam • v`, then `Complex.normSq lam = 1`.
4. `unitary_eigenvalue_norm_eq_one`: under the same hypotheses, `‖lam‖ = 1`
   (certifying that the corresponding Floquet quasi-energy `ε` is strictly real).
-/

namespace FloquetUnitarySpectrum

open Matrix
open scoped BigOperators

/-- Inner-product preservation by a left-unitary complex matrix `Uᴴ * U = 1`. -/
theorem inner_mulVec_unitary {n : Type*} [Fintype n] [DecidableEq n]
    (U : Matrix n n ℂ) (hU : Uᴴ * U = 1) (v : n → ℂ) :
    star (U *ᵥ v) ⬝ᵥ (U *ᵥ v) = star v ⬝ᵥ v := by
  calc
    star (U *ᵥ v) ⬝ᵥ (U *ᵥ v)
      = (star v ᵥ* Uᴴ) ⬝ᵥ (U *ᵥ v) := by rw [Matrix.star_mulVec]
    _ = star v ⬝ᵥ (Uᴴ *ᵥ (U *ᵥ v)) := by rw [← Matrix.dotProduct_mulVec]
    _ = star v ⬝ᵥ ((Uᴴ * U) *ᵥ v) := by rw [Matrix.mulVec_mulVec]
    _ = star v ⬝ᵥ (1 *ᵥ v) := by rw [hU]
    _ = star v ⬝ᵥ v := by rw [Matrix.one_mulVec]

/-- Real-part expansion `star v ⬝ᵥ v = ∑ i, (Complex.normSq (v i) : ℂ)`. -/
lemma star_dotProduct_self_eq_sum_normSq {n : Type*} [Fintype n] (v : n → ℂ) :
    star v ⬝ᵥ v = ∑ i : n, (Complex.normSq (v i) : ℂ) := by
  unfold dotProduct
  apply Finset.sum_congr rfl
  intro i _
  change star (v i) * v i = (Complex.normSq (v i) : ℂ)
  rw [mul_comm]
  exact Complex.mul_conj (v i)

/-- Nonzero vectors in `ℂⁿ` have strictly positive squared norm (`star v ⬝ᵥ v ≠ 0`). -/
theorem star_dotProduct_self_ne_zero {n : Type*} [Fintype n] {v : n → ℂ} (hv : v ≠ 0) :
    star v ⬝ᵥ v ≠ 0 := by
  intro h0
  have hre : (star v ⬝ᵥ v).re = 0 := by rw [h0]; simp
  rw [star_dotProduct_self_eq_sum_normSq] at hre
  simp only [Complex.re_sum, Complex.ofReal_re] at hre
  have hnonneg : ∀ i ∈ (Finset.univ : Finset n), 0 ≤ Complex.normSq (v i) :=
    fun i _ => Complex.normSq_nonneg (v i)
  have hall : ∀ i ∈ (Finset.univ : Finset n), Complex.normSq (v i) = 0 :=
    (Finset.sum_eq_zero_iff_of_nonneg hnonneg).mp hre
  apply hv
  ext i
  exact Complex.normSq_eq_zero.mp (hall i (Finset.mem_univ i))

/-- **Floquet unitary spectrum on the unit circle (`normSq` form):**
if `Uᴴ * U = 1`, `v ≠ 0`, and `U *ᵥ v = lam • v`, then `Complex.normSq lam = 1`. -/
theorem unitary_eigenvalue_normSq_eq_one {n : Type*} [Fintype n] [DecidableEq n]
    (U : Matrix n n ℂ) (hU : Uᴴ * U = 1) {v : n → ℂ} (hv : v ≠ 0)
    {lam : ℂ} (heig : U *ᵥ v = lam • v) :
    Complex.normSq lam = 1 := by
  have hpres := inner_mulVec_unitary U hU v
  rw [heig] at hpres
  have hscale : star (lam • v) ⬝ᵥ (lam • v) = (Complex.normSq lam : ℂ) * (star v ⬝ᵥ v) := by
    calc
      star (lam • v) ⬝ᵥ (lam • v)
        = (star lam • star v) ⬝ᵥ (lam • v) := by rw [star_smul]
      _ = star lam * (star v ⬝ᵥ (lam • v)) := by rw [smul_dotProduct, smul_eq_mul]
      _ = star lam * (lam * (star v ⬝ᵥ v)) := by rw [dotProduct_smul, smul_eq_mul]
      _ = (star lam * lam) * (star v ⬝ᵥ v) := by ring
      _ = (Complex.normSq lam : ℂ) * (star v ⬝ᵥ v) := by
            rw [show star lam * lam = (Complex.normSq lam : ℂ) by rw [mul_comm]; exact Complex.mul_conj lam]
  rw [hscale] at hpres
  have hne : star v ⬝ᵥ v ≠ 0 := star_dotProduct_self_ne_zero hv
  have hC : (Complex.normSq lam : ℂ) = (1 : ℂ) := by
    have hmul : (Complex.normSq lam : ℂ) * (star v ⬝ᵥ v) = 1 * (star v ⬝ᵥ v) := by
      simpa [one_mul] using hpres
    exact mul_right_cancel₀ hne hmul
  exact_mod_cast hC

/-- **Floquet unitary spectrum on the unit circle (`‖lam‖ = 1` form):**
every eigenvalue of a finite-dimensional unitary Floquet operator `U_F` has
modulus `1` (certifying strictly real Floquet quasi-energies). -/
theorem unitary_eigenvalue_norm_eq_one {n : Type*} [Fintype n] [DecidableEq n]
    (U : Matrix n n ℂ) (hU : Uᴴ * U = 1) {v : n → ℂ} (hv : v ≠ 0)
    {lam : ℂ} (heig : U *ᵥ v = lam • v) :
    ‖lam‖ = 1 := by
  have hns := unitary_eigenvalue_normSq_eq_one U hU hv heig
  have hsq : ‖lam‖ ^ 2 = 1 := by
    rw [Complex.sq_norm, hns]
  have hnn : 0 ≤ ‖lam‖ := norm_nonneg lam
  nlinarith

/-- Convenience wrapper for `BottIndexUnitaryInvariance.IsUnitary`. -/
theorem floquet_isUnitary_eigenvalue_norm_eq_one {n : Type*} [Fintype n] [DecidableEq n]
    (UF : Matrix n n ℂ) (hUF : BottIndexUnitaryInvariance.IsUnitary UF)
    {v : n → ℂ} (hv : v ≠ 0) {lam : ℂ} (heig : UF *ᵥ v = lam • v) :
    ‖lam‖ = 1 :=
  unitary_eigenvalue_norm_eq_one UF hUF.2 hv heig

end FloquetUnitarySpectrum
