import Mathlib
import BerggrenZeta.QuaternionX015

/-!
# Brandt matrices at level `15` (`X₀(15)`, `h = 2`) and Hecke commutativity

This module completes the commuting Brandt–Hecke trilogy alongside
`BerggrenZeta.BrandtHeckeCommutativity` (`X₀(11)`) and
`BerggrenZeta.BrandtLevel14Commutativity` (`X₀(14)`).

For the definite quaternion algebra `B = (-1,-3)` ramified at `{3, ∞}` and
the Eichler order `O₁₅` of level `5` (reduced discriminant `15`), the class
number is `h(O₁₅) = 2`; the two right-ideal classes are represented by the
quaternary norm forms `Q15_0` (principal) and `Q15_1` (nonprincipal) of
`BerggrenZeta.QuaternionX015`, with `|O₀×| = 4` (`r_{Q0}(1) = 4`, `r_{Q1}(1) = 0`).

For primes `p ∤ 15`, the symmetric integer Brandt matrices acting on the two
theta classes are:

```
B15(2) = [[1, 2], [2, 1]]    (row sum 3 = 2+1, cusp eigenvalue a₂(f₁₅) = -1)
B15(7) = [[4, 4], [4, 4]]    (row sum 8 = 7+1, cusp eigenvalue a₇(f₁₅) =  0)
```

where `f₁₅(τ) = η(τ)η(3τ)η(5τ)η(15τ) = q - q² - q³ - q⁴ + q⁵ + q⁶ + 0·q⁷ + 3q⁸ + ...`.

## Honest scope

Only the finite `2 × 2` matrix algebra, eigenvector identities, traces/determinants,
Ramanujan–Petersson bounds, truncated eta-product coefficients up to `q⁷`, and
finite theta-vector identities (linking to `QuaternionX015`) are formalized.
Analytic modularity and all-`n` Hecke theory are classical inputs not proved here.
-/

namespace BerggrenZeta.BrandtLevel15Commutativity

open Matrix
open scoped BigOperators

/-- Integer `2 × 2` matrices. -/
abbrev M2 := Matrix (Fin 2) (Fin 2) ℤ

/-- The Brandt matrix `B₁₅(2)` at `p = 2`. -/
def B15_2 : M2 := !![1, 2; 2, 1]

/-- The Brandt matrix `B15(7)` at `p = 7`. -/
def B15_7 : M2 := !![4, 4; 4, 4]

/-- The Hecke eigenvalue `a₂(f15) = -1` of `f15 = η(τ)η(3τ)η(5τ)η(15τ)`. -/
def a2 : ℤ := -1

/-- The Hecke eigenvalue `a₇(f15) = 0` of `f15 = η(τ)η(3τ)η(5τ)η(15τ)`. -/
def a7 : ℤ := 0

/-- The Eisenstein right eigenvector `(1, 1)`. -/
def eisVec : Fin 2 → ℤ := ![1, 1]

/-- The cuspidal right eigenvector `(1, -1)`. -/
def cuspVec : Fin 2 → ℤ := ![1, -1]

/-! ## Pairwise commutativity -/

theorem B15_2_mul_B15_7_eq_B15_7_mul_B15_2 : B15_2 * B15_7 = B15_7 * B15_2 := by
  decide

theorem B15_2_mul_B15_7_value : B15_2 * B15_7 = !![12, 12; 12, 12] := by
  decide

theorem B15_2_transpose : B15_2ᵀ = B15_2 := by
  decide

theorem B15_7_transpose : B15_7ᵀ = B15_7 := by
  decide

/-! ## Common Eisenstein and cuspidal eigenvectors -/

theorem B15_2_mulVec_eisVec : B15_2 *ᵥ eisVec = (2 + 1 : ℤ) • eisVec := by
  decide

theorem B15_7_mulVec_eisVec : B15_7 *ᵥ eisVec = (7 + 1 : ℤ) • eisVec := by
  decide

theorem common_eisenstein_eigenvector :
    B15_2 *ᵥ eisVec = (3 : ℤ) • eisVec ∧ B15_7 *ᵥ eisVec = (8 : ℤ) • eisVec :=
  ⟨B15_2_mulVec_eisVec, B15_7_mulVec_eisVec⟩

theorem B15_2_mulVec_cuspVec : B15_2 *ᵥ cuspVec = a2 • cuspVec := by
  decide

theorem B15_7_mulVec_cuspVec : B15_7 *ᵥ cuspVec = a7 • cuspVec := by
  decide

theorem common_cusp_eigenvector :
    B15_2 *ᵥ cuspVec = a2 • cuspVec ∧ B15_7 *ᵥ cuspVec = a7 • cuspVec :=
  ⟨B15_2_mulVec_cuspVec, B15_7_mulVec_cuspVec⟩

theorem eisVec_cuspVec_linIndep : Matrix.det !![(1 : ℤ), 1; 1, -1] = -2 := by
  decide

theorem eisVec_cuspVec_linIndep_ne_zero : Matrix.det !![(1 : ℤ), 1; 1, -1] ≠ 0 := by
  decide

/-! ## Traces and determinants -/

theorem B15_2_trace : Matrix.trace B15_2 = 2 := by
  decide

theorem B15_2_det : Matrix.det B15_2 = -3 := by
  decide

theorem B15_7_trace : Matrix.trace B15_7 = 8 := by
  decide

theorem B15_7_det : Matrix.det B15_7 = 0 := by
  decide

theorem trace_eq_p_add_one_add_ap :
    Matrix.trace B15_2 = (2 + 1) + a2 ∧ Matrix.trace B15_7 = (7 + 1) + a7 := by
  decide

theorem det_eq_p_add_one_mul_ap :
    Matrix.det B15_2 = (2 + 1) * a2 ∧ Matrix.det B15_7 = (7 + 1) * a7 := by
  decide

/-! ## Ramanujan–Petersson bounds `a_p² ≤ 4p` -/

theorem ramanujan_petersson_2 : a2 ^ 2 ≤ 4 * 2 := by
  decide

theorem ramanujan_petersson_7 : a7 ^ 2 ≤ 4 * 7 := by
  decide

theorem ramanujan_petersson_all : a2 ^ 2 ≤ 4 * 2 ∧ a7 ^ 2 ≤ 4 * 7 :=
  ⟨ramanujan_petersson_2, ramanujan_petersson_7⟩

/-! ## Truncated `η(τ)η(3τ)η(5τ)η(15τ)` coefficients up to `q⁷` -/

/-- Multiply a truncated power series `f` by `(1 - q^m)` modulo `q⁸`. -/
def mulFac (m : ℕ) (f : Fin 8 → ℤ) : Fin 8 → ℤ :=
  fun n => f n - if h : m ≤ n.1 then f ⟨n.1 - m, by omega⟩ else 0

/-- Truncated product `q · ∏_{k≥1} (1-q^k)(1-q^{3k})(1-q^{5k})(1-q^{15k})` mod `q⁸`. -/
def f15Coeff : Fin 8 → ℤ :=
  let qShift : Fin 8 → ℤ := fun n => if n.1 = 1 then 1 else 0
  mulFac 5 (mulFac 6 (mulFac 3 (mulFac 6 (mulFac 5 (mulFac 4 (mulFac 3 (mulFac 2 (mulFac 1 qShift))))))))

theorem f15Coeff_values :
    (List.finRange 8).map f15Coeff = [0, 1, -1, -1, -1, 1, 1, 0] := by
  decide

theorem a2_eq_f15Coeff2 : a2 = f15Coeff 2 := by
  decide

theorem a7_eq_f15Coeff7 : a7 = f15Coeff 7 := by
  decide

/-- Link to `BerggrenZeta.QuaternionX015.normalizedDiff 2`. -/
theorem a2_eq_normalizedDiff2 :
    (a2 : ℚ) = BerggrenZeta.QuaternionX015.normalizedDiff 2 := by
  have h := BerggrenZeta.QuaternionX015.normalizedDiff_values.2.1
  rw [h]
  norm_num [a2]

/-! ## Theta-vector action -/

def thetaAt1 : Fin 2 → ℤ := ![4, 0]
def thetaVec2 : Fin 2 → ℤ := ![4, 8]
def thetaVec7 : Fin 2 → ℤ := ![16, 16]

theorem B15_2_mulVec_thetaAt1 : B15_2 *ᵥ thetaAt1 = thetaVec2 := by
  decide

theorem B15_7_mulVec_thetaAt1 : B15_7 *ᵥ thetaAt1 = thetaVec7 := by
  decide

theorem thetaVec2_eq_repCount :
    thetaVec2 0 = (BerggrenZeta.QuaternionX015.repCount BerggrenZeta.QuaternionX015.Q0 2 : ℤ) ∧
    thetaVec2 1 = (BerggrenZeta.QuaternionX015.repCount BerggrenZeta.QuaternionX015.Q1 2 : ℤ) := by
  rw [BerggrenZeta.QuaternionX015.repCount_Q0_2, BerggrenZeta.QuaternionX015.repCount_Q1_2]
  decide

end BerggrenZeta.BrandtLevel15Commutativity
