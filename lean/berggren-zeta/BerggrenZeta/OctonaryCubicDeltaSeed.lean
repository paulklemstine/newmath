import Mathlib

/-!
# Round 44 Module #67: Octonary Cubic Forms, Euler Identity & Global Solubility Seed

Bridges `rubberduckmaths/octonary-cubic` (Hooley's 2014 Hasse Principle for
nonsingular homogeneous cubic forms in 8 integer variables) into `BerggrenZeta`:

* Defines `IsHomogCubic8` and diagonal octonary cubic forms
  `F_c(x) = ∑ i : Fin 8, c i * (x i)^3` over `ℤ`.
* Proves exact degree-3 homogeneity: `F_c(t · x) = t^3 · F_c(x)`.
* Proves the exact Euler homogeneous derivative identity:
  `∑ i : Fin 8, x i * (3 * c i * (x i)^2) = 3 * F_c(x)`.
* Proves the nonsingularity gradient criterion: if `∀ i, c i ≠ 0`, then
  `∇ F_c(x) = 0 ↔ x = 0`.
* Proves explicit nontrivial global integer solubility (`∃ x ≠ 0, F_c(x) = 0`) for
  any paired octonary cubic (`c i + c j = 0`, `i ≠ j`) and instantiates it on the
  alternating 8-variable Fermat cubic `∑ (-1)^i x_i^3 = 0`.
-/

namespace BerggrenZeta.OctonaryCubicDeltaSeed

open Finset

/-- Predicate for a homogeneous degree-3 form in 8 integer variables. -/
def IsHomogCubic8 (F : (Fin 8 → ℤ) → ℤ) : Prop :=
  ∀ (t : ℤ) (x : Fin 8 → ℤ), F (fun i => t * x i) = t ^ 3 * F x

/-- Diagonal octonary cubic form `F_c(x) = ∑_{i=0}^7 c_i x_i^3`. -/
def diagOctonaryCubic (c x : Fin 8 → ℤ) : ℤ :=
  ∑ i : Fin 8, c i * (x i) ^ 3

/-- Formal partial derivative `∂F_c / ∂x_i = 3 c_i x_i^2`. -/
def diagOctonaryCubicGrad (c x : Fin 8 → ℤ) (i : Fin 8) : ℤ :=
  3 * c i * (x i) ^ 2

/-- Every diagonal octonary cubic is homogeneous of degree 3. -/
theorem diagOctonaryCubic_isHomog (c : Fin 8 → ℤ) :
    IsHomogCubic8 (diagOctonaryCubic c) := by
  intro t x
  unfold diagOctonaryCubic
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  ring

/-- **Euler's Homogeneous Derivative Identity** in 8 variables:
`∑_{i=0}^7 x_i · (∂F_c/∂x_i)(x) = 3 · F_c(x)`. -/
theorem diagOctonaryCubic_euler_identity (c x : Fin 8 → ℤ) :
    ∑ i : Fin 8, x i * diagOctonaryCubicGrad c x i = 3 * diagOctonaryCubic c x := by
  unfold diagOctonaryCubic diagOctonaryCubicGrad
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  ring

/-- **Nonsingularity Gradient Criterion:**
If every diagonal coefficient `c i` is nonzero, then the gradient vanishes at `x`
if and only if `x = 0`. -/
theorem diagOctonaryCubic_nonsingular_iff {c : Fin 8 → ℤ} (hc : ∀ i, c i ≠ 0)
    (x : Fin 8 → ℤ) :
    (∀ i, diagOctonaryCubicGrad c x i = 0) ↔ x = 0 := by
  constructor
  · intro hgrad
    ext i
    have hi := hgrad i
    unfold diagOctonaryCubicGrad at hi
    have h3 : (3 : ℤ) ≠ 0 := by norm_num
    have h3c : 3 * c i ≠ 0 := mul_ne_zero h3 (hc i)
    have hsq : (x i) ^ 2 = 0 := by
      rcases mul_eq_zero.mp hi with h | h
      · exact absurd h h3c
      · exact h
    exact sq_eq_zero_iff.mp hsq
  · intro hx i
    subst hx
    simp [diagOctonaryCubicGrad]

/-- **Paired Global Solubility Theorem:**
If two distinct coordinates satisfy `c i + c j = 0`, then `F_c` has a nonzero
global integer zero `x ∈ ℤ^8 \ {0}`. -/
theorem paired_octonaryCubic_globally_soluble {c : Fin 8 → ℤ} {i j : Fin 8}
    (hij : i ≠ j) (hpair : c i + c j = 0) :
    ∃ x : Fin 8 → ℤ, x ≠ 0 ∧ diagOctonaryCubic c x = 0 := by
  refine ⟨fun k => if k = i ∨ k = j then 1 else 0, ?_, ?_⟩
  · intro h0
    have hi := congrFun h0 i
    simp at hi
  · unfold diagOctonaryCubic
    have hterm : ∀ k : Fin 8,
        c k * (if k = i ∨ k = j then (1 : ℤ) else 0) ^ 3 =
        (if k = i then c i else 0) + (if k = j then c j else 0) := by
      intro k
      by_cases hki : k = i
      · subst hki; simp [hij]
      · by_cases hkj : k = j
        · subst hkj; simp [hki]
        · simp [hki, hkj]
    simp_rw [hterm]
    rw [Finset.sum_add_distrib]
    simp [hpair]

/-- Alternating 8-variable Fermat cubic coefficients `(+1, -1, +1, -1, +1, -1, +1, -1)`. -/
def altFermatCoeffs : Fin 8 → ℤ :=
  fun i => if i.val % 2 = 0 then 1 else -1

/-- The alternating 8-variable Fermat cubic is nonsingular and globally soluble over `ℤ`. -/
theorem altFermat_nonsingular_and_soluble :
    (∀ x : Fin 8 → ℤ, (∀ i, diagOctonaryCubicGrad altFermatCoeffs x i = 0) ↔ x = 0) ∧
    (∃ x : Fin 8 → ℤ, x ≠ 0 ∧ diagOctonaryCubic altFermatCoeffs x = 0) := by
  constructor
  · intro x
    refine diagOctonaryCubic_nonsingular_iff ?_ x
    intro i
    fin_cases i <;> decide
  · exact paired_octonaryCubic_globally_soluble (i := 0) (j := 1) (by decide) (by decide)

end BerggrenZeta.OctonaryCubicDeltaSeed
