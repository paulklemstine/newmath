import RationalScale.Seed

/-!
# Formal-power-series inversion for the function-field reconstruction identity

For the Round-15 `F₃` test polynomial `P_C(y) = 1 - 3y + 3y²`, this file
formalizes the algebraic formal-power-series content of
```
P_C(x⁴) Z_prim(x) = (1 - 3x⁴) Z_all(x).
```
Concretely, `PC3 : ℚ⟦X⟧` is `1 - 3X⁴ + 3X⁸`; since its constant coefficient
is `1`, it is a unit for formal power series multiplication.  We prove:

* `PC3_constantCoeff`, `PC3_mul_inv`, `PC3_inv_mul`;
* `functionField_reconstruction_iff`: the convolution equation is equivalent
  to the quotient expression `Z_prim = (1 - 3X⁴) Z_all PC3⁻¹`;
* `functionField_reconstruction_unique`: for every `Z_all` there exists a
  unique `Z_prim` solving the reconstruction equation;

Only formal power-series algebra is proved here; deriving the equation from
a curve point count is outside this project.
-/

namespace RationalScale

open PowerSeries
open scoped BigOperators

noncomputable section

/-- The Round-15 `F₃` test polynomial substituted at `y = x⁴`. -/
def PC3 : ℚ⟦X⟧ := 1 - 3 * X ^ 4 + 3 * X ^ 8

theorem PC3_constantCoeff : PowerSeries.constantCoeff PC3 = 1 := by
  simp only [PC3, map_add, map_sub, map_mul, map_pow, map_one, map_ofNat,
    PowerSeries.constantCoeff_X]
  norm_num

theorem PC3_ne_zero : PC3 ≠ 0 := by
  intro h
  have hc := congrArg PowerSeries.constantCoeff h
  simp [PC3_constantCoeff] at hc

theorem PC3_mul_inv : PC3 * PC3⁻¹ = 1 := by
  apply PowerSeries.mul_inv_cancel
  rw [PC3_constantCoeff]
  norm_num

theorem PC3_inv_mul : PC3⁻¹ * PC3 = 1 := by
  apply PowerSeries.inv_mul_cancel
  rw [PC3_constantCoeff]
  norm_num

/-- The formal reconstruction equation is equivalent to division by the unit
`PC3 = P_C(x⁴)`. -/
theorem functionField_reconstruction_iff (Zall Zprim : ℚ⟦X⟧) :
    PC3 * Zprim = (1 - 3 * X ^ 4) * Zall ↔
      Zprim = (1 - 3 * X ^ 4) * Zall * PC3⁻¹ := by
  constructor
  · intro h
    calc
      Zprim = 1 * Zprim := by rw [one_mul]
      _ = (PC3⁻¹ * PC3) * Zprim := by rw [PC3_inv_mul]
      _ = PC3⁻¹ * (PC3 * Zprim) := by rw [mul_assoc]
      _ = PC3⁻¹ * ((1 - 3 * X ^ 4) * Zall) := by rw [h]
      _ = (1 - 3 * X ^ 4) * Zall * PC3⁻¹ := by ring
  · intro h
    rw [h]
    calc
      PC3 * ((1 - 3 * X ^ 4) * Zall * PC3⁻¹)
          = (1 - 3 * X ^ 4) * Zall * (PC3 * PC3⁻¹) := by ring
      _ = (1 - 3 * X ^ 4) * Zall := by rw [PC3_mul_inv, mul_one]

/-- Unique formal-power-series solution of the reconstruction equation. -/
theorem functionField_reconstruction_unique (Zall : ℚ⟦X⟧) :
    ∃! Zprim : ℚ⟦X⟧, PC3 * Zprim = (1 - 3 * X ^ 4) * Zall := by
  refine ⟨(1 - 3 * X ^ 4) * Zall * PC3⁻¹, ?_, ?_⟩
  · exact (functionField_reconstruction_iff Zall _).mpr rfl
  · intro Zprim hZ
    exact (functionField_reconstruction_iff Zall Zprim).mp hZ

/-! ## Symbolic quadratic curve polynomial and coefficient reconstruction

The concrete Round-15 polynomial `PC3 = 1 - 3X⁴ + 3X⁸` is the specialization
`a = b = q = 3` of the symbolic curve numerator
```
PCgen a b = 1 - a X⁴ + b X⁸   (in `R⟦X⟧`, `a b : R`),
```
coming from `P_C(y) = 1 - a y + b y²` under `y = X⁴`.  Over any field `R`
(for example any finite field, or `ℚ`), `PCgen a b` is a unit, and for any
`q : R` the reconstruction equation uniquely determines `Zprim` from `Zall`.
We also extract the explicit coefficient-recovery identities at orders
`0, 4, 8`, which recover the two curve coefficients `a, b` from the fourth
and eighth coefficients of `Zall` and `Zprim`.
-/

/-- Symbolic quadratic curve polynomial `1 - a X⁴ + b X⁸` in `R⟦X⟧`. -/
def PCgen {R : Type*} [CommRing R] (a b : R) : R⟦X⟧ :=
  1 - PowerSeries.C a * (PowerSeries.X : R⟦X⟧) ^ 4 +
    PowerSeries.C b * (PowerSeries.X : R⟦X⟧) ^ 8

theorem PCgen_constantCoeff {R : Type*} [CommRing R] (a b : R) :
    PowerSeries.constantCoeff (PCgen a b) = 1 := by
  simp [PCgen, map_add, map_sub, map_mul, map_pow, map_one,
    PowerSeries.constantCoeff_X]

theorem PCgen_mul_inv {R : Type*} [Field R] (a b : R) :
    PCgen a b * (PCgen a b)⁻¹ = 1 := by
  apply PowerSeries.mul_inv_cancel
  rw [PCgen_constantCoeff]
  norm_num

theorem PCgen_inv_mul {R : Type*} [Field R] (a b : R) :
    (PCgen a b)⁻¹ * PCgen a b = 1 := by
  apply PowerSeries.inv_mul_cancel
  rw [PCgen_constantCoeff]
  norm_num

theorem PCgen_ne_zero {R : Type*} [Field R] (a b : R) :
    PCgen a b ≠ 0 := by
  intro h
  have hc := congrArg PowerSeries.constantCoeff h
  simp [PCgen_constantCoeff] at hc

/-- Symbolic reconstruction equivalence over any field `R`. -/
theorem functionField_reconstruction_symbolic {R : Type*} [Field R]
    (a b q : R) (Zall Zprim : R⟦X⟧) :
    PCgen a b * Zprim =
        (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall ↔
      Zprim = (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) *
        Zall * (PCgen a b)⁻¹ := by
  constructor
  · intro h
    calc
      Zprim = 1 * Zprim := by rw [one_mul]
      _ = ((PCgen a b)⁻¹ * PCgen a b) * Zprim := by
            rw [PCgen_inv_mul]
      _ = (PCgen a b)⁻¹ * (PCgen a b * Zprim) := by rw [mul_assoc]
      _ = (PCgen a b)⁻¹ *
            ((1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall) := by
            rw [h]
      _ = (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) *
            Zall * (PCgen a b)⁻¹ := by ring
  · intro h
    rw [h]
    calc
      PCgen a b * ((1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) *
          Zall * (PCgen a b)⁻¹)
          = (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) *
              Zall * (PCgen a b * (PCgen a b)⁻¹) := by ring
      _ = (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall := by
            rw [PCgen_mul_inv, mul_one]

/-- Symbolic reconstruction uniqueness over any field `R`. -/
theorem functionField_reconstruction_symbolic_unique {R : Type*} [Field R]
    (a b q : R) (Zall : R⟦X⟧) :
    ∃! Zprim : R⟦X⟧, PCgen a b * Zprim =
      (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall := by
  refine ⟨(1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) *
    Zall * (PCgen a b)⁻¹, ?_, ?_⟩
  · exact (functionField_reconstruction_symbolic a b q Zall _).mpr rfl
  · intro Zprim hZ
    exact (functionField_reconstruction_symbolic a b q Zall Zprim).mp hZ

theorem PCgen_coeff_zero {R : Type*} [CommRing R] (a b : R) :
    PowerSeries.coeff 0 (PCgen a b) = 1 := by
  simp [PCgen]

theorem PCgen_coeff_four {R : Type*} [CommRing R] (a b : R) :
    PowerSeries.coeff 4 (PCgen a b) = -a := by
  simp [PCgen, PowerSeries.coeff_X_pow]

theorem PCgen_coeff_eight {R : Type*} [CommRing R] (a b : R) :
    PowerSeries.coeff 8 (PCgen a b) = b := by
  simp [PCgen, PowerSeries.coeff_X_pow]

theorem functionField_coeff_zero {R : Type*} [CommRing R] (a b q : R)
    (Zall Zprim : R⟦X⟧)
    (h : PCgen a b * Zprim =
      (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall) :
    PowerSeries.coeff 0 Zprim = PowerSeries.coeff 0 Zall := by
  have hc := congrArg PowerSeries.constantCoeff h
  simpa [PCgen] using hc

theorem functionField_coeff_four {R : Type*} [CommRing R] (a b q : R)
    (Zall Zprim : R⟦X⟧)
    (h : PCgen a b * Zprim =
      (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall) :
    PowerSeries.coeff 4 Zprim - a * PowerSeries.coeff 0 Zprim =
      PowerSeries.coeff 4 Zall - q * PowerSeries.coeff 0 Zall := by
  have hc := congrArg (PowerSeries.coeff 4) h
  simp only [PCgen, sub_mul, add_mul, one_mul] at hc
  simp only [mul_assoc, map_sub, map_add,
    PowerSeries.coeff_X_pow_mul', PowerSeries.coeff_C_mul] at hc
  simpa using hc

theorem functionField_coeff_eight {R : Type*} [CommRing R] (a b q : R)
    (Zall Zprim : R⟦X⟧)
    (h : PCgen a b * Zprim =
      (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall) :
    PowerSeries.coeff 8 Zprim - a * PowerSeries.coeff 4 Zprim +
        b * PowerSeries.coeff 0 Zprim =
      PowerSeries.coeff 8 Zall - q * PowerSeries.coeff 4 Zall := by
  have hc := congrArg (PowerSeries.coeff 8) h
  simp only [PCgen, sub_mul, add_mul, one_mul] at hc
  simp only [mul_assoc, map_sub, map_add,
    PowerSeries.coeff_X_pow_mul', PowerSeries.coeff_C_mul] at hc
  simpa using hc

/-- Coefficient recovery of the linear term `a` of `P_C(y) = 1 - a y + b y²`
from the normalized series (`Zall.coeff 0 = 1`, hence `Zprim.coeff 0 = 1`). -/
theorem functionField_recover_a {R : Type*} [CommRing R] (a b q : R)
    (Zall Zprim : R⟦X⟧)
    (h : PCgen a b * Zprim =
      (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall)
    (hZall0 : PowerSeries.coeff 0 Zall = 1) :
    a = q + PowerSeries.coeff 4 Zprim - PowerSeries.coeff 4 Zall := by
  have h4 := functionField_coeff_four a b q Zall Zprim h
  have h0 := functionField_coeff_zero a b q Zall Zprim h
  rw [h0, hZall0, mul_one, mul_one] at h4
  linear_combination -h4

/-- Coefficient recovery of the quadratic term `b` of `P_C(y) = 1 - a y + b y²`. -/
theorem functionField_recover_b {R : Type*} [CommRing R] (a b q : R)
    (Zall Zprim : R⟦X⟧)
    (h : PCgen a b * Zprim =
      (1 - PowerSeries.C q * (PowerSeries.X : R⟦X⟧) ^ 4) * Zall)
    (hZall0 : PowerSeries.coeff 0 Zall = 1) :
    b = PowerSeries.coeff 8 Zall - q * PowerSeries.coeff 4 Zall
        - PowerSeries.coeff 8 Zprim + a * PowerSeries.coeff 4 Zprim := by
  have h8 := functionField_coeff_eight a b q Zall Zprim h
  have h0 := functionField_coeff_zero a b q Zall Zprim h
  rw [h0, hZall0, mul_one] at h8
  linear_combination h8

/-- The concrete Round-15 polynomial is the specialization `a = b = 3`. -/
theorem PC3_eq_PCgen : PC3 = PCgen (3 : ℚ) 3 := by
  unfold PC3 PCgen
  have h3 : (3 : ℚ⟦X⟧) = PowerSeries.C (3 : ℚ) := by
    rw [show (3 : ℚ⟦X⟧) = algebraMap ℚ ℚ⟦X⟧ 3 by norm_num [map_ofNat]]
    simp
  rw [h3]

end

end RationalScale
