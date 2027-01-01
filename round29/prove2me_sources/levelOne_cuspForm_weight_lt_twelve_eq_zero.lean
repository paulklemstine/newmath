import Mathlib.NumberTheory.ModularForms.Basic
import Mathlib.NumberTheory.ModularForms.ArithmeticSubgroups
import Mathlib.NumberTheory.ModularForms.LevelOne.DimensionFormula

open scoped MatrixGroups

theorem solution {k : ℤ} (hk : k < 12)
    (f : CuspForm 𝒮ℒ k) : f = 0 :=
  rank_zero_iff_forall_zero.mp (CuspForm.rank_eq_zero_of_weight_lt_twelve hk) f
