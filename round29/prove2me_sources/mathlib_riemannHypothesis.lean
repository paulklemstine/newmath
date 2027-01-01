import Mathlib
import Theorems.Thm_riemann_hypothesis

theorem solution : RiemannHypothesis :=
  fun s hz htriv hone => riemann_hypothesis s hz htriv hone
