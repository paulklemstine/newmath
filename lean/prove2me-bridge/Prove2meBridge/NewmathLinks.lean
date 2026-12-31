import Prove2meBridge.RationalLargeSieve
import Prove2meBridge.FractionalTorusHeatTrace
import Prove2meBridge.FractionalTorusHeatTraceShortest
import Prove2meBridge.BinaryQuadraticForm
import Prove2meBridge.BinaryQuadraticFormCard_automorphs
import Prove2meBridge.BinaryQuadraticFormExistsUnique_reduced_and_finite

/-!
# Newmath bridge corollaries

Specializations of the copied Prove2me theorems to the objects used in the
newmath project (D = -20 and D = -23 class groups, the 2-dimensional Gaussian
lattice Epstein zeta function, and the Möbius primitivity detector).
-/

namespace NewmathBridge

open scoped BigOperators

/-- The exact conclusion of the Prove2me Gauss–Dedekind theorem, packaged so that
it can be instantiated at a concrete discriminant. -/
def GaussDedekindConclusion (a b : ℤ)
    (I : ℤ → ℤ → Ideal (QuadraticAlgebra ℤ a b)) : Prop :=
  (∀ A B C : ℤ, B ^ 2 - 4 * A * C = b ^ 2 + 4 * a → 0 < A → Int.gcd A (Int.gcd B C) = 1 →
      ∃ J : Ideal (QuadraticAlgebra ℤ a b), ∃ ν : QuadraticAlgebra ℤ a b,
        ν ≠ 0 ∧ I A B * J = Ideal.span {ν}) ∧
    (∀ A B C A' B' C' : ℤ,
      B ^ 2 - 4 * A * C = b ^ 2 + 4 * a → 0 < A → Int.gcd A (Int.gcd B C) = 1 →
      B' ^ 2 - 4 * A' * C' = b ^ 2 + 4 * a → 0 < A' → Int.gcd A' (Int.gcd B' C') = 1 →
      ((∃ γ : Matrix.SpecialLinearGroup (Fin 2) ℤ, ∀ x y : ℤ,
          A' * x ^ 2 + B' * x * y + C' * y ^ 2 =
            A * (γ 0 0 * x + γ 0 1 * y) ^ 2 +
              B * (γ 0 0 * x + γ 0 1 * y) * (γ 1 0 * x + γ 1 1 * y) +
              C * (γ 1 0 * x + γ 1 1 * y) ^ 2) ↔
        ∃ α β : QuadraticAlgebra ℤ a b, α ≠ 0 ∧ β ≠ 0 ∧
          Ideal.span {α} * I A B = Ideal.span {β} * I A' B')) ∧
    (∀ J : Ideal (QuadraticAlgebra ℤ a b),
      (∃ K : Ideal (QuadraticAlgebra ℤ a b), ∃ ν : QuadraticAlgebra ℤ a b,
        ν ≠ 0 ∧ J * K = Ideal.span {ν}) →
      ∃ A B C : ℤ, B ^ 2 - 4 * A * C = b ^ 2 + 4 * a ∧ 0 < A ∧ Int.gcd A (Int.gcd B C) = 1 ∧
        ∃ α β : QuadraticAlgebra ℤ a b, α ≠ 0 ∧ β ≠ 0 ∧
          Ideal.span {α} * J = Ideal.span {β} * I A B)

/-- The ideal map `I A B = (A, (-(b+B)/2))` for the order of discriminant `-20`
(`a = -5`, `b = 0`). -/
def idealMapD20 (A B : ℤ) : Ideal (QuadraticAlgebra ℤ (-5) 0) :=
  Ideal.span {(A : QuadraticAlgebra ℤ (-5) 0), ⟨-((0 + B) / 2), 1⟩}

/-- The ideal map `I A B = (A, (-(b+B)/2))` for the order of discriminant `-23`
(`a = -6`, `b = 1`). -/
def idealMapD23 (A B : ℤ) : Ideal (QuadraticAlgebra ℤ (-6) 1) :=
  Ideal.span {(A : QuadraticAlgebra ℤ (-6) 1), ⟨-((1 + B) / 2), 1⟩}

/-- Gauss–Dedekind correspondence specialized to discriminant `-20` (newmath
class-number forest `h(-20) = 2`). -/
theorem gaussDedekind_D_neg20 :
    GaussDedekindConclusion (-5) 0 idealMapD20 :=
  BinaryQuadraticForm.formClasses_equiv_idealClasses
    (-5) 0 (by norm_num) idealMapD20 (fun _ _ => rfl)

/-- Gauss–Dedekind correspondence specialized to discriminant `-23` (newmath
weight-1 forest `h(-23) = 3`). -/
theorem gaussDedekind_D_neg23 :
    GaussDedekindConclusion (-6) 1 idealMapD23 :=
  BinaryQuadraticForm.formClasses_equiv_idealClasses
    (-6) 1 (by norm_num) idealMapD23 (fun _ _ => rfl)

/-- The reduced forms of discriminant `-20`. -/
theorem reducedForms_D_neg20 :
    RamanujanPetersson.Hurwitz.reducedForms (-20) =
      ({⟨1, 0, 5⟩, ⟨2, 2, 3⟩} : Finset RamanujanPetersson.Hurwitz.BQF) := by
  decide

/-- The reduced forms of discriminant `-23`. -/
theorem reducedForms_D_neg23 :
    RamanujanPetersson.Hurwitz.reducedForms (-23) =
      ({⟨1, 1, 6⟩, ⟨2, 1, 3⟩, ⟨2, -1, 3⟩} : Finset RamanujanPetersson.Hurwitz.BQF) := by
  decide

/-- Möbius detector of coprimality evaluated on `gcd(2, 3) = 1`. -/
theorem mobius_coprime_detector_2_3 :
    ∑ d ∈ (Nat.gcd 2 3).divisors, (ArithmeticFunction.moebius d : ℂ) = 1 := by
  simpa using RationalLargeSieve.coprime_detector 2 3

/-- Möbius detector of coprimality evaluated on `gcd(2, 4) = 2`. -/
theorem mobius_coprime_detector_2_4 :
    ∑ d ∈ (Nat.gcd 2 4).divisors, (ArithmeticFunction.moebius d : ℂ) = 0 := by
  have h := RationalLargeSieve.coprime_detector 2 4
  norm_num at h ⊢
  exact h

/-- The standard square lattice `ℤ² ⊂ ℝ²` (newmath Gaussian lattice `ℤ[i]`). -/
abbrev stdLattice2 : Submodule ℤ (EuclideanSpace ℝ (Fin 2)) :=
  Submodule.span ℤ (Set.range (EuclideanSpace.basisFun (Fin 2) ℝ).toBasis)

/-- The Prove2me Epstein-zeta theorem at `d = 2`, argument `2s`, i.e. for the
quadratic-form series `∑_{n ∈ ℤ² \ {0}} ‖n‖^{-2s} = ∑ (m²+n²)^{-s}` with
`s > 1`. -/
theorem epsteinZeta_stdLattice2_two_mul {s : ℝ} (hs : 1 < s) :
    Summable (fun n : { n : stdLattice2 // (n : EuclideanSpace ℝ (Fin 2)) ≠ 0 } =>
      ‖(n : EuclideanSpace ℝ (Fin 2))‖ ^ (-(2 * s))) ∧
    0 < FractionalTorusHeatTrace.epsteinZeta stdLattice2 (2 * s) ∧
    (∀ s' : ℝ, s ≤ s' →
      FractionalTorusHeatTrace.epsteinZeta stdLattice2 (2 * s') ≤
        FractionalTorusHeatTrace.shortestNonzeroLength stdLattice2 ^ (2 * s - 2 * s') *
          FractionalTorusHeatTrace.epsteinZeta stdLattice2 (2 * s)) := by
  have h := FractionalTorusHeatTrace.epsteinZeta_summable_and_bound
    2 (by norm_num) stdLattice2 (2 * s) (by push_cast; linarith [hs])
  refine ⟨h.1, h.2.1, ?_⟩
  intro s' hs'
  exact h.2.2 (2 * s') (by linarith [hs, hs'])

end NewmathBridge
