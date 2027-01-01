import Mathlib

theorem solution {R : Type*} [NonAssocRing R] {f g : ℕ → R} :
    (∀ n > 0, ∑ i ∈ n.divisors, f i = g n) ↔
      ∀ n > 0, ∑ x ∈ n.divisorsAntidiagonal, (ArithmeticFunction.moebius x.1 : R) * g x.2 = f n :=
  ArithmeticFunction.sum_eq_iff_sum_mul_moebius_eq
