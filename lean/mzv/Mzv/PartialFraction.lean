import Mathlib.Algebra.Polynomial.Basic
import Mathlib.Tactic.Ring

/-!
# Weight-12 D=6 pointwise relation (the `rel0` / `d2` rational identity)

Round 19's first D=6 `W_p(2)` relation is the pointwise rational-function
identity among the ten even composition integrands
`F_p(x) = x^(-2 p1) (1+x)^(-2 p3) (x+2)^(-2 p4)` for `p` a composition of 6
into 4 positive parts.  The relation vector is
`c = [0,1,0,1,-2,0,-8,1,1,0]` in the sorted composition order.

Multiplying by the common denominator `x^6 (1+x)^6 (x+2)^6` gives the
polynomial identity proved below in an arbitrary commutative ring.  The
analytic step summing over `u,v` and extracting `v^(-12)` is separate; this
module certifies the exact algebraic core without any analytic input.
-/

namespace MzvRound22

/-- The cleared-denominator polynomial form of the D=6 `rel0` identity. -/
theorem d2_polynomial_identity {R : Type*} [CommRing R] (x : R) :
    (1 : R) * x ^ 4 * (1 + x) ^ 2 * (x + 2) ^ 2
    + (1 : R) * x ^ 4 * (1 + x) ^ 4 * (x + 2) ^ 2
    + (-2 : R) * x ^ 4 * (1 + x) ^ 2 * (x + 2) ^ 4
    + (-8 : R) * x ^ 2 * (1 + x) ^ 4 * (x + 2) ^ 2
    + (1 : R) * x ^ 2 * (1 + x) ^ 2 * (x + 2) ^ 4
    + (1 : R) * x ^ 2 * (1 + x) ^ 4 * (x + 2) ^ 4 = 0 := by
  ring

/-- The same identity in `ℤ[x]` (the polynomial ring specialization). -/
theorem d2_polynomial_identity_Z (x : Polynomial ℤ) :
    (1 : Polynomial ℤ) * x ^ 4 * (1 + x) ^ 2 * (x + 2) ^ 2
    + (1 : Polynomial ℤ) * x ^ 4 * (1 + x) ^ 4 * (x + 2) ^ 2
    + (-2 : Polynomial ℤ) * x ^ 4 * (1 + x) ^ 2 * (x + 2) ^ 4
    + (-8 : Polynomial ℤ) * x ^ 2 * (1 + x) ^ 4 * (x + 2) ^ 2
    + (1 : Polynomial ℤ) * x ^ 2 * (1 + x) ^ 2 * (x + 2) ^ 4
    + (1 : Polynomial ℤ) * x ^ 2 * (1 + x) ^ 4 * (x + 2) ^ 4 = 0 :=
  d2_polynomial_identity x

end MzvRound22
