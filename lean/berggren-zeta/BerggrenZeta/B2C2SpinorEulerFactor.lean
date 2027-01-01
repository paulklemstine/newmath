import Mathlib

/-!
# Rank-2 `B₂ ≅ C₂` (`Sp₄`) Saito–Kurokawa Spinor Euler Factor

This module formalizes the degree-4 Saito–Kurokawa spinor Euler polynomial
attached to a weight-12 Siegel cusp form on `Sp₄(ℤ)` lifted from a weight-22
elliptic cusp form `f` with Hecke eigenvalue `a_p`:

```
Q_p(a_p, X) = (1 - p^10 X)(1 - p^11 X)(1 - a_p X + p^21 X^2)
```

We prove:
1. **Exact palindromic `B₂ ≅ C₂` Langlands self-duality:** for every field
   element `p ≠ 0`, `X ≠ 0`, and arbitrary `a_p`,
   `p^42 * X^4 * Q_p(a_p, p^(-21) * X^(-1)) = Q_p(a_p, X)`.
2. **Exact expanded coefficients:**
   * constant term `1`,
   * degree-1 coefficient `-(a_p + p^11 + p^10) = -λ(T(p))`,
   * degree-4 coefficient `p^42`.
3. **True `χ₁₂` instantiation from `f₂₂ = E₄ E₆ Δ ∈ S₂₂(SL₂(ℤ))`** (audited in
   Rounds 33–36, `ERRATA.md` §§16–20):
   * `a₂(f₂₂) = -288 ⟹ λ_{χ₁₂}(T(2)) = 2784` (and `2784 ≠ 3048`),
   * `a₃(f₂₂) = -128844 ⟹ λ_{χ₁₂}(T(3)) = 107352` (and `107352 ≠ 236448`),
   * `a₅(f₂₂) = 21640950 ⟹ λ_{χ₁₂}(T(5)) = 80234700`.
4. **Explicit refutation of the recurring `τ(p)` directive erratum:** we also
   record the algebraic identity for the `τ(p)` substitution (`-24 ↦ 3048`,
   `252 ↦ 236448`) and prove `skHecke 2 (-288) ≠ skHecke 2 (-24)` and
   `skHecke 3 (-128844) ≠ skHecke 3 252`, preventing confusion between
   `f₂₂ = E₄ E₆ Δ` (weight 22, true lift for `χ₁₂`) and `Δ` (weight 12).
-/

namespace BerggrenZeta.B2C2SpinorEulerFactor

/-- Degree-4 Saito–Kurokawa spinor Euler factor `Q_p(a_p, X)` over any
commutative ring. -/
def spinorEuler {R : Type*} [CommRing R] (p a_p X : R) : R :=
  (1 - p ^ 10 * X) * (1 - p ^ 11 * X) * (1 - a_p * X + p ^ 21 * X ^ 2)

/-- Saito–Kurokawa Hecke eigenvalue `λ(T(p)) = a_p + p^11 + p^10`. -/
def skHecke {R : Type*} [CommRing R] (p a_p : R) : R :=
  a_p + p ^ 11 + p ^ 10

/-- **Exact expanded form of the degree-4 spinor Euler polynomial**, exposing
the degree-1 coefficient `-skHecke p a_p` and leading term `p^42 * X^4`. -/
theorem spinorEuler_expand {R : Type*} [CommRing R] (p a_p X : R) :
    spinorEuler p a_p X =
      1 - skHecke p a_p * X
        + (p ^ 21 + a_p * (p ^ 10 + p ^ 11) + p ^ 21) * X ^ 2
        - p ^ 21 * skHecke p a_p * X ^ 3
        + p ^ 42 * X ^ 4 := by
  unfold spinorEuler skHecke
  ring

/-- **Exact palindromic `B₂ ≅ C₂` functional symmetry:**
`p^42 * X^4 * Q_p(a_p, (p^21 * X)⁻¹) = Q_p(a_p, X)` for all `p ≠ 0, X ≠ 0`
in any field `K` (e.g. `ℚ`, `ℝ`, `ℂ`). -/
theorem spinorEuler_palindromic {K : Type*} [Field K] (p a_p X : K)
    (hp : p ≠ 0) (hX : X ≠ 0) :
    p ^ 42 * X ^ 4 * spinorEuler p a_p ((p ^ 21 * X)⁻¹) = spinorEuler p a_p X := by
  unfold spinorEuler
  field_simp [hp, hX]
  ring

/-- Value at `X = 0` is `1`. -/
theorem spinorEuler_zero {R : Type*} [CommRing R] (p a_p : R) :
    spinorEuler p a_p 0 = 1 := by
  unfold spinorEuler
  ring

/-! ## True `χ₁₂` Saito–Kurokawa eigenvalues from `f₂₂ = E₄ E₆ Δ` -/

/-- `a₂(E₄ E₆ Δ) = -288`. -/
def a2_f22 : ℤ := -288

/-- `a₃(E₄ E₆ Δ) = -128844`. -/
def a3_f22 : ℤ := -128844

/-- `a₅(E₄ E₆ Δ) = 21640950`. -/
def a5_f22 : ℤ := 21640950

theorem chi12_hecke_2 : skHecke (2 : ℤ) a2_f22 = 2784 := by
  decide

theorem chi12_hecke_3 : skHecke (3 : ℤ) a3_f22 = 107352 := by
  decide

theorem chi12_hecke_5 : skHecke (5 : ℤ) a5_f22 = 80234700 := by
  decide

/-- Ramanujan–Petersson bound for `f₂₂` at `p = 2, 3, 5`: `a_p(f₂₂)² ≤ 4 p²¹`. -/
theorem f22_ramanujan_2_3_5 :
    a2_f22 ^ 2 ≤ 4 * (2 : ℤ) ^ 21 ∧
    a3_f22 ^ 2 ≤ 4 * (3 : ℤ) ^ 21 ∧
    a5_f22 ^ 2 ≤ 4 * (5 : ℤ) ^ 21 := by
  decide

/-! ## Explicit erratum guard against substituting `τ(p)` for `a_p(f₂₂)` -/

theorem tau_substitution_values :
    skHecke (2 : ℤ) (-24) = 3048 ∧ skHecke (3 : ℤ) 252 = 236448 := by
  decide

theorem chi12_hecke_ne_tau_substitution :
    skHecke (2 : ℤ) a2_f22 ≠ skHecke (2 : ℤ) (-24) ∧
    skHecke (3 : ℤ) a3_f22 ≠ skHecke (3 : ℤ) 252 := by
  decide

end BerggrenZeta.B2C2SpinorEulerFactor
