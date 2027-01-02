import Mathlib
import BerggrenZeta.OctonaryCubicDeltaSeed

/-!
# Round 46 Module #73: Octonary Cubic Chevalley–Warning Theorem & Explicit Hensel Lifting

Building directly on `OctonaryCubicDeltaSeed.lean` (#67), this module formally proves
the two local-solubility pillars of the `p`-adic theory of octonary cubic forms:

1. **Chevalley–Warning for Octonary Cubics (`octonary_cubic_chevalley_warning` &
   `octonary_cubic_nontrivial_mod_p_zero`):**
   Over any prime field `ZMod p` (`[Fact p.Prime]`), for any polynomial
   `F : MvPolynomial (Fin 8) (ZMod p)` of total degree `≤ 3` (since `3 < 8`),
   `p ∣ Fintype.card {x : Fin 8 → ZMod p // MvPolynomial.eval x F = 0}`.
   In particular, if `F` has zero constant term (`MvPolynomial.eval 0 F = 0`), then
   there exists a **nonzero** solution `x : Fin 8 → ZMod p` with `x ≠ 0` and `eval x F = 0`!
2. **Explicit One-Step Hensel Lifting Theorem over `ℤ` (`diagOctonaryCubic_hensel_lift`):**
   For any diagonal octonary cubic `F_c(x) = ∑ i : Fin 8, c i * (x i)^3`, prime-like
   modulus `p : ℤ`, exponent `k ≥ 1`, and point `x : Fin 8 → ℤ`:
   if `p^k ∣ F_c(x)` and some partial derivative `3 * c j * (x j)^2` is coprime to `p`
   (`∃ u v : ℤ, u * (3 * c j * (x j)^2) + v * p = 1`), we explicitly construct
   `x' : Fin 8 → ℤ` (modifying only coordinate `j` by a multiple of `p^k`) such that
   `p^(k + 1) ∣ F_c(x')` and `∀ i, p^k ∣ (x' i - x i)`.
-/

namespace BerggrenZeta.OctonaryChevalleyHensel

open BerggrenZeta.OctonaryCubicDeltaSeed MvPolynomial Finset

/-- **Chevalley–Warning Divisibility for Octonary Cubics:**
For any prime `p` and any `F : MvPolynomial (Fin 8) (ZMod p)` with `F.totalDegree ≤ 3`,
`p` divides the number of zeros of `F` in `(ZMod p)^8`. -/
theorem octonary_cubic_chevalley_warning (p : ℕ) [Fact p.Prime]
    (F : MvPolynomial (Fin 8) (ZMod p)) (hdeg : F.totalDegree ≤ 3) :
    p ∣ Fintype.card {x : Fin 8 → ZMod p // MvPolynomial.eval x F = 0} := by
  have hlt : F.totalDegree < Fintype.card (Fin 8) := by
    rw [Fintype.card_fin]
    omega
  have hcw := char_dvd_card_solutions (K := ZMod p) (p := p) hlt
  simpa using hcw

/-- **Existence of a Nonzero Mod-`p` Solution:**
Every 8-variable polynomial `F` over `ZMod p` with `totalDegree ≤ 3` and `eval 0 F = 0`
admits a **nonzero** root `x ∈ (ZMod p)^8 \ {0}`. -/
theorem octonary_cubic_nontrivial_mod_p_zero (p : ℕ) [Fact p.Prime]
    (F : MvPolynomial (Fin 8) (ZMod p)) (hdeg : F.totalDegree ≤ 3)
    (hzero : MvPolynomial.eval 0 F = 0) :
    ∃ x : Fin 8 → ZMod p, x ≠ 0 ∧ MvPolynomial.eval x F = 0 := by
  have hdvd := octonary_cubic_chevalley_warning p F hdeg
  have hpos : 0 < Fintype.card {x : Fin 8 → ZMod p // MvPolynomial.eval x F = 0} :=
    Fintype.card_pos_iff.mpr ⟨⟨0, hzero⟩⟩
  have hge_p : p ≤ Fintype.card {x : Fin 8 → ZMod p // MvPolynomial.eval x F = 0} :=
    Nat.le_of_dvd hpos hdvd
  have hp2 : 2 ≤ p := (Fact.out : p.Prime).two_le
  have h1lt : 1 < Fintype.card {x : Fin 8 → ZMod p // MvPolynomial.eval x F = 0} := by omega
  obtain ⟨⟨x, hx⟩, ⟨y, hy⟩, hne⟩ := Fintype.exists_pair_of_one_lt_card h1lt
  by_cases hx0 : x = 0
  · refine ⟨y, ?_, hy⟩
    intro hy0
    apply hne
    exact Subtype.ext (hx0.trans hy0.symm)
  · exact ⟨x, hx0, hx⟩

/-- **Explicit One-Step Hensel Lifting Theorem for Diagonal Octonary Cubics over `ℤ`:**
If `p^k ∣ F_c(x)` (`k ≥ 1`) and `3 c_j x_j^2` is coprime to `p` (`u * grad_j + v * p = 1`),
then `x' = x + p^k * (-u * (F_c(x) / p^k)) * e_j` satisfies `p^(k+1) ∣ F_c(x')` and
`∀ i, p^k ∣ (x' i - x i)`. -/
theorem diagOctonaryCubic_hensel_lift (c x : Fin 8 → ℤ) (p : ℤ) (k : ℕ) (hk : 1 ≤ k)
    (j : Fin 8) (hdiv : p ^ k ∣ diagOctonaryCubic c x)
    (u v : ℤ) (hcop : u * diagOctonaryCubicGrad c x j + v * p = 1) :
    ∃ x' : Fin 8 → ℤ,
      p ^ (k + 1) ∣ diagOctonaryCubic c x' ∧
      ∀ i : Fin 8, p ^ k ∣ (x' i - x i) := by
  rcases hdiv with ⟨q, hq⟩
  set t : ℤ := -(u * q)
  set x' : Fin 8 → ℤ := fun i => if i = j then x j + p ^ k * t else x i
  refine ⟨x', ?_, ?_⟩
  · -- Compute F_c(x') - F_c(x) = c_j * ((x_j + p^k t)^3 - x_j^3)
    have hdiff : diagOctonaryCubic c x' - diagOctonaryCubic c x =
        c j * ((x j + p ^ k * t) ^ 3 - (x j) ^ 3) := by
      unfold diagOctonaryCubic
      rw [← Finset.sum_sub_distrib]
      have hterm : ∀ i : Fin 8,
          c i * (x' i) ^ 3 - c i * (x i) ^ 3 =
          if i = j then c j * ((x j + p ^ k * t) ^ 3 - (x j) ^ 3) else 0 := by
        intro i
        by_cases hij : i = j
        · subst hij; simp [x']; ring
        · simp [x', hij]
      simp_rw [hterm]
      simp
    have hexpand : diagOctonaryCubic c x' =
        diagOctonaryCubic c x +
        p ^ k * t * diagOctonaryCubicGrad c x j +
        p ^ (2 * k) * (3 * c j * x j * t ^ 2) +
        p ^ (3 * k) * (c j * t ^ 3) := by
      unfold diagOctonaryCubicGrad
      have h2k : p ^ (2 * k) = (p ^ k) ^ 2 := by rw [← pow_mul, mul_comm]
      have h3k : p ^ (3 * k) = (p ^ k) ^ 3 := by rw [← pow_mul, mul_comm]
      rw [h2k, h3k]
      linarith [hdiff]
    rw [hexpand, hq]
    have hlin : p ^ k * q + p ^ k * t * diagOctonaryCubicGrad c x j = p ^ (k + 1) * (q * v) := by
      have h1 : 1 - u * diagOctonaryCubicGrad c x j = v * p := by linarith [hcop]
      calc p ^ k * q + p ^ k * t * diagOctonaryCubicGrad c x j
          = p ^ k * q * (1 - u * diagOctonaryCubicGrad c x j) := by simp [t]; ring
        _ = p ^ k * q * (v * p) := by rw [h1]
        _ = p ^ (k + 1) * (q * v) := by rw [pow_succ]; ring
    rw [hlin]
    have hd2 : p ^ (k + 1) ∣ p ^ (2 * k) := pow_dvd_pow p (by omega)
    have hd3 : p ^ (k + 1) ∣ p ^ (3 * k) := pow_dvd_pow p (by omega)
    exact dvd_add (dvd_add (dvd_mul_right _ _) (dvd_mul_of_dvd_left hd2 _))
      (dvd_mul_of_dvd_left hd3 _)
  · intro i
    by_cases hij : i = j
    · subst hij
      refine ⟨t, ?_⟩
      simp [x']
    · simp [x', hij]

end BerggrenZeta.OctonaryChevalleyHensel
