import Mathlib
import BerggrenZeta.BrandtHeckeCommutativity
import BerggrenZeta.BrandtLevel14Commutativity
import BerggrenZeta.BrandtLevel15Commutativity

/-!
# Cross-Era Breakthrough Bridge: Brandt–Hecke Trilogy → Ihara Zeta Graph RH

This module bridges our Round 34–36 certified commuting Brandt–Hecke trilogy
(`X₀(11)`, `X₀(14)`, `X₀(15)`) directly to the Ihara Zeta Function / Graph
Riemann Hypothesis (mirroring `lean/audit-catalog/Novelty/IharaZetaRamanujanRH.lean`
in a self-contained, gap-free formalization).

For a `(p+1)`-regular Brandt isogeny graph (adjacency matrix `B_N(p)`), the
local factor of the Ihara zeta determinant attached to an eigenvalue `λ` is

```
p_λ(u) = 1 - λ u + p u²
```

We prove the **Graph Riemann Hypothesis equivalence**: for any `p > 0` and real
eigenvalue `λ`,

```
λ² ≤ 4p  ↔  ∀ u : ℂ, 1 - λ u + p u² = 0 → Complex.normSq u = (p : ℝ)⁻¹
```

(equivalently `‖u‖ = p^{-1/2}`, i.e. `Re(s) = 1/2` under `u = p^{-s}`).

We then instantiate this theorem directly on all **seven** certified cuspidal
eigenvalues of our Brandt–Hecke trilogy:
* Level `11` (`X₀(11)`): `B₁₁(2)` (`a₂ = -2`), `B₁₁(3)` (`a₃ = -1`), `B₁₁(5)` (`a₅ = 1`);
* Level `14` (`X₀(14)`): `B₁₄(3)` (`a₃ = -2`), `B₁₄(5)` (`a₅ = 0`);
* Level `15` (`X₀(15)`): `B₁₅(2)` (`a₂ = -1`), `B₁₅(7)` (`a₇ = 0`);

and prove the boundary theorem that the trivial Eisenstein eigenvalue `λ = p + 1`
factors as `(1 - u)(1 - p u)` with poles `u = 1` and `u = 1/p` lying off the
critical circle whenever `p > 1`.
-/

namespace BerggrenZeta.BrandtIharaRamanujanBridge

open Complex

/-- Local Ihara zeta factor `1 - λ u + p u²` for a `(p+1)`-regular graph. -/
noncomputable def iharaLocalFactor (p lam : ℝ) (u : ℂ) : ℂ :=
  1 - (lam : ℂ) * u + (p : ℂ) * u ^ 2

/-- **Ramanujan ⇒ Graph Riemann Hypothesis (local factor).**
If `p > 0` and `λ² ≤ 4p`, every complex root `u` of `1 - λ u + p u² = 0`
satisfies `normSq u = p⁻¹` (i.e. `‖u‖ = 1 / √p`). -/
theorem root_normSq_of_ramanujan {p lam : ℝ} (hp : 0 < p) (hram : lam ^ 2 ≤ 4 * p)
    {u : ℂ} (hroot : iharaLocalFactor p lam u = 0) :
    Complex.normSq u = p⁻¹ := by
  have hpne : p ≠ 0 := ne_of_gt hp
  have hre : 1 - lam * u.re + p * (u.re ^ 2 - u.im ^ 2) = 0 := by
    have := congrArg Complex.re hroot
    simp only [iharaLocalFactor, Complex.sub_re, Complex.add_re, Complex.one_re,
      Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero,
      sq, Complex.zero_re] at this
    linarith
  have him : u.im * (2 * p * u.re - lam) = 0 := by
    have := congrArg Complex.im hroot
    simp only [iharaLocalFactor, Complex.sub_im, Complex.add_im, Complex.one_im,
      Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, zero_mul, add_zero,
      sq, Complex.zero_im] at this
    linarith
  rw [Complex.normSq_apply]
  rcases mul_eq_zero.mp him with him0 | hre_eq
  · -- Case 1: u is real (u.im = 0). Then 4p(1 - λ u.re + p u.re²) = (2p u.re - λ)² + (4p - λ²) = 0.
    have hquad : (2 * p * u.re - lam) ^ 2 + (4 * p - lam ^ 2) = 0 := by
      have h1 : 1 - lam * u.re + p * u.re ^ 2 = 0 := by
        rw [him0] at hre
        linarith
      nlinarith
    have hsq0 : (2 * p * u.re - lam) ^ 2 = 0 := by nlinarith
    have hlin : 2 * p * u.re = lam := by nlinarith
    have hlam2 : lam ^ 2 = 4 * p := by nlinarith
    have hu2 : p * u.re ^ 2 = 1 := by
      have h1 : 1 - lam * u.re + p * u.re ^ 2 = 0 := by
        rw [him0] at hre
        linarith
      nlinarith
    rw [him0, mul_zero, add_zero, ← sq]
    field_simp [hpne]
    linarith
  · -- Case 2: u.im ≠ 0, so 2p u.re = λ. Substituting into the real part gives p(u.re² + u.im²) = 1.
    have hlam : lam = 2 * p * u.re := by linarith
    rw [hlam] at hre
    have hpu : p * (u.re * u.re + u.im * u.im) = 1 := by linarith
    field_simp [hpne]
    linarith

/-- **Graph Riemann Hypothesis ⇒ Ramanujan (converse).**
If `p > 0` and every root of `1 - λ u + p u² = 0` has `normSq u = p⁻¹`,
then `λ² ≤ 4p`. -/
theorem ramanujan_of_root_normSq {p lam : ℝ} (hp : 0 < p)
    (hrh : ∀ u : ℂ, iharaLocalFactor p lam u = 0 → Complex.normSq u = p⁻¹) :
    lam ^ 2 ≤ 4 * p := by
  by_contra hlt
  push_neg at hlt
  have hdisc_pos : 0 < lam ^ 2 - 4 * p := sub_pos.mpr hlt
  set s := Real.sqrt (lam ^ 2 - 4 * p)
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hdisc_pos
  have hs_sq : s ^ 2 = lam ^ 2 - 4 * p := Real.sq_sqrt (le_of_lt hdisc_pos)
  set r1 : ℝ := (lam + s) / (2 * p)
  set r2 : ℝ := (lam - s) / (2 * p)
  have hpne : p ≠ 0 := ne_of_gt hp
  have hr1 : iharaLocalFactor p lam (r1 : ℂ) = 0 := by
    unfold iharaLocalFactor
    norm_cast
    have : 1 - lam * r1 + p * r1 ^ 2 = 0 := by
      dsimp only [r1]
      field_simp [hpne]
      nlinarith [hs_sq]
    exact this
  have hr2 : iharaLocalFactor p lam (r2 : ℂ) = 0 := by
    unfold iharaLocalFactor
    norm_cast
    have : 1 - lam * r2 + p * r2 ^ 2 = 0 := by
      dsimp only [r2]
      field_simp [hpne]
      nlinarith [hs_sq]
    exact this
  have hn1 := hrh (r1 : ℂ) hr1
  have hn2 := hrh (r2 : ℂ) hr2
  rw [Complex.normSq_ofReal] at hn1 hn2
  have hprod : r1 * r2 = p⁻¹ := by
    dsimp only [r1, r2]
    field_simp [hpne]
    nlinarith [hs_sq]
  have hdiff : r1 - r2 = s / p := by
    dsimp only [r1, r2]
    field_simp [hpne]
    ring
  have hne : r1 ≠ r2 := by
    intro heq
    have : s / p = 0 := by rw [← hdiff, heq, sub_self]
    have hs0 : s = 0 := (div_eq_zero_iff.mp this).resolve_right hpne
    linarith
  have hsum_sq : (r1 - r2) ^ 2 = 0 := by
    nlinarith [hn1, hn2, hprod]
  exact hne (sub_eq_zero.mp (sq_eq_zero_iff.mp hsum_sq))

/-- **Full Ihara Graph RH ↔ Ramanujan Equivalence.** -/
theorem ihara_RH_iff_ramanujan {p lam : ℝ} (hp : 0 < p) :
    lam ^ 2 ≤ 4 * p ↔
      ∀ u : ℂ, iharaLocalFactor p lam u = 0 → Complex.normSq u = p⁻¹ :=
  ⟨root_normSq_of_ramanujan hp, ramanujan_of_root_normSq hp⟩

/-- Norm form: `‖u‖ = (Real.sqrt p)⁻¹` under the Ramanujan bound. -/
theorem root_norm_of_ramanujan {p lam : ℝ} (hp : 0 < p) (hram : lam ^ 2 ≤ 4 * p)
    {u : ℂ} (hroot : iharaLocalFactor p lam u = 0) :
    ‖u‖ = (Real.sqrt p)⁻¹ := by
  have hns := root_normSq_of_ramanujan hp hram hroot
  have hsq : ‖u‖ ^ 2 = Complex.normSq u := Complex.sq_norm u
  rw [hns] at hsq
  have hrhs : ((Real.sqrt p)⁻¹) ^ 2 = p⁻¹ := by
    rw [inv_pow, Real.sq_sqrt (le_of_lt hp)]
  have h1 : 0 ≤ ‖u‖ := norm_nonneg u
  have h2 : 0 ≤ (Real.sqrt p)⁻¹ := inv_nonneg.mpr (Real.sqrt_nonneg p)
  nlinarith

/-- **Trivial Eisenstein eigenvalue factorization:** for `λ = p + 1`,
`1 - (p + 1) u + p u² = (1 - u)(1 - p u)`. -/
theorem trivial_eisenstein_factor (p : ℝ) (u : ℂ) :
    iharaLocalFactor p (p + 1) u = (1 - u) * (1 - (p : ℂ) * u) := by
  unfold iharaLocalFactor
  push_cast
  ring

/-- For `p > 1`, the trivial Eisenstein root `u = 1` lies strictly off the
critical circle `normSq u = p⁻¹`. -/
theorem trivial_eisenstein_breaks_RH {p : ℝ} (hp : 1 < p) :
    iharaLocalFactor p (p + 1) 1 = 0 ∧ Complex.normSq (1 : ℂ) ≠ p⁻¹ := by
  constructor
  · rw [trivial_eisenstein_factor]; ring
  · rw [Complex.normSq_one]
    have hlt : p⁻¹ < 1 := inv_lt_one_of_one_lt₀ hp
    linarith

/-! ## Helper lifting integer Ramanujan bounds to `ℝ` -/

lemma real_ramanujan_of_int {p : ℕ} {a : ℤ} (h : a ^ 2 ≤ 4 * (p : ℤ)) :
    ((a : ℝ)) ^ 2 ≤ 4 * (p : ℝ) := by
  exact_mod_cast h

/-! ## Machine-Certified Graph RH for the Complete SQIsign Brandt Trilogy -/

/-- **Level 11 (`X₀(11)`), `p = 2`:** `B₁₁(2)` cuspidal eigenvalue `a₂ = -2`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/2`). -/
theorem graph_RH_level11_p2 :
    ∀ u : ℂ, iharaLocalFactor 2 (BerggrenZeta.BrandtHeckeCommutativity.a2 : ℝ) u = 0 →
      Complex.normSq u = (2 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_2) h

/-- **Level 11 (`X₀(11)`), `p = 3`:** `B₁₁(3)` cuspidal eigenvalue `a₃ = -1`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/3`). -/
theorem graph_RH_level11_p3 :
    ∀ u : ℂ, iharaLocalFactor 3 (BerggrenZeta.BrandtHeckeCommutativity.a3 : ℝ) u = 0 →
      Complex.normSq u = (3 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_3) h

/-- **Level 11 (`X₀(11)`), `p = 5`:** `B₁₁(5)` cuspidal eigenvalue `a₅ = 1`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/5`). -/
theorem graph_RH_level11_p5 :
    ∀ u : ℂ, iharaLocalFactor 5 (BerggrenZeta.BrandtHeckeCommutativity.a5 : ℝ) u = 0 →
      Complex.normSq u = (5 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_5) h

/-- **Level 14 (`X₀(14)`), `p = 3`:** `B₁₄(3)` cuspidal eigenvalue `a₃ = -2`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/3`). -/
theorem graph_RH_level14_p3 :
    ∀ u : ℂ, iharaLocalFactor 3 (BerggrenZeta.BrandtLevel14Commutativity.a3 : ℝ) u = 0 →
      Complex.normSq u = (3 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtLevel14Commutativity.ramanujan_petersson_3) h

/-- **Level 14 (`X₀(14)`), `p = 5`:** `B₁₄(5)` cuspidal eigenvalue `a₅ = 0`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/5`). -/
theorem graph_RH_level14_p5 :
    ∀ u : ℂ, iharaLocalFactor 5 (BerggrenZeta.BrandtLevel14Commutativity.a5 : ℝ) u = 0 →
      Complex.normSq u = (5 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtLevel14Commutativity.ramanujan_petersson_5) h

/-- **Level 15 (`X₀(15)`), `p = 2`:** `B₁₅(2)` cuspidal eigenvalue `a₂ = -1`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/2`). -/
theorem graph_RH_level15_p2 :
    ∀ u : ℂ, iharaLocalFactor 2 (BerggrenZeta.BrandtLevel15Commutativity.a2 : ℝ) u = 0 →
      Complex.normSq u = (2 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtLevel15Commutativity.ramanujan_petersson_2) h

/-- **Level 15 (`X₀(15)`), `p = 7`:** `B₁₅(7)` cuspidal eigenvalue `a₇ = 0`
satisfies the Ihara Graph Riemann Hypothesis (`normSq u = 1/7`). -/
theorem graph_RH_level15_p7 :
    ∀ u : ℂ, iharaLocalFactor 7 (BerggrenZeta.BrandtLevel15Commutativity.a7 : ℝ) u = 0 →
      Complex.normSq u = (7 : ℝ)⁻¹ :=
  fun _ h => root_normSq_of_ramanujan (by norm_num)
    (by exact_mod_cast BerggrenZeta.BrandtLevel15Commutativity.ramanujan_petersson_7) h

/-- **Complete SQIsign Brandt Trilogy Graph RH Theorem:**
All seven certified cuspidal Brandt isogeny eigenvalues across levels `11`, `14`,
and `15` satisfy the Ihara Zeta Graph Riemann Hypothesis simultaneously. -/
theorem brandt_trilogy_graph_RH :
    (∀ u : ℂ, iharaLocalFactor 2 (BerggrenZeta.BrandtHeckeCommutativity.a2 : ℝ) u = 0 → Complex.normSq u = (2 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 3 (BerggrenZeta.BrandtHeckeCommutativity.a3 : ℝ) u = 0 → Complex.normSq u = (3 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 5 (BerggrenZeta.BrandtHeckeCommutativity.a5 : ℝ) u = 0 → Complex.normSq u = (5 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 3 (BerggrenZeta.BrandtLevel14Commutativity.a3 : ℝ) u = 0 → Complex.normSq u = (3 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 5 (BerggrenZeta.BrandtLevel14Commutativity.a5 : ℝ) u = 0 → Complex.normSq u = (5 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 2 (BerggrenZeta.BrandtLevel15Commutativity.a2 : ℝ) u = 0 → Complex.normSq u = (2 : ℝ)⁻¹) ∧
    (∀ u : ℂ, iharaLocalFactor 7 (BerggrenZeta.BrandtLevel15Commutativity.a7 : ℝ) u = 0 → Complex.normSq u = (7 : ℝ)⁻¹) :=
  ⟨graph_RH_level11_p2, graph_RH_level11_p3, graph_RH_level11_p5,
   graph_RH_level14_p3, graph_RH_level14_p5,
   graph_RH_level15_p2, graph_RH_level15_p7⟩

end BerggrenZeta.BrandtIharaRamanujanBridge
