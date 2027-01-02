import Mathlib
import BerggrenZeta.BrandtIharaRamanujanBridge
import BerggrenZeta.BrandtGenus2D23

/-!
# Round 41 Module #58: Tachyon-Free `p`-Adic AdS/CFT Stability from SQIsign Graph RH

Formally proves Round 39's **Tachyon-Free `p`-Adic AdS/CFT Stability Theorem**:
on a `(p+1)`-regular supersingular Brandt graph `B_N(p)`, the discrete `p`-adic
Klein–Gordon operator is

```
L_Δ = (p^Δ + p^(1-Δ)) I - B_N(p).
```

We prove that for any real `p > 1`, any scaling dimension `Δ > 1/2` (strictly above
the `p`-adic Breitenlohner–Freedman bound `Δ_BF = 1/2`), and any real eigenvalue `λ`
obeying the Deligne–Ramanujan bound `λ² ≤ 4p`:

```
p^Δ + p^(1-Δ) - λ  ≥  (p^(Δ/2) - p^((1-Δ)/2))²  >  0.
```

We then instantiate this theorem directly across all **13** certified cuspidal Brandt
eigenvalues of our SQIsign stack:
* Genus-1 rational levels `N ∈ {11, 14, 15}` (`BrandtIharaRamanujanBridge.lean`);
* Genus-2 irrational `ℚ(√5)` level `N = 23` (`BrandtGenus2D23.lean`).
-/

namespace BerggrenZeta.PadicAdSTachyonFree

open Real

/-- Discrete `p`-adic Klein–Gordon eigenvalue `p^Δ + p^(1-Δ) - λ`. -/
noncomputable def padicKGEig (p Δ lam : ℝ) : ℝ :=
  p ^ Δ + p ^ (1 - Δ) - lam

/-- Key square-completion identity: `p^Δ + p^(1-Δ) - 2√p = (p^(Δ/2) - p^((1-Δ)/2))²`. -/
theorem padic_bf_square_identity {p : ℝ} (hp : 0 < p) (Δ : ℝ) :
    p ^ Δ + p ^ (1 - Δ) - 2 * Real.sqrt p = (p ^ (Δ / 2) - p ^ ((1 - Δ) / 2)) ^ 2 := by
  have h1 : (p ^ (Δ / 2)) ^ 2 = p ^ Δ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hp)]
    congr 1; ring
  have h2 : (p ^ ((1 - Δ) / 2)) ^ 2 = p ^ (1 - Δ) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hp)]
    congr 1; ring
  have h3 : p ^ (Δ / 2) * p ^ ((1 - Δ) / 2) = Real.sqrt p := by
    rw [← Real.rpow_add hp, Real.sqrt_eq_rpow]
    congr 1; ring
  nlinarith [h1, h2, h3]

/-- From `λ² ≤ 4p` (with `p ≥ 0`), we have `λ ≤ 2√p`. -/
lemma le_two_sqrt_of_sq_le {p lam : ℝ} (hp : 0 ≤ p) (hram : lam ^ 2 ≤ 4 * p) :
    lam ≤ 2 * Real.sqrt p := by
  have hsq : (2 * Real.sqrt p) ^ 2 = 4 * p := by
    rw [mul_pow, Real.sq_sqrt hp]; norm_num
  nlinarith [Real.sqrt_nonneg p]

/-- **Lower Bound on the `p`-Adic Klein–Gordon Spectrum:**
Under the Ramanujan bound `λ² ≤ 4p`, `p^Δ + p^(1-Δ) - λ ≥ (p^(Δ/2) - p^((1-Δ)/2))²`. -/
theorem padic_ads_margin_ge {p Δ lam : ℝ} (hp : 0 < p) (hram : lam ^ 2 ≤ 4 * p) :
    (p ^ (Δ / 2) - p ^ ((1 - Δ) / 2)) ^ 2 ≤ padicKGEig p Δ lam := by
  unfold padicKGEig
  have hle : lam ≤ 2 * Real.sqrt p := le_two_sqrt_of_sq_le (le_of_lt hp) hram
  have hid := padic_bf_square_identity hp Δ
  linarith

/-- **Tachyon-Free `p`-Adic AdS/CFT Stability Theorem:**
For `p > 1`, `Δ > 1/2`, and any Ramanujan eigenvalue `λ² ≤ 4p`,
`p^Δ + p^(1-Δ) - λ > 0`. -/
theorem padic_ads_tachyon_free {p Δ lam : ℝ} (hp : 1 < p) (hΔ : (1 / 2 : ℝ) < Δ)
    (hram : lam ^ 2 ≤ 4 * p) :
    0 < padicKGEig p Δ lam := by
  have hp0 : 0 < p := by linarith
  have hmargin := padic_ads_margin_ge (Δ := Δ) hp0 hram
  have hexp : (1 - Δ) / 2 < Δ / 2 := by linarith
  have hlt : p ^ ((1 - Δ) / 2) < p ^ (Δ / 2) :=
    Real.rpow_lt_rpow_of_exponent_lt hp hexp
  have hsq_pos : 0 < (p ^ (Δ / 2) - p ^ ((1 - Δ) / 2)) ^ 2 := by
    nlinarith
  linarith

/-- **Non-Ramanujan Tachyonic Instability at the BF Bound `Δ = 1/2`:**
If `λ > 2√p`, then `padicKGEig p (1/2) λ < 0`. -/
theorem non_ramanujan_tachyonic_at_bf {p lam : ℝ} (hviol : 2 * Real.sqrt p < lam) :
    padicKGEig p (1 / 2) lam < 0 := by
  unfold padicKGEig
  have hhalf : (1 - (1 / 2 : ℝ)) = 1 / 2 := by norm_num
  rw [hhalf, ← Real.sqrt_eq_rpow]
  linarith

/-! ### Instantiation on Certified SQIsign Brandt Graphs (`N ∈ {11, 14, 15, 23}`) -/

/-- All 7 certified genus-1 SQIsign Brandt eigenvalues (`N ∈ {11, 14, 15}`) define
tachyon-free `p`-adic AdS/CFT propagators for every `Δ > 1/2`. -/
theorem sqisign_genus1_tachyon_free {Δ : ℝ} (hΔ : (1 / 2 : ℝ) < Δ) :
    0 < padicKGEig 2 Δ (-2) ∧
    0 < padicKGEig 3 Δ (-1) ∧
    0 < padicKGEig 5 Δ 1 ∧
    0 < padicKGEig 3 Δ (-2) ∧
    0 < padicKGEig 5 Δ 0 ∧
    0 < padicKGEig 2 Δ (-1) ∧
    0 < padicKGEig 7 Δ 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)
  · exact padic_ads_tachyon_free (by norm_num) hΔ (by norm_num)

/-- All 6 certified genus-2 irrational `ℚ(√5)` SQIsign Brandt eigenvalues (`N = 23`,
`p ∈ {2, 3, 5}`) define tachyon-free `p`-adic AdS/CFT propagators for every `Δ > 1/2`. -/
theorem sqisign_genus2_N23_tachyon_free {Δ : ℝ} (hΔ : (1 / 2 : ℝ) < Δ) :
    0 < padicKGEig 2 Δ BerggrenZeta.BrandtGenus2D23.a23_2_plus ∧
    0 < padicKGEig 2 Δ BerggrenZeta.BrandtGenus2D23.a23_2_minus ∧
    0 < padicKGEig 3 Δ BerggrenZeta.BrandtGenus2D23.a23_3_plus ∧
    0 < padicKGEig 3 Δ BerggrenZeta.BrandtGenus2D23.a23_3_minus ∧
    0 < padicKGEig 5 Δ BerggrenZeta.BrandtGenus2D23.a23_5_plus ∧
    0 < padicKGEig 5 Δ BerggrenZeta.BrandtGenus2D23.a23_5_minus := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact padic_ads_tachyon_free (by norm_num) hΔ BerggrenZeta.BrandtGenus2D23.a23_2_plus_ramanujan
  · exact padic_ads_tachyon_free (by norm_num) hΔ BerggrenZeta.BrandtGenus2D23.a23_2_minus_ramanujan
  · exact padic_ads_tachyon_free (by norm_num) hΔ BerggrenZeta.BrandtGenus2D23.a23_3_plus_ramanujan
  · exact padic_ads_tachyon_free (by norm_num) hΔ BerggrenZeta.BrandtGenus2D23.a23_3_minus_ramanujan
  · exact padic_ads_tachyon_free (by norm_num) hΔ BerggrenZeta.BrandtGenus2D23.a23_5_plus_ramanujan
  · exact padic_ads_tachyon_free (by norm_num) hΔ BerggrenZeta.BrandtGenus2D23.a23_5_minus_ramanujan

end BerggrenZeta.PadicAdSTachyonFree
