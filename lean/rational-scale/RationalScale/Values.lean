import RationalScale.Seed

/-!
# Exact rational seed values for `B₂` and `G₂`

The seed theorem gives, for a normalized multiple Witten value
`W_p(s)/π^{Ds} = r_W`, the `σ`-partner `r_σ`, the local variable
`q = ℓ^{-s}` (`ℓ = 2` for `B₂`, `ℓ = 3` for `G₂`), and the normalized
Riemann value `ζ(Ds)/π^{Ds} = z`,

```
P_p(s) = (r_W - q^(c p) r_σ) / ((1 - q^D) z).
```

This file defines that rational expression and proves the exact rational
specializations recorded in Rounds 13–15.  The analytic inputs (the KMT values
`W_p(s)/π^{Ds}` and the Euler values `ζ(2n)/π^{2n}`) are taken as explicit
rational numbers; only the algebraic combination and the rational arithmetic
are formalized here.
-/

namespace RationalScale

/-- Normalized seed value
`(r_W - q^c r_σ) / ((1 - q^D) z)`. -/
def seedValue (rW rSigma q zeta : ℚ) (c D : ℕ) : ℚ :=
  (rW - q ^ c * rSigma) / ((1 - q ^ D) * zeta)

/-- Consistency of the two partner seed formulas with the splitting relation:
`r_W / z = P + q^c P_σ`. -/
theorem seedValue_splits (rW rSigma q zeta : ℚ) (c D : ℕ)
    (hD : q ^ D ≠ 1) (hc : c ≤ D) (hz : zeta ≠ 0) :
    rW / zeta =
      seedValue rW rSigma q zeta c D +
        q ^ c * seedValue rSigma rW q zeta (D - c) D := by
  unfold seedValue
  have hqD : q ^ D = q ^ c * q ^ (D - c) := by
    rw [← pow_add, Nat.add_sub_cancel' hc]
  have hden : 1 - q ^ D ≠ 0 := by
    intro h
    apply hD
    linear_combination -h
  field_simp [hden, hz]
  rw [hqD]
  ring

/-- Diagonal specialization: when `p = σp` and `D = 2c`, the seed value is
`r_W / ((1 + q^c) z)`. -/
theorem seedValue_diagonal (rW q zeta : ℚ) (c : ℕ)
    (hx1 : 1 - q ^ c ≠ 0) (hx2 : 1 + q ^ c ≠ 0) (hz : zeta ≠ 0) :
    seedValue rW rW q zeta c (2 * c) = rW / ((1 + q ^ c) * zeta) := by
  unfold seedValue
  exact diagonal_seed_value rW q zeta c hx1 hx2 hz

/-! ## B₂ values -/

/-- `Z_Δ(2) = P_{(1,1,1,1)}(2) = 1/34`. -/
theorem b2_ZDelta_s2 :
    seedValue (1 / 302400) (1 / 302400) (1 / 4) (1 / 9450) 2 4 = 1 / 34 := by
  norm_num [seedValue]

/-- Diagonal local-factor form of `Z_Δ(2)`. -/
theorem b2_ZDelta_s2_diagonal :
    (1 / 302400 : ℚ) / ((1 + (1 / 4) ^ 2) * (1 / 9450)) = 1 / 34 := by
  norm_num

/-- `P_L(2) = P_{(2,1,1,2)}(2) = 13/4146`
(where `L = (2,1,1,2)` and `S = (1,2,2,1)`). -/
theorem b2_PL_s2 :
    seedValue (373 / 108972864000) (53 / 6810804000) (1 / 4)
      (691 / 638512875) 4 6 = 13 / 4146 := by
  norm_num [seedValue]

/-- `P_S(2) = P_{(1,2,2,1)}(2) = 29/4146`. -/
theorem b2_PS_s2 :
    seedValue (53 / 6810804000) (373 / 108972864000) (1 / 4)
      (691 / 638512875) 2 6 = 29 / 4146 := by
  norm_num [seedValue]

/-- Round-14 `s = 4` value `P_{(2,1,1,2)}(4) = 55360397/5810302084962`. -/
theorem b2_PL_s4 :
    seedValue (4428092737 / 396990032046502422528000000)
      (4611163 / 81618016456928952000000) (1 / 16)
      (236364091 / 201919571963756521875) 4 6 =
      55360397 / 5810302084962 := by
  norm_num [seedValue]

/-- Round-14 `s = 4` value `P_{(1,2,2,1)}(4) = 1401054529/29051510424810`. -/
theorem b2_PS_s4 :
    seedValue (4611163 / 81618016456928952000000)
      (4428092737 / 396990032046502422528000000) (1 / 16)
      (236364091 / 201919571963756521875) 2 6 =
      1401054529 / 29051510424810 := by
  norm_num [seedValue]

/-! ## G₂ values -/

/-- `S_R(2)` (the diagonal all-ones `G₂` seed) `= 115/1614176`. -/
theorem g2_SR_s2 :
    seedValue (23 / 297904566960) (23 / 297904566960) (1 / 9)
      (691 / 638512875) 3 6 = 115 / 1614176 := by
  norm_num [seedValue]

/-- Diagonal local-factor form of `S_R(2)`. -/
theorem g2_SR_s2_diagonal :
    (23 / 297904566960 : ℚ) / ((1 + (1 / 9) ^ 3) * (691 / 638512875)) =
      115 / 1614176 := by
  norm_num

/-- Degree-9 `G₂`: `E_{(1,2,2,2,1,1)}(2) = 3964841/2044508216192`. -/
theorem g2_E1_s2 :
    seedValue (467 / 213955059990672000)
      (20771 / 106061802338575923840) (1 / 9)
      (43867 / 38979295480125) 3 9 = 3964841 / 2044508216192 := by
  norm_num [seedValue]

/-- Degree-9 `G₂`: `E_{(2,1,1,1,2,2)}(2) = 177887/1022254108096`. -/
theorem g2_E2_s2 :
    seedValue (20771 / 106061802338575923840)
      (467 / 213955059990672000) (1 / 9)
      (43867 / 38979295480125) 6 9 = 177887 / 1022254108096 := by
  norm_num [seedValue]

end RationalScale
