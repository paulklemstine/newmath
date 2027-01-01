import Mathlib

/-!
# Hidden-Gem Fusion: Prime-Chord Incommensurability (`ℚ`-Linear Independence of `ln p`) (Module #52)

Fuses our early `ReciprocalZeroHarmonics/PrimeChords.lean` archive into the active
core by formally proving from unique prime factorization (`Nat.factorization`) that
the logarithms of distinct primes `{ln p : p prime}` are linearly independent over `ℤ`
and `ℚ`:

```
∀ (S : Finset ℕ), (∀ p ∈ S, Nat.Prime p) → ∀ a : ℕ → ℤ,
  (∑ p ∈ S, (a p : ℝ) * Real.log (p : ℝ) = 0) → ∀ p ∈ S, a p = 0
```

This machine-certifies the exact aperiodicity foundation of Prime-Chord waveforms
`x(t) = ∑_{p ∈ P} a_p cos(t ln p)` audited in Round 39 Track 4.
-/

namespace BerggrenZeta.PrimeChordIncommensurability

open Finset

private lemma prod_prime_pow_pos (T : Finset ℕ) (hP : ∀ p ∈ T, Nat.Prime p) (e : ℕ → ℕ) :
    0 < ∏ p ∈ T, p ^ e p := by
  apply Finset.prod_pos
  intro p hp
  exact pow_pos (hP p hp).pos _

private lemma log_prod_prime_pow (T : Finset ℕ) (hP : ∀ p ∈ T, Nat.Prime p) (e : ℕ → ℕ) :
    Real.log ((∏ p ∈ T, p ^ e p : ℕ) : ℝ) = ∑ p ∈ T, (e p : ℝ) * Real.log (p : ℝ) := by
  push_cast
  rw [Real.log_prod]
  · refine Finset.sum_congr rfl fun p hp => ?_
    rw [Real.log_pow]
  · intro p hp
    exact pow_ne_zero _ (Nat.cast_ne_zero.mpr (hP p hp).ne_zero)

private lemma factorization_prod_prime_pow (T : Finset ℕ) (hP : ∀ p ∈ T, Nat.Prime p)
    (e : ℕ → ℕ) (q : ℕ) (_hq : Nat.Prime q) :
    (∏ p ∈ T, p ^ e p).factorization q = if q ∈ T then e q else 0 := by
  rw [Nat.factorization_prod]
  · simp only [Finsupp.finset_sum_apply]
    have hterm : ∀ p ∈ T, (p ^ e p).factorization q = if p = q then e p else 0 := by
      intro p hp
      rw [(hP p hp).factorization_pow, Finsupp.single_apply]
    rw [Finset.sum_congr rfl hterm]
    by_cases hqT : q ∈ T
    · rw [if_pos hqT, Finset.sum_eq_single q]
      · simp
      · intro p _ hpq; simp [hpq]
      · intro h; exact absurd hqT h
    · rw [if_neg hqT]
      apply Finset.sum_eq_zero
      intro p hp
      have hpq : p ≠ q := fun h => hqT (h ▸ hp)
      simp [hpq]
  · intro p hp
    exact pow_ne_zero _ (hP p hp).ne_zero

/-- **Integer Linear Independence of Prime Logarithms:**
If `∑_{p ∈ S} a_p ln p = 0` for a finite set `S` of primes and `a : ℕ → ℤ`,
then `a_p = 0` for every `p ∈ S`. -/
theorem prime_log_linear_independent_int (S : Finset ℕ) (hP : ∀ p ∈ S, Nat.Prime p)
    (a : ℕ → ℤ) (hsum : ∑ p ∈ S, (a p : ℝ) * Real.log (p : ℝ) = 0) :
    ∀ p ∈ S, a p = 0 := by
  set Spos := S.filter (fun p => 0 < a p)
  set Sneg := S.filter (fun p => a p < 0)
  have hPpos : ∀ p ∈ Spos, Nat.Prime p := fun p hp => hP p (Finset.mem_filter.mp hp).1
  have hPneg : ∀ p ∈ Sneg, Nat.Prime p := fun p hp => hP p (Finset.mem_filter.mp hp).1
  set epos : ℕ → ℕ := fun p => (a p).toNat
  set eneg : ℕ → ℕ := fun p => (-a p).toNat
  set Npos : ℕ := ∏ p ∈ Spos, p ^ epos p
  set Nneg : ℕ := ∏ p ∈ Sneg, p ^ eneg p
  have hlog_pos : Real.log (Npos : ℝ) = ∑ p ∈ Spos, (a p : ℝ) * Real.log (p : ℝ) := by
    rw [log_prod_prime_pow Spos hPpos epos]
    refine Finset.sum_congr rfl fun p hp => ?_
    have ha : 0 < a p := (Finset.mem_filter.mp hp).2
    have hcast : ((epos p : ℕ) : ℝ) = (a p : ℝ) := by
      dsimp only [epos]
      have h1 : ((a p).toNat : ℤ) = a p := Int.toNat_of_nonneg (le_of_lt ha)
      exact_mod_cast h1
    rw [hcast]
  have hlog_neg : Real.log (Nneg : ℝ) = ∑ p ∈ Sneg, (-(a p : ℝ)) * Real.log (p : ℝ) := by
    rw [log_prod_prime_pow Sneg hPneg eneg]
    refine Finset.sum_congr rfl fun p hp => ?_
    have ha : a p < 0 := (Finset.mem_filter.mp hp).2
    have hcast : ((eneg p : ℕ) : ℝ) = -(a p : ℝ) := by
      dsimp only [eneg]
      have h1 : ((-a p).toNat : ℤ) = -a p := Int.toNat_of_nonneg (by omega)
      exact_mod_cast h1
    rw [hcast]
  have hsplit : ∑ p ∈ S, (a p : ℝ) * Real.log (p : ℝ) =
      (∑ p ∈ Spos, (a p : ℝ) * Real.log (p : ℝ)) -
      (∑ p ∈ Sneg, (-(a p : ℝ)) * Real.log (p : ℝ)) := by
    have hdisj : Disjoint Spos Sneg := by
      rw [Finset.disjoint_left]
      intro p hp1 hp2
      have h1 := (Finset.mem_filter.mp hp1).2
      have h2 := (Finset.mem_filter.mp hp2).2
      omega
    have hsub : Spos ∪ Sneg ⊆ S := by
      intro p hp
      rcases Finset.mem_union.mp hp with h | h
      · exact (Finset.mem_filter.mp h).1
      · exact (Finset.mem_filter.mp h).1
    have hzero : ∑ p ∈ S, (a p : ℝ) * Real.log (p : ℝ) =
        ∑ p ∈ Spos ∪ Sneg, (a p : ℝ) * Real.log (p : ℝ) := by
      symm
      apply Finset.sum_subset hsub
      intro p hpS hpU
      have hnotpos : ¬ (0 < a p) := fun h => hpU (Finset.mem_union_left _ (Finset.mem_filter.mpr ⟨hpS, h⟩))
      have hnotneg : ¬ (a p < 0) := fun h => hpU (Finset.mem_union_right _ (Finset.mem_filter.mpr ⟨hpS, h⟩))
      have ha0 : a p = 0 := by omega
      simp [ha0]
    rw [hzero, Finset.sum_union hdisj]
    have hneg_sum : ∑ p ∈ Sneg, (-(a p : ℝ)) * Real.log (p : ℝ) =
        - ∑ p ∈ Sneg, (a p : ℝ) * Real.log (p : ℝ) := by
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun p _ => by ring
    linarith
  have hlog_eq : Real.log (Npos : ℝ) = Real.log (Nneg : ℝ) := by
    linarith
  have hN_eq_real : (Npos : ℝ) = (Nneg : ℝ) := by
    have h1 : (0 : ℝ) < (Npos : ℝ) := Nat.cast_pos.mpr (prod_prime_pow_pos Spos hPpos epos)
    have h2 : (0 : ℝ) < (Nneg : ℝ) := Nat.cast_pos.mpr (prod_prime_pow_pos Sneg hPneg eneg)
    exact Real.log_injOn_pos h1 h2 hlog_eq
  have hN_eq : Npos = Nneg := Nat.cast_injective hN_eq_real
  intro p hpS
  have hfac := congrArg (fun n => n.factorization p) hN_eq
  dsimp only [Npos, Nneg] at hfac
  rw [factorization_prod_prime_pow Spos hPpos epos p (hP p hpS),
      factorization_prod_prime_pow Sneg hPneg eneg p (hP p hpS)] at hfac
  by_contra hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have hnotpos : p ∉ Spos := fun h => by have := (Finset.mem_filter.mp h).2; omega
    have hmemneg : p ∈ Sneg := Finset.mem_filter.mpr ⟨hpS, hlt⟩
    rw [if_neg hnotpos, if_pos hmemneg] at hfac
    dsimp only [eneg] at hfac
    omega
  · have hmempos : p ∈ Spos := Finset.mem_filter.mpr ⟨hpS, hgt⟩
    have hnotneg : p ∉ Sneg := fun h => by have := (Finset.mem_filter.mp h).2; omega
    rw [if_pos hmempos, if_neg hnotneg] at hfac
    dsimp only [epos] at hfac
    omega

/-- **Rational Linear Independence of Prime Logarithms (`ℚ`-Incommensurability):**
No nontrivial `ℚ`-linear combination of prime logarithms vanishes. -/
theorem prime_log_linear_independent_rat (S : Finset ℕ) (hP : ∀ p ∈ S, Nat.Prime p)
    (q : ℕ → ℚ) (hsum : ∑ p ∈ S, (q p : ℝ) * Real.log (p : ℝ) = 0) :
    ∀ p ∈ S, q p = 0 := by
  set D : ℕ := ∏ p ∈ S, (q p).den
  have hDpos : 0 < D := Finset.prod_pos fun p _ => (q p).pos
  have hDne : (D : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hDpos)
  -- For each p ∈ S, D * q p is an integer!
  set a : ℕ → ℤ := fun p => if p ∈ S then (q p).num * ((D / (q p).den : ℕ) : ℤ) else 0
  have ha_cast : ∀ p ∈ S, (a p : ℝ) = (D : ℝ) * (q p : ℝ) := by
    intro p hp
    have hdvd : (q p).den ∣ D := Finset.dvd_prod_of_mem (fun r => (q r).den) hp
    have hmul : (q p).den * (D / (q p).den) = D := Nat.mul_div_cancel' hdvd
    have hq_eq : (D : ℚ) * q p = ((q p).num * ((D / (q p).den : ℕ) : ℤ) : ℤ) := by
      have hden_ne : ((q p).den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt (q p).pos)
      have hq_def : q p = ((q p).num : ℚ) / ((q p).den : ℚ) := (Rat.num_div_den (q p)).symm
      have hmulQ : ((q p).den : ℚ) * ((D / (q p).den : ℕ) : ℚ) = (D : ℚ) := by exact_mod_cast hmul
      calc
        (D : ℚ) * q p = ((q p).den : ℚ) * ((D / (q p).den : ℕ) : ℚ) * (((q p).num : ℚ) / ((q p).den : ℚ)) := by
          rw [hmulQ, ← hq_def]
        _ = ((q p).num : ℚ) * ((D / (q p).den : ℕ) : ℚ) := by
          field_simp [hden_ne]
        _ = ((q p).num * ((D / (q p).den : ℕ) : ℤ) : ℤ) := by
          push_cast; rfl
    dsimp only [a]
    rw [if_pos hp]
    have hreal : ((D : ℚ) * q p : ℝ) = (((q p).num * ((D / (q p).den : ℕ) : ℤ) : ℤ) : ℝ) := by
      exact_mod_cast hq_eq
    simpa [Rat.cast_mul, Rat.cast_natCast] using hreal.symm
  have hsum_int : ∑ p ∈ S, (a p : ℝ) * Real.log (p : ℝ) = 0 := by
    have h1 : ∑ p ∈ S, (a p : ℝ) * Real.log (p : ℝ) =
        (D : ℝ) * ∑ p ∈ S, (q p : ℝ) * Real.log (p : ℝ) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun p hp => ?_
      rw [ha_cast p hp, mul_assoc]
    rw [h1, hsum, mul_zero]
  have ha0 := prime_log_linear_independent_int S hP a hsum_int
  intro p hp
  have h0 : (a p : ℝ) = 0 := by exact_mod_cast ha0 p hp
  rw [ha_cast p hp] at h0
  have hD_real_ne : (D : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hDpos)
  have hq0_real : (q p : ℝ) = 0 := (mul_eq_zero.mp h0).resolve_left hD_real_ne
  exact Rat.cast_eq_zero.mp hq0_real

end BerggrenZeta.PrimeChordIncommensurability
