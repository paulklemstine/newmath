import RationalScale.ConcreteArtin

/-!
# Fully explicit model instance: the unit-ideal partial zeta system

On any finite abelian group `G`, let `unitZeta G` be the coefficient system
with `ζ_0(1) = 1` and all other `ζ_k(n) = 0`.  This is the formal shadow of
a class group whose only ideal of norm `1` is the unit ideal and where the
partial zeta coefficient at `n = 1` is concentrated in the trivial class (for
example the completely split/trivial-unit toy model).

We prove directly that

```
idealPairQ (unitZeta G) = unitZeta G = idealPairR (unitZeta G) (unitZeta G),
```

i.e. the ideal-pair convolution hypothesis `hconv` of `FormalLSeries.lean` is
discharged for explicit data on every finite abelian group.  Consequently the
formal inverse theorems `formalL_recovery_all`, `formalP_recovered`, and
`formalP0_recovery` hold unconditionally for this model, including the
`C_2` and `C_3` class-group shapes (`ZMod 2`, `ZMod 3`).
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

/-- The elementary Dirichlet coefficient sequence `δ_{n=1}`. -/
def unitDelta : ℕ → ℂ := fun n => if n = 1 then 1 else 0

lemma unitDelta_zero : unitDelta 0 = 0 := by simp [unitDelta]
lemma unitDelta_one : unitDelta 1 = 1 := by simp [unitDelta]

lemma powScale_unitDelta {c : ℕ} (hc : 0 < c) :
    powScale c unitDelta = unitDelta := by
  funext n
  unfold powScale unitDelta
  by_cases h : ∃ m, m ^ c = n
  · rw [dif_pos h]
    have hchoose : Classical.choose h = 1 ↔ n = 1 := by
      constructor
      · intro h1
        have hs := Classical.choose_spec h
        rw [← hs, h1, one_pow]
      · intro hn
        have hs := Classical.choose_spec h
        have hpow : Classical.choose h ^ c = 1 ^ c := by rw [hs, hn, one_pow]
        exact Nat.pow_left_injective (Nat.pos_iff_ne_zero.mp hc) hpow
    by_cases hn : n = 1
    · rw [if_pos hn, if_pos (hchoose.mpr hn)]
    · rw [if_neg hn, if_neg (mt hchoose.mp hn)]
  · rw [dif_neg h]
    by_cases hn : n = 1
    · subst hn
      exact absurd ⟨1, by simp⟩ h
    · rw [if_neg hn]

lemma dirConv_unitDelta (n : ℕ) :
    dirConv unitDelta unitDelta n = unitDelta n := by
  by_cases hn : n = 0
  · subst hn
    simp [dirConv, unitDelta]
  · by_cases h1 : n = 1
    · subst n
      have hdiv : (1 : ℕ).divisors = {1} := by decide
      simp [dirConv, unitDelta, hdiv]
    · rw [show unitDelta n = 0 by simp [unitDelta, h1]]
      apply Finset.sum_eq_zero
      intro d hd
      by_cases hd1 : d = 1
      · subst d
        have hdiv : n / 1 = n := by simp
        rw [hdiv]
        simp [unitDelta, h1]
      · simp [unitDelta, hd1]

lemma dirConv_zero_left (f : ℕ → ℂ) (n : ℕ) :
    dirConv (fun _ => (0 : ℂ)) f n = 0 := by
  unfold dirConv
  simp

lemma dirConv_zero_right (f : ℕ → ℂ) (n : ℕ) :
    dirConv f (fun _ => (0 : ℂ)) n = 0 := by
  unfold dirConv
  simp

lemma powScale_zero_fun (c : ℕ) :
    powScale c (fun _ : ℕ => (0 : ℂ)) = fun _ => 0 := by
  funext n
  unfold powScale
  by_cases h : ∃ m, m ^ c = n <;> simp [h]

section Model

variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

/-- The unit-ideal coefficient model on a finite abelian group `G`:
`ζ_0(1) = 1` and all other coefficients vanish. -/
def unitZeta (G : Type*) [AddCommGroup G] [DecidableEq G] : G → ℕ → ℂ :=
  fun k n => if k = 0 ∧ n = 1 then 1 else 0

omit [Fintype G] in
lemma unitZeta_zero (n : ℕ) :
    unitZeta G 0 n = unitDelta n := by
  unfold unitZeta unitDelta
  by_cases hn : n = 1 <;> simp [hn]

omit [Fintype G] in
lemma unitZeta_zero_fun : unitZeta G 0 = unitDelta := by
  funext n
  exact unitZeta_zero n

omit [Fintype G] in
lemma unitZeta_of_ne_zero {k : G} (hk : k ≠ 0) :
    unitZeta G k = fun _ => 0 := by
  funext n
  simp [unitZeta, hk]

omit [Fintype G] in
lemma unitZeta_normalized : coeffNormalized (unitZeta G) := by
  constructor
  · simp [unitZeta]
  · intro k hk
    simp [unitZeta, hk]

omit [Fintype G] in
lemma unitZeta_zeroAtZero : coeffZeroAtZero (unitZeta G) := by
  intro k
  simp [unitZeta]

omit [Fintype G] in
lemma unitZeta_idealPairQ :
    idealPairQ (unitZeta G) = unitZeta G := by
  funext k n
  by_cases hk : k = 0
  · subst hk
    show dirConv (powScale 3 (unitZeta G 0)) (unitZeta G 0) n = unitZeta G 0 n
    rw [unitZeta_zero_fun, powScale_unitDelta (by norm_num),
      dirConv_unitDelta]
  · rw [show idealPairQ (unitZeta G) k n = 0 from by
      unfold idealPairQ
      rw [unitZeta_of_ne_zero hk, powScale_zero_fun, dirConv_zero_left]]
    simp [unitZeta, hk]

lemma unitZeta_idealPairR :
    idealPairR (unitZeta G) (unitZeta G) = unitZeta G := by
  funext k n
  unfold idealPairR
  by_cases hk : k = 0
  · subst hk
    rw [Finset.sum_eq_single (0 : G)]
    · rw [sub_zero, unitZeta_zero_fun,
        powScale_unitDelta (by norm_num), dirConv_unitDelta]
    · intro l _ hl
      rw [unitZeta_of_ne_zero hl, powScale_zero_fun]
      exact dirConv_zero_left _ n
    · intro h
      exact (h (Finset.mem_univ 0)).elim
  · rw [show unitZeta G k n = 0 by simp [unitZeta, hk]]
    apply Finset.sum_eq_zero
    intro l _
    by_cases hl : l = 0
    · subst hl
      have hkl : k - 0 ≠ 0 := by simpa using hk
      rw [unitZeta_of_ne_zero hkl]
      exact dirConv_zero_right _ n
    · rw [unitZeta_of_ne_zero hl, powScale_zero_fun]
      exact dirConv_zero_left _ n

/-- The arithmetic ideal-pair convolution hypothesis is discharged for the
explicit unit-ideal model. -/
theorem unitZeta_idealPair_convolution :
    ∀ k, idealPairQ (unitZeta G) k = idealPairR (unitZeta G) (unitZeta G) k := by
  intro k
  rw [unitZeta_idealPairQ, unitZeta_idealPairR]

/-- Unconditional formal `L`-recovery for the explicit unit model. -/
theorem unitZeta_formalL_recovery (χ : AddChar G ℂ) (m : ℕ) :
    formalLhat (unitZeta G) χ m =
      dirQuot (formalQhat (unitZeta G) χ)
        (formalPhat (unitZeta G) χ) (m ^ 4) :=
  formalL_recovery_all (unitZeta G) (unitZeta G)
    unitZeta_idealPair_convolution unitZeta_normalized unitZeta_zeroAtZero χ m

/-- Unconditional `P_0` recovery for the explicit unit model. -/
theorem unitZeta_formalP0_recovery {n : ℕ} (hn : n ≠ 0) :
    unitZeta G 0 n = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ,
        dirQuot (formalQhat (unitZeta G) χ)
          (powScale 4 (formalLhat (unitZeta G) χ)) n :=
  formalP0_recovery (unitZeta G) (unitZeta G) unitZeta_idealPair_convolution
    unitZeta_normalized hn

end Model

/-- Explicit `C_2` class-group model theorem: the unit-ideal model on `ZMod 2`
satisfies the ideal-pair convolution identity and the formal inverse formula. -/
theorem c2_unitZeta_formalL_recovery (χ : AddChar (ZMod 2) ℂ) (m : ℕ) :
    formalLhat (unitZeta (ZMod 2)) χ m =
      dirQuot (formalQhat (unitZeta (ZMod 2)) χ)
        (formalPhat (unitZeta (ZMod 2)) χ) (m ^ 4) :=
  unitZeta_formalL_recovery χ m

/-- Explicit `C_3` class-group model theorem. -/
theorem c3_unitZeta_formalL_recovery (χ : AddChar (ZMod 3) ℂ) (m : ℕ) :
    formalLhat (unitZeta (ZMod 3)) χ m =
      dirQuot (formalQhat (unitZeta (ZMod 3)) χ)
        (formalPhat (unitZeta (ZMod 3)) χ) (m ^ 4) :=
  unitZeta_formalL_recovery χ m

end

end RationalScale
