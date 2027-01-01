import Mathlib.NumberTheory.Divisors
import Mathlib.NumberTheory.ArithmeticFunction.Defs
import RationalScale.NumberFieldClassGroup

/-!
# Formal Dirichlet-series algebra: identity, inverse, and quotient

`NumberFieldClassGroup.lean` introduced `dirConv` (Dirichlet convolution) and
`powScale c` (the coefficient pullback of `s ↦ c s`) and proved the
character-twisted ideal-pair convolution theorem.  To turn the factorisation

```
Q̂(χ; s) = L(4s, χ) · P̂(χ; s)
```

into the formal inverse formula

```
L(s, χ) = Q̂(χ; s/4) / P̂(χ; s/4),
```

we need the algebra of formal Dirichlet series on coefficient sequences
`ℕ → ℂ`.  (`dirConv` at `n = 0` is always `0` because a Dirichlet series has
no constant value at exponent `0`; all statements below are therefore either
global identities that respect this convention or pointwise identities at
positive `n`.)

* `dirOne` is the unit `1` (coefficient `1` at `n = 1`, `0` elsewhere);
* `dirConv_one_left` / `dirConv_one_right` show `dirOne` is a two-sided identity
  for sequences vanishing at `0`, with positive-`n` versions for all sequences;
* `dirConv_comm` and `dirConv_assoc` are inherited from Mathlib's
  `ArithmeticFunction ℂ` Dirichlet ring;
* `dirInv g` is the explicit recursive Dirichlet inverse of `g` whenever
  `g 1 ≠ 0`; we prove `dirConv g (dirInv g) = dirOne` and the symmetric law;
* `dirQuot f g := dirConv f (dirInv g)` is the formal quotient `f / g`;
* `dirConv_dirQuot_apply` and `dirQuot_unique_apply` give the quotient
  equation and uniqueness on positive coefficients;
* `powScale_injective` shows that the pullback `s ↦ c s` (`c > 0`) is injective
  on coefficient sequences, the formal meaning of recovering `L` from `L(c s)`.

No convergence, Euler products, or analytic continuation is asserted here:
these are formal coefficient identities.
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

/-- The identity coefficient sequence for Dirichlet convolution: `1` at `n = 1`. -/
def dirOne : ℕ → ℂ := fun n => if n = 1 then 1 else 0

lemma dirOne_apply_one : dirOne 1 = 1 := by simp [dirOne]

lemma dirOne_apply_ne {n : ℕ} (hn : n ≠ 1) : dirOne n = 0 := by simp [dirOne, hn]

lemma dirOne_apply_zero : dirOne 0 = 0 := by simp [dirOne]

lemma dirConv_zero (f g : ℕ → ℂ) : dirConv f g 0 = 0 := by
  simp [dirConv]

/-- Convert a sequence to a Mathlib `ArithmeticFunction` by forcing value `0`
at `n = 0`. -/
def toArith (f : ℕ → ℂ) : ArithmeticFunction ℂ where
  toFun n := if n = 0 then 0 else f n
  map_zero' := rfl

lemma toArith_apply_of_ne {f : ℕ → ℂ} {n : ℕ} (hn : n ≠ 0) :
    toArith f n = f n := by
  simp [toArith, hn]

/-- Convert `dirConv` into the symmetric antidiagonal form. -/
lemma dirConv_eq_antidiagonal (f g : ℕ → ℂ) (n : ℕ) :
    dirConv f g n =
      ∑ p ∈ n.divisorsAntidiagonal, f p.1 * g p.2 := by
  by_cases hn : n = 0
  · subst hn
    simp [dirConv]
  · unfold dirConv
    refine Finset.sum_bij (fun d _ => (d, n / d)) ?_ ?_ ?_ ?_
    · intro d hd
      rw [Nat.prodMk_mem_divisorsAntidiag hn]
      exact Nat.mul_div_cancel' (Nat.dvd_of_mem_divisors hd)
    · intro d₁ _ d₂ _ h
      exact congrArg Prod.fst h
    · intro p hp
      have hp1div : p.1 ∈ n.divisors := Nat.fst_mem_divisors_of_mem_antidiagonal hp
      refine ⟨p.1, hp1div, ?_⟩
      have hprod : p.1 * p.2 = n := by
        exact (Nat.mem_divisorsAntidiagonal.mp hp).1
      have hmul : n = p.1 * p.2 := hprod.symm
      apply Prod.ext
      · rfl
      · dsimp only
        rw [hmul, Nat.mul_div_cancel_left _ (Nat.pos_of_mem_divisors hp1div)]
    · intro d _
      rfl

/-- `dirConv` agrees with multiplication in Mathlib's Dirichlet ring
`ArithmeticFunction ℂ`. -/
lemma dirConv_eq_toArith_mul (f g : ℕ → ℂ) (n : ℕ) :
    dirConv f g n = (toArith f * toArith g) n := by
  by_cases hn : n = 0
  · subst hn
    simp [dirConv, toArith]
  · rw [dirConv_eq_antidiagonal f g n, ArithmeticFunction.mul_apply]
    apply Finset.sum_congr rfl
    intro p hp
    have hp' := (Nat.mem_divisorsAntidiagonal.mp hp)
    have hprod : p.1 * p.2 ≠ 0 := by rw [hp'.1]; exact hn
    have hp1 : p.1 ≠ 0 := (Nat.mul_ne_zero_iff.mp hprod).1
    have hp2 : p.2 ≠ 0 := (Nat.mul_ne_zero_iff.mp hprod).2
    rw [toArith_apply_of_ne hp1, toArith_apply_of_ne hp2]

lemma toArith_dirConv (f g : ℕ → ℂ) :
    toArith (dirConv f g) = toArith f * toArith g := by
  ext n
  by_cases hn : n = 0
  · subst hn
    simp [toArith]
  · rw [toArith_apply_of_ne hn, dirConv_eq_toArith_mul]

lemma dirConv_comm (f g : ℕ → ℂ) : dirConv f g = dirConv g f := by
  funext n
  rw [dirConv_eq_toArith_mul f g n, dirConv_eq_toArith_mul g f n, mul_comm]

lemma dirConv_assoc (f g h : ℕ → ℂ) :
    dirConv (dirConv f g) h = dirConv f (dirConv g h) := by
  funext n
  rw [dirConv_eq_toArith_mul (dirConv f g) h n,
    dirConv_eq_toArith_mul f (dirConv g h) n]
  rw [toArith_dirConv f g, toArith_dirConv g h, mul_assoc]

lemma dirConv_one_left_apply (f : ℕ → ℂ) {n : ℕ} (hn : n ≠ 0) :
    dirConv dirOne f n = f n := by
  unfold dirConv
  have h1 : (1 : ℕ) ∈ n.divisors := Nat.one_mem_divisors.mpr hn
  rw [Finset.sum_eq_single 1]
  · simp [dirOne]
  · intro d _ hd
    simp [dirOne, hd]
  · intro h
    exact (h h1).elim

lemma dirConv_one_right_apply (f : ℕ → ℂ) {n : ℕ} (hn : n ≠ 0) :
    dirConv f dirOne n = f n := by
  unfold dirConv
  have hmem : n ∈ n.divisors := Nat.mem_divisors_self n hn
  rw [Finset.sum_eq_single n]
  · simp [dirOne, Nat.div_self (Nat.pos_of_ne_zero hn)]
  · intro d hd hdn
    have hne : n / d ≠ 1 := by
      intro h
      have hdvd : d ∣ n := Nat.dvd_of_mem_divisors hd
      have hle : n ≤ d := by
        rw [← Nat.mul_one d, ← h, Nat.mul_div_cancel' hdvd]
      have hdle : d ≤ n := Nat.le_of_dvd (Nat.pos_of_ne_zero hn) hdvd
      exact hdn (le_antisymm hdle hle)
    simp [dirOne, hne]
  · intro h
    exact (h hmem).elim

lemma dirConv_one_left (f : ℕ → ℂ) (hf0 : f 0 = 0) :
    dirConv dirOne f = f := by
  funext n
  by_cases hn : n = 0
  · subst hn
    simp [dirConv_zero, hf0]
  · exact dirConv_one_left_apply f hn

lemma dirConv_one_right (f : ℕ → ℂ) (hf0 : f 0 = 0) :
    dirConv f dirOne = f := by
  funext n
  by_cases hn : n = 0
  · subst hn
    simp [dirConv_zero, hf0]
  · exact dirConv_one_right_apply f hn

lemma nat_strongRecOn_beta {motive : ℕ → Sort*} (n : ℕ)
    (f : ∀ n, (∀ m, m < n → motive m) → motive n) :
    Nat.strongRecOn n f = f n (fun m _ => Nat.strongRecOn m f) := by
  unfold Nat.strongRecOn
  exact WellFounded.fix_eq _ _ _

/-- The explicit Dirichlet inverse of `g` when `g 1 ≠ 0`.  At `n ≥ 2` we
solve `g 1 * h n + ∑_{d ∣ n, d ≠ 1} g d * h (n/d) = 0` recursively, which
terminates because `n / d < n` for `d > 1`. -/
def dirInv (g : ℕ → ℂ) (n : ℕ) : ℂ :=
  Nat.strongRecOn n fun n rec =>
    if h0 : n = 0 then 0
    else if h1 : n = 1 then (g 1)⁻¹
    else
      -(g 1)⁻¹ * ∑ d ∈ n.divisors,
        if hd1 : d = 1 then 0
        else if hdiv : d ∣ n then
          g d * rec (n / d) (by
            have hnpos : 0 < n := Nat.pos_of_ne_zero h0
            have hdpos : 0 < d := Nat.pos_of_dvd_of_pos hdiv hnpos
            have hdgt : 1 < d := by omega
            exact Nat.div_lt_self hnpos hdgt)
        else 0

lemma dirInv_eq (g : ℕ → ℂ) (n : ℕ) :
    dirInv g n =
      if _h0 : n = 0 then 0
      else if _h1 : n = 1 then (g 1)⁻¹
      else
        -(g 1)⁻¹ * ∑ d ∈ n.divisors,
          if d = 1 then 0
          else if d ∣ n then g d * dirInv g (n / d) else 0 := by
  rw [dirInv, nat_strongRecOn_beta]
  rfl

lemma dirInv_zero (g : ℕ → ℂ) : dirInv g 0 = 0 := by
  rw [dirInv_eq]
  simp

lemma dirInv_one (g : ℕ → ℂ) : dirInv g 1 = (g 1)⁻¹ := by
  rw [dirInv_eq]
  simp

lemma dirInv_eq_of_gt_one (g : ℕ → ℂ) {n : ℕ} (hn : 1 < n) :
    dirInv g n =
      -(g 1)⁻¹ * ∑ d ∈ n.divisors,
        if d = 1 then 0
        else if d ∣ n then g d * dirInv g (n / d) else 0 := by
  have h0 : n ≠ 0 := by omega
  have h1 : n ≠ 1 := by omega
  rw [dirInv_eq]
  simp only [h0, h1, ↓reduceDIte]

/-- Splitting off the `d = 1` term of `dirConv g h n` for `n > 0`. -/
lemma dirConv_eq_mul_add_sum (g h : ℕ → ℂ) {n : ℕ} (hn : n ≠ 0) :
    dirConv g h n =
      g 1 * h n + ∑ d ∈ n.divisors.erase 1, g d * h (n / d) := by
  unfold dirConv
  have h1 : (1 : ℕ) ∈ n.divisors := Nat.one_mem_divisors.mpr hn
  rw [← Finset.add_sum_erase _ _ h1]
  simp

lemma sum_erase_one_eq_sum_ite (f : ℕ → ℂ) {n : ℕ} :
    (∑ d ∈ n.divisors.erase 1, f d) =
      ∑ d ∈ n.divisors, if d = 1 then 0 else f d := by
  by_cases hn : n = 0
  · subst hn
    simp
  · have h1 : (1 : ℕ) ∈ n.divisors := Nat.one_mem_divisors.mpr hn
    rw [← Finset.add_sum_erase n.divisors (fun d => if d = 1 then 0 else f d) h1]
    simp only [↓reduceIte, zero_add]
    apply Finset.sum_congr rfl
    intro d hd
    have hdne : d ≠ 1 := (Finset.mem_erase.mp hd).1
    simp [hdne]

/-- Left inverse law: `g * dirInv g = 1` whenever `g 1 ≠ 0`. -/
theorem dirConv_dirInv (g : ℕ → ℂ) (hg : g 1 ≠ 0) :
    dirConv g (dirInv g) = dirOne := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
  rcases n with _ | _ | m
  · -- n = 0
    simp [dirConv_zero, dirOne]
  · -- n = 1
    have h1 : (1 : ℕ).divisors = {1} := by decide
    simp [dirConv, dirOne, dirInv_one, h1, hg]
  · -- n = m + 2 ≥ 2
    set N := m + 2 with hNdef
    have hNpos : N ≠ 0 := by omega
    have hNgt : 1 < N := by omega
    have hstep := dirInv_eq_of_gt_one g hNgt
    have hsum_eq :
        (∑ d ∈ N.divisors,
          if d = 1 then 0
          else if d ∣ N then g d * dirInv g (N / d) else 0)
          = ∑ d ∈ N.divisors, if d = 1 then 0
              else g d * dirInv g (N / d) := by
      apply Finset.sum_congr rfl
      intro d hd
      by_cases hd1 : d = 1
      · simp [hd1]
      · have hdiv : d ∣ N := Nat.dvd_of_mem_divisors hd
        simp [hd1, hdiv]
    set S := ∑ d ∈ N.divisors, if d = 1 then 0 else g d * dirInv g (N / d)
    have hstepN : dirInv g N = -(g 1)⁻¹ * S := by
      rw [hstep, hsum_eq]
    rw [dirConv_eq_mul_add_sum g (dirInv g) hNpos]
    rw [sum_erase_one_eq_sum_ite (fun d => g d * dirInv g (N / d))]
    rw [hstepN]
    have hcancel : g 1 * (-(g 1)⁻¹ * S) + S = 0 := by
      have hneg : -(g 1)⁻¹ * S = -((g 1)⁻¹ * S) := by rw [neg_mul]
      rw [hneg, mul_neg, ← mul_assoc, mul_inv_cancel₀ hg, one_mul, neg_add_cancel]
    rw [hcancel]
    simp [dirOne, show N ≠ 1 by omega]

/-- Right inverse law, derived from commutativity. -/
theorem dirInv_dirConv (g : ℕ → ℂ) (hg : g 1 ≠ 0) :
    dirConv (dirInv g) g = dirOne := by
  rw [dirConv_comm]
  exact dirConv_dirInv g hg

/-- Formal quotient of Dirichlet coefficient sequences. -/
def dirQuot (f g : ℕ → ℂ) : ℕ → ℂ := dirConv f (dirInv g)

lemma dirConv_congr_pos_left {f f' g : ℕ → ℂ}
    (h : ∀ m ≠ 0, f m = f' m) (n : ℕ) :
    dirConv f g n = dirConv f' g n := by
  unfold dirConv
  apply Finset.sum_congr rfl
  intro d hd
  have hd0 : d ≠ 0 := Nat.pos_of_mem_divisors hd |>.ne'
  rw [h d hd0]

lemma dirConv_congr_pos_right {f g g' : ℕ → ℂ}
    (h : ∀ m ≠ 0, g m = g' m) (n : ℕ) :
    dirConv f g n = dirConv f g' n := by
  unfold dirConv
  apply Finset.sum_congr rfl
  intro d hd
  by_cases hn : n = 0
  · subst hn
    simp at hd
  · have hdvd : d ∣ n := Nat.dvd_of_mem_divisors hd
    have hdivpos : 0 < n / d := Nat.div_pos (Nat.le_of_dvd (Nat.pos_of_ne_zero hn) hdvd)
      (Nat.pos_of_mem_divisors hd)
    rw [h (n / d) hdivpos.ne']

lemma dirConv_dirQuot_apply (f g : ℕ → ℂ) (hg : g 1 ≠ 0)
    {n : ℕ} (hn : n ≠ 0) :
    dirConv g (dirQuot f g) n = f n := by
  unfold dirQuot
  calc
    dirConv g (dirConv f (dirInv g)) n
        = dirConv (dirConv g f) (dirInv g) n := by rw [dirConv_assoc]
    _ = dirConv (dirConv f g) (dirInv g) n := by rw [dirConv_comm g f]
    _ = dirConv f (dirConv g (dirInv g)) n := by rw [dirConv_assoc]
    _ = dirConv f dirOne n := by rw [dirConv_dirInv g hg]
    _ = f n := dirConv_one_right_apply f hn

lemma dirConv_dirQuot (f g : ℕ → ℂ) (hg : g 1 ≠ 0) (hf0 : f 0 = 0) :
    dirConv g (dirQuot f g) = f := by
  funext n
  by_cases hn : n = 0
  · subst hn
    simp [dirConv_zero, hf0]
  · exact dirConv_dirQuot_apply f g hg hn

lemma dirConv_dirQuot' (f g : ℕ → ℂ) (hg : g 1 ≠ 0) (hf0 : f 0 = 0) :
    dirConv (dirQuot f g) g = f := by
  rw [dirConv_comm]
  exact dirConv_dirQuot f g hg hf0

lemma dirQuot_zero (f g : ℕ → ℂ) : dirQuot f g 0 = 0 := by
  simp [dirQuot, dirConv_zero]

/-- Uniqueness of the formal quotient on positive coefficients: if `g 1 ≠ 0`
and `g * h = f` at every positive `n`, then `h = f / g` there. -/
theorem dirQuot_unique_apply (f g h : ℕ → ℂ) (hg : g 1 ≠ 0)
    (hh : ∀ {n}, n ≠ 0 → dirConv g h n = f n)
    {n : ℕ} (hn : n ≠ 0) :
    h n = dirQuot f g n := by
  calc
    h n = dirConv dirOne h n := (dirConv_one_left_apply h hn).symm
    _ = dirConv (dirConv (dirInv g) g) h n := by rw [dirInv_dirConv g hg]
    _ = dirConv (dirInv g) (dirConv g h) n := by rw [dirConv_assoc]
    _ = dirConv (dirInv g) f n := by
          apply dirConv_congr_pos_right ?_ n
          intro m hm
          exact hh hm
    _ = dirConv f (dirInv g) n := by rw [dirConv_comm]
    _ = dirQuot f g n := rfl

/-- `powScale c` is injective on coefficient sequences for `c > 0`. -/
theorem powScale_injective {c : ℕ} (hc : 0 < c) :
    Function.Injective (powScale c : (ℕ → ℂ) → (ℕ → ℂ)) := by
  intro f g h
  funext m
  have := congrFun h (m ^ c)
  rwa [powScale_apply_pow hc f m, powScale_apply_pow hc g m] at this

end

end RationalScale
