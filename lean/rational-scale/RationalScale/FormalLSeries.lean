import RationalScale.FormalDirichlet

/-!
# Formal class-group L-series: factorisation and inversion

On a finite abelian group `G` (the ideal class group, written additively),
let `zeta : G → ℕ → ℂ` be the coefficients of the partial zeta functions
`ζ_k(s) = ∑_{I, [I]=k} N(I)^{-s}` and `P : G → ℕ → ℂ` the coefficients of the
coprime ideal-pair series.  `NumberFieldClassGroup.lean` proved that the
ideal-pair convolution

```
Q_k = ζ_k(3s) ζ_k(s) = ∑_l ζ_l(4s) P_{k-l}
```

is equivalent, after twisting by every class-group character `χ`, to

```
Q̂(χ; s) = L(4s, χ) P̂(χ; s),
```

where `L(s, χ) = ∑_k χ(k) ζ_k(s)`.

Using the formal Dirichlet quotient of `FormalDirichlet.lean`, this file
derives the formal inverse identity

```
L(s, χ) = Q̂(χ; s/4) / P̂(χ; s/4)
```

coefficient-by-coefficient:

* `formalL_factorization`: `Q̂(χ) = P̂(χ) * L(χ; 4·)`;
* `formalL_recovered`: `powScale 4 (Lhat χ) = Q̂(χ) / P̂(χ)` on positive
  coefficients (hence `Lhat χ m = (Q̂(χ) / P̂(χ)) (m^4)`);
* `formalL_unique`: any sequence whose `4`-scaled version solves the
  convolution equation is `Lhat χ`;
* `formalP_recovered`: conversely `P̂(χ) = Q̂(χ) / L(χ; 4·)`;
* `formalP0_recovery`: the class-`0` primitive series is recovered from the
  partial zeta coefficients alone by
  `P_0(n) = |G|⁻¹ ∑_χ (Q̂(χ) / Lhat(χ; 4·))(n)`.

The normalisation hypotheses (`*_normalized`, i.e. coefficient `1` at `n = 1`
is concentrated on the identity class, and coefficient `0` at `n = 0`) are the
formal shadows of "the unit ideal is principal of norm `1`"; the arithmetic
gcd decomposition producing `Q = ∑_l ζ_l(4s) P_{k-l}` remains the explicit
input hypothesis `hconv`, exactly as in `NumberFieldClassGroup.lean`.
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

variable {G : Type*} [AddCommGroup G] [Fintype G]

/-- Coefficient sequence of the unramified class-group L-series
`L(s, χ) = ∑_k χ(k) ζ_k(s)`. -/
def formalLhat (zeta : G → ℕ → ℂ) (χ : AddChar G ℂ) : ℕ → ℂ :=
  twisted zeta χ

/-- Twisted all-pair series `Q̂(χ; s)`. -/
def formalQhat (zeta : G → ℕ → ℂ) (χ : AddChar G ℂ) : ℕ → ℂ :=
  twisted (idealPairQ zeta) χ

/-- Twisted primitive-pair series `P̂(χ; s)`. -/
def formalPhat (P : G → ℕ → ℂ) (χ : AddChar G ℂ) : ℕ → ℂ :=
  twisted P χ

/-- Coefficient normalisation at `n = 1`: the norm-`1` ideal is the unit ideal
in the trivial class (and no other ideal has norm `1`). -/
def coeffNormalized (a : G → ℕ → ℂ) : Prop :=
  a 0 1 = 1 ∧ ∀ k : G, k ≠ 0 → a k 1 = 0

/-- Vanishing of the "constant coefficient" at `n = 0`: there are no
nonzero ideals (or pairs) of norm/weight `0`. -/
def coeffZeroAtZero (a : G → ℕ → ℂ) : Prop :=
  ∀ k : G, a k 0 = 0

lemma twisted_one_of_normalized {a : G → ℕ → ℂ} (ha : coeffNormalized a)
    (χ : AddChar G ℂ) : twisted a χ 1 = 1 := by
  classical
  rcases ha with ⟨h0, hne⟩
  unfold twisted
  rw [Finset.sum_eq_single 0]
  · rw [h0, mul_one, AddChar.map_zero_eq_one]
  · intro k _ hk
    rw [hne k hk, mul_zero]
  · intro h
    exact (h (Finset.mem_univ 0)).elim

lemma twisted_zero_of_zeroAtZero {a : G → ℕ → ℂ} (ha : coeffZeroAtZero a)
    (χ : AddChar G ℂ) : twisted a χ 0 = 0 := by
  unfold twisted
  apply Finset.sum_eq_zero
  intro k _
  rw [ha k, mul_zero]

omit [AddCommGroup G] [Fintype G] in
lemma idealPairQ_zero (zeta : G → ℕ → ℂ) (k : G) :
    idealPairQ zeta k 0 = 0 := by
  simp [idealPairQ, dirConv_zero]

lemma idealPairR_zero (zeta P : G → ℕ → ℂ) (k : G) :
    idealPairR zeta P k 0 = 0 := by
  unfold idealPairR
  apply Finset.sum_eq_zero
  intro l _
  rw [dirConv_zero]

lemma formalQhat_zero (zeta : G → ℕ → ℂ) (χ : AddChar G ℂ) :
    formalQhat zeta χ 0 = 0 := by
  unfold formalQhat twisted
  apply Finset.sum_eq_zero
  intro k _
  rw [idealPairQ_zero]
  simp

lemma formalPhat_zero {P : G → ℕ → ℂ} (hP0 : coeffZeroAtZero P)
    (χ : AddChar G ℂ) : formalPhat P χ 0 = 0 := by
  exact twisted_zero_of_zeroAtZero hP0 χ

lemma formalLhat_zero {zeta : G → ℕ → ℂ} (hz0 : coeffZeroAtZero zeta)
    (χ : AddChar G ℂ) : formalLhat zeta χ 0 = 0 := by
  exact twisted_zero_of_zeroAtZero hz0 χ

/-- The character-twisted ideal-pair factorisation:
`Q̂(χ) = P̂(χ) * Lhat(χ; 4·)`. -/
theorem formalL_factorization (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (χ : AddChar G ℂ) :
    dirConv (powScale 4 (formalLhat zeta χ)) (formalPhat P χ) =
      formalQhat zeta χ := by
  funext n
  have hEq : idealPairQ zeta = idealPairR zeta P := funext hconv
  have htw := idealPairQ_twisted_factorization zeta P hconv χ n
  -- `idealPairQ_twisted_factorization` has `twisted (idealPairQ)` on the left
  -- and `dirConv (powScale 4 (twisted zeta χ)) (twisted P χ)` on the right
  have hQ : formalQhat zeta χ n =
      dirConv (powScale 4 (formalLhat zeta χ)) (formalPhat P χ) n := by
    unfold formalQhat formalLhat formalPhat
    exact htw
  exact hQ.symm

/-- The formal inverse formula for `Lhat`: `L(χ)` is the formal quotient
`Q̂(χ) / P̂(χ)`, pulled back along `s ↦ 4s`. -/
theorem formalL_recovered (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hP1 : coeffNormalized P)
    (χ : AddChar G ℂ) :
    ∀ {n : ℕ}, n ≠ 0 →
      powScale 4 (formalLhat zeta χ) n =
        dirQuot (formalQhat zeta χ) (formalPhat P χ) n := by
  have hPhat1 : formalPhat P χ 1 = 1 := twisted_one_of_normalized hP1 χ
  have hg : formalPhat P χ 1 ≠ 0 := by rw [hPhat1]; norm_num
  have hfac := formalL_factorization zeta P hconv χ
  intro n hn
  apply dirQuot_unique_apply (formalQhat zeta χ) (formalPhat P χ)
    (powScale 4 (formalLhat zeta χ)) hg ?_ hn
  intro m hm
  have hmfun := congrFun hfac m
  rw [dirConv_comm]
  exact hmfun

/-- Evaluation at fourth powers: the recovered `L` coefficient is read off at
`n = m^4` from the quotient of numerator and denominator series. -/
theorem formalL_recovery_at_pow (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hP1 : coeffNormalized P)
    (χ : AddChar G ℂ) (m : ℕ) (hm : m ≠ 0) :
    formalLhat zeta χ m =
      dirQuot (formalQhat zeta χ) (formalPhat P χ) (m ^ 4) := by
  have hrec := formalL_recovered zeta P hconv hP1 χ
    (n := m ^ 4) (by positivity)
  have hp := powScale_apply_pow (c := 4) (by norm_num) (formalLhat zeta χ) m
  rw [← hp, hrec]

/-- All-coefficients version when the coefficient at `0` vanishes. -/
theorem formalL_recovery_all (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hP1 : coeffNormalized P) (hz0 : coeffZeroAtZero zeta)
    (χ : AddChar G ℂ) (m : ℕ) :
    formalLhat zeta χ m =
      dirQuot (formalQhat zeta χ) (formalPhat P χ) (m ^ 4) := by
  by_cases hm : m = 0
  · subst hm
    rw [formalLhat_zero hz0 χ]
    have hquot0 : dirQuot (formalQhat zeta χ) (formalPhat P χ) (0 ^ 4) = 0 := by
      simp [dirQuot_zero]
    rw [hquot0]
  · exact formalL_recovery_at_pow zeta P hconv hP1 χ m hm

/-- Uniqueness of the recovered `L` coefficient: any sequence whose `4`-scaled
version satisfies the character-twisted convolution equation agrees with
`Lhat` on positive coefficients. -/
theorem formalL_unique (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hP1 : coeffNormalized P)
    (χ : AddChar G ℂ) (M : ℕ → ℂ)
    (hM : ∀ {n : ℕ}, n ≠ 0 →
      dirConv (formalPhat P χ) (powScale 4 M) n = formalQhat zeta χ n)
    {n : ℕ} (hn : n ≠ 0) :
    powScale 4 M n = powScale 4 (formalLhat zeta χ) n := by
  have hPhat1 : formalPhat P χ 1 = 1 := twisted_one_of_normalized hP1 χ
  have hg : formalPhat P χ 1 ≠ 0 := by rw [hPhat1]; norm_num
  have hrec := formalL_recovered zeta P hconv hP1 χ hn
  have huniq := dirQuot_unique_apply (formalQhat zeta χ) (formalPhat P χ)
    (powScale 4 M) hg hM hn
  rw [huniq, hrec]

/-- Converse recovery of the twisted primitive series
`P̂(χ) = Q̂(χ) / Lhat(χ; 4·)` from the partial zeta coefficients. -/
theorem formalP_recovered (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hznorm : coeffNormalized zeta)
    (χ : AddChar G ℂ) :
    ∀ {n : ℕ}, n ≠ 0 →
      formalPhat P χ n =
        dirQuot (formalQhat zeta χ) (powScale 4 (formalLhat zeta χ)) n := by
  have hL1 : formalLhat zeta χ 1 = 1 := twisted_one_of_normalized hznorm χ
  have hp1 : powScale 4 (formalLhat zeta χ) 1 = 1 := by
    have := powScale_apply_pow (c := 4) (by norm_num) (formalLhat zeta χ) 1
    norm_num at this
    rw [this, hL1]
  have hg : powScale 4 (formalLhat zeta χ) 1 ≠ 0 := by rw [hp1]; norm_num
  have hfac := formalL_factorization zeta P hconv χ
  intro n hn
  apply dirQuot_unique_apply (formalQhat zeta χ)
    (powScale 4 (formalLhat zeta χ)) (formalPhat P χ) hg ?_ hn
  intro m _hm
  have hmfun := congrFun hfac m
  -- `hfac` is `dirConv (powScale 4 Lhat) (formalPhat P) = formalQhat`
  -- we need `dirConv (powScale 4 Lhat) (formalPhat P) m = formalQhat m`
  exact hmfun

/-- The class-`0` primitive series recovered from the partial zeta
coefficients alone:
```
P_0(n) = |G|⁻¹ ∑_χ ( Q̂(χ) / Lhat(χ; 4·) )(n).
```
-/
theorem formalP0_recovery (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hznorm : coeffNormalized zeta)
    {n : ℕ} (hn : n ≠ 0) :
    P 0 n = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ,
        dirQuot (formalQhat zeta χ) (powScale 4 (formalLhat zeta χ)) n := by
  classical
  have havg : P 0 n =
      (Fintype.card G : ℂ)⁻¹ *
        ∑ χ : AddChar G ℂ, twisted P χ n := by
    have hinv := fourier_inversion (fun k : G => P k n) 0
    -- `fourier (fun k => P k n) χ = twisted P χ n`
    have hfourier : ∀ χ : AddChar G ℂ,
        fourier (fun k : G => P k n) χ = twisted P χ n := by
      intro χ
      rfl
    simpa [hfourier, sub_zero, AddChar.map_zero_eq_one] using hinv
  rw [havg]
  congr 1
  apply Finset.sum_congr rfl
  intro χ _
  simpa [formalPhat] using formalP_recovered zeta P hconv hznorm χ hn

end

end RationalScale
