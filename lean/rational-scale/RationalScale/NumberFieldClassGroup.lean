import RationalScale.GroupRingGeneral

/-!
# Number-field ideal-pair algebra on a finite class group

This file formalizes, at the level of formal Dirichlet coefficients, the
class-group convolution identity behind the Round-17 number-field ideal-pair
theorem:
```
Q_k(s) = ζ_k(3s) ζ_k(s) = ∑_{l ∈ Cl(K)} ζ_l(4s) P_{k-l}(s).
```

The arithmetic/analytic input is deliberately separated from the algebra:

* `zeta : G → ℕ → ℂ` is an arbitrary collection of Dirichlet coefficient
  sequences indexed by the finite abelian group `G`; `zeta k n` is the
  coefficient of `N^{-s}` in the partial zeta `ζ_k(s)`.
* `powScale c f` encodes the coefficient sequence of `f(c s)`:
  `(powScale c f) (m^c) = f m` (and `0` off `c`-th powers).
* `dirConv` is Dirichlet convolution of coefficient sequences, representing
  multiplication of Dirichlet series.
* `idealPairQ` encodes `ζ_k(3s) ζ_k(s)`.
* `idealPairR` encodes `∑_l ζ_l(4s) P_{k-l}(s)`.

We prove the exact character factorization
```
∑_k χ(k) Q_k(n) = ∑_{d e = n} (∑_l χ(l) ζ_l(d^4)) (∑_l χ(l) P_l(e)),
```
equivalently `twisted Q χ = powScale 4 (twisted zeta χ) * twisted P χ`,
and its converse over any finite abelian group via finite Fourier inversion.

No analytic convergence, Euler products, unit/regulator normalization, or
existence of number fields is asserted here: those are encoded as the input
hypothesis that the arithmetic coefficient identity `Q = idealPairR zeta P`
holds (the divisor-gcd decomposition of Round 17 proves this hypothesis for
integral ideals of a number field).
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

/-- Dirichlet convolution of coefficient sequences. -/
def dirConv (f g : ℕ → ℂ) : ℕ → ℂ :=
  fun n => ∑ d ∈ n.divisors, f d * g (n / d)

/-- Coefficient sequence pullback under `s ↦ c s`: `f(c s)` has coefficient
`f m` at `m^c` and zero elsewhere. -/
def powScale (c : ℕ) (f : ℕ → ℂ) : ℕ → ℂ :=
  fun n => if h : ∃ m, m ^ c = n then f (Classical.choose h) else 0

lemma powScale_apply_pow {c : ℕ} (hc : 0 < c) (f : ℕ → ℂ) (m : ℕ) :
    powScale c f (m ^ c) = f m := by
  unfold powScale
  have h : ∃ k, k ^ c = m ^ c := ⟨m, rfl⟩
  rw [dif_pos h]
  congr 1
  exact Nat.pow_left_injective (Nat.pos_iff_ne_zero.mp hc) (Classical.choose_spec h)

lemma powScale_zero_of_not_pow {c : ℕ} (f : ℕ → ℂ) {n : ℕ}
    (h : ¬ ∃ m, m ^ c = n) :
    powScale c f n = 0 := by
  simp [powScale, h]

lemma powScale_const_mul (c : ℕ) (C : ℂ) (f : ℕ → ℂ) (n : ℕ) :
    powScale c (fun m => C * f m) n = C * powScale c f n := by
  unfold powScale
  by_cases h : ∃ m, m ^ c = n <;> simp [h]

lemma powScale_sum {ι : Type*} (c : ℕ) (s : Finset ι)
    (a : ι → ℕ → ℂ) (n : ℕ) :
    powScale c (fun m => ∑ i ∈ s, a i m) n =
      ∑ i ∈ s, powScale c (a i) n := by
  unfold powScale
  by_cases h : ∃ m, m ^ c = n <;> simp [h]

lemma dirConv_sum_left {ι : Type*} (s : Finset ι)
    (A : ι → ℕ → ℂ) (B : ℕ → ℂ) (n : ℕ) :
    dirConv (fun d => ∑ i ∈ s, A i d) B n =
      ∑ i ∈ s, dirConv (A i) B n := by
  unfold dirConv
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]

lemma dirConv_sum_right {ι : Type*} (s : Finset ι)
    (A : ℕ → ℂ) (B : ι → ℕ → ℂ) (n : ℕ) :
    dirConv A (fun d => ∑ i ∈ s, B i d) n =
      ∑ i ∈ s, dirConv A (B i) n := by
  unfold dirConv
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]

lemma dirConv_const_mul_left (C : ℂ) (A B : ℕ → ℂ) (n : ℕ) :
    dirConv (fun d => C * A d) B n = C * dirConv A B n := by
  unfold dirConv
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro d _
  ring

lemma dirConv_const_mul_right (C : ℂ) (A B : ℕ → ℂ) (n : ℕ) :
    dirConv A (fun d => C * B d) n = C * dirConv A B n := by
  unfold dirConv
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro d _
  ring

section GroupAlgebra

variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

/-- Twisted partial-zeta coefficient sequence `∑_k χ(k) a_k(n)`. -/
def twisted (a : G → ℕ → ℂ) (χ : AddChar G ℂ) : ℕ → ℂ :=
  fun n => ∑ k : G, χ k * a k n

/-- `Q_k` coefficient sequence for `Q_k(s) = ζ_k(3s) ζ_k(s)`. -/
def idealPairQ (zeta : G → ℕ → ℂ) (k : G) : ℕ → ℂ :=
  dirConv (powScale 3 (zeta k)) (zeta k)

/-- `R_k` coefficient sequence for `R_k(s) = ∑_l ζ_l(4s) P_{k-l}(s)`. -/
def idealPairR (zeta P : G → ℕ → ℂ) (k : G) : ℕ → ℂ :=
  fun n => ∑ l : G, dirConv (powScale 4 (zeta l)) (P (k - l)) n

omit [DecidableEq G] in
lemma powScale_twisted (c : ℕ) (a : G → ℕ → ℂ) (χ : AddChar G ℂ) (n : ℕ) :
    powScale c (twisted a χ) n =
      ∑ l : G, χ l * powScale c (a l) n := by
  unfold twisted
  rw [powScale_sum]
  apply Finset.sum_congr rfl
  intro l _
  exact powScale_const_mul c (χ l) (a l) n

omit [DecidableEq G] in
/-- The number-field ideal-pair convolution theorem in character space:
twisting the convolution `Q_k = ∑_l ζ_l(4s) P_{k-l}` by a class-group
character `χ` factors it into the pointwise-in-`s` product
`L(4s, χ) · P̂(χ,s)`, at every Dirichlet coefficient `n`. -/
theorem twisted_idealPairR (zeta P : G → ℕ → ℂ) (χ : AddChar G ℂ) (n : ℕ) :
    twisted (idealPairR zeta P) χ n =
      dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n := by
  have inner (l : G) :
      dirConv (powScale 4 (zeta l)) (twisted P χ) n =
        ∑ m : G, χ m * dirConv (powScale 4 (zeta l)) (P m) n := by
    have h1 : dirConv (powScale 4 (zeta l)) (twisted P χ) n =
        ∑ m : G, dirConv (powScale 4 (zeta l))
          (fun d => χ m * P m d) n := by
      unfold twisted
      rw [dirConv_sum_right]
    rw [h1]
    apply Finset.sum_congr rfl
    intro m _
    rw [dirConv_const_mul_right]
  have hR :
      dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n =
        ∑ l : G, ∑ m : G,
          χ l * χ m *
            dirConv (powScale 4 (zeta l)) (P m) n := by
    have hp : powScale 4 (twisted zeta χ) =
        fun d => ∑ l : G, χ l * powScale 4 (zeta l) d :=
      funext (powScale_twisted 4 zeta χ)
    rw [hp, dirConv_sum_left]
    calc
      (∑ l : G, dirConv (fun d => χ l * powScale 4 (zeta l) d)
          (twisted P χ) n)
          = ∑ l : G, χ l *
              dirConv (powScale 4 (zeta l)) (twisted P χ) n := by
            apply Finset.sum_congr rfl
            intro l _
            rw [dirConv_const_mul_left]
      _ = ∑ l : G, χ l *
            (∑ m : G, χ m * dirConv (powScale 4 (zeta l)) (P m) n) := by
            apply Finset.sum_congr rfl
            intro l _
            rw [inner l]
      _ = ∑ l : G, ∑ m : G,
            χ l * χ m * dirConv (powScale 4 (zeta l)) (P m) n := by
            apply Finset.sum_congr rfl
            intro l _
            rw [Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro m _
            ring
  have hL :
      twisted (idealPairR zeta P) χ n =
        ∑ l : G, ∑ m : G,
          χ l * χ m *
            dirConv (powScale 4 (zeta l)) (P m) n := by
    unfold twisted idealPairR
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro l _
    have hre :
        (∑ k : G, χ k * dirConv (powScale 4 (zeta l)) (P (k - l)) n)
          = ∑ m : G,
              χ (l + m) *
                dirConv (powScale 4 (zeta l)) (P ((l + m) - l)) n := by
      symm
      refine Fintype.sum_equiv (Equiv.addLeft l) _ _ ?_
      intro m
      simp only [Equiv.coe_addLeft]
    rw [hre]
    apply Finset.sum_congr rfl
    intro m _
    have hsub : (l + m) - l = m := by abel
    rw [hsub, AddChar.map_add_eq_mul]
  rw [hL, hR]

/-- Finite Fourier injectivity on an arbitrary finite abelian group: equality
of all character twists implies equality of class-indexed functions. -/
lemma eq_of_twisted_eq {f g : G → ℂ}
    (h : ∀ χ : AddChar G ℂ,
      (∑ k : G, χ k * f k) = ∑ k : G, χ k * g k) :
    f = g := by
  funext i
  have hf : ∀ χ : AddChar G ℂ, fourier f χ = fourier g χ := h
  rw [fourier_inversion f i, fourier_inversion g i]
  congr 1
  apply Finset.sum_congr rfl
  intro χ _
  rw [hf χ]

/-- Class-space convolution is equivalent, coefficient by coefficient, to
factorization of every character twist into Dirichlet convolution of the
twisted weight and primitive sequences.  This is the exact finite-group
content of `Q_k(s) = ∑_l ζ_l(4s) P_{k-l}(s)` and the Fourier factorization
`Q̂(χ;s) = L(4s,χ) P̂(χ;s)`. -/
theorem idealPair_convolution_iff_twisted
    (zeta P Q : G → ℕ → ℂ) :
    (∀ k n, Q k n = idealPairR zeta P k n) ↔
      (∀ χ n, twisted Q χ n =
        dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n) := by
  constructor
  · intro h χ n
    calc
      twisted Q χ n = twisted (idealPairR zeta P) χ n := by
        unfold twisted
        apply Finset.sum_congr rfl
        intro k _
        rw [h k n]
      _ = dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n :=
        twisted_idealPairR zeta P χ n
  · intro h k n
    have hfun : (fun k => Q k n) = fun k => idealPairR zeta P k n := by
      apply eq_of_twisted_eq
      intro χ
      change twisted Q χ n = twisted (idealPairR zeta P) χ n
      rw [h χ n, twisted_idealPairR]
    exact congrFun hfun k

omit [DecidableEq G] in
/-- The arithmetic convolution identity `Q = idealPairQ` together with the
gcd-decomposition identity `Q = idealPairR` implies the character
factorization for `Q`. -/
theorem idealPairQ_twisted_factorization
    (zeta P : G → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (χ : AddChar G ℂ) (n : ℕ) :
    twisted (idealPairQ zeta) χ n =
      dirConv (powScale 4 (twisted zeta χ)) (twisted P χ) n := by
  have hEq : idealPairQ zeta = idealPairR zeta P := funext hconv
  rw [hEq, twisted_idealPairR]

/-- Pointwise inversion wrapper: at any fixed value of `s` (or at any fixed
coefficient model in which the partial zetas and primitive series are complex
numbers), the class-group inversion formula recovers `P_0` from `Q̂/ζ̂`. -/
theorem numberField_classGroup_inversion
    (ζ P Q : G → ℂ)
    (hQ : Q = gconv ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0) :
    P 0 = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, fourier Q χ / fourier ζ χ :=
  seed_character_inversion_general ζ Q P hQ hζ

end GroupAlgebra

end

end RationalScale
