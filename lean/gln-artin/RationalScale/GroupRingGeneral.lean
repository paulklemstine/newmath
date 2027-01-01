import RationalScale.GroupRing
import Mathlib.Analysis.Fourier.FiniteAbelian.PontryaginDuality

/-!
# General finite abelian group convolution and character inversion

This file extends `GroupRing.lean` from the cyclic group `ZMod N` to an
arbitrary finite abelian (additive) group `G`.

For a commutative ring `R`, `gconv f g` is the group-ring convolution
```
(gconv f g) k = ∑ i, f i * g (k - i).
```
We prove the commutative monoid laws (`gconv_delta_left`, `gconv_delta_right`,
`gconv_comm`, `gconv_assoc`) over an arbitrary commutative ring.

When `R = ℂ`, `fourier f χ = ∑ g, χ g * f g` for an additive character
`χ : AddChar G ℂ`.  Using Mathlib's finite-abelian Pontryagin theory
(`AddChar.sum_apply_eq_ite`, `AddChar.card_eq`) we prove:

* `fourier_gconv`: `fourier (gconv f g) χ = fourier f χ * fourier g χ`;
* `fourier_inversion`: `f i = (1/|G|) ∑_χ χ(-i) fourier f χ`;
* `seed_character_inversion_general_apply` and
  `seed_character_inversion_general`: if `Q = ζ * P` and every
  `fourier ζ χ ≠ 0`, then
  ```
  P i = (1/|G|) ∑_χ χ(-i) (fourier Q χ / fourier ζ χ),
  P 0 = (1/|G|) ∑_χ fourier Q χ / fourier ζ χ.
  ```

No cyclic/structure-theorem hypothesis is needed: this covers every finite
abelian group, including function-field class groups, ray class groups, and
number-field ideal class groups.  Analytic questions (convergence, continuation,
or the arithmetic interpretation of the input functions) are not part of this
file.
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

section GeneralRing

variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]
variable {R : Type*} [CommRing R]

/-- Convolution on functions on a finite abelian additive group. -/
def gconv (f g : G → R) : G → R :=
  fun k => ∑ i : G, f i * g (k - i)

/-- The Dirac mass at `0`, the identity for group convolution. -/
def gdelta (G : Type*) [AddCommGroup G] [DecidableEq G] [Zero R] [One R] : G → R :=
  fun x => if x = 0 then 1 else 0

lemma gconv_delta_left (f : G → R) :
    gconv (gdelta G : G → R) f = f := by
  funext k
  simp only [gconv, gdelta]
  rw [Finset.sum_eq_single (0 : G)]
  · simp
  · intro i _ hi
    simp [hi]
  · intro h
    exact (h (Finset.mem_univ _)).elim

lemma gconv_delta_right (f : G → R) :
    gconv f (gdelta G : G → R) = f := by
  funext k
  simp only [gconv, gdelta]
  rw [Finset.sum_eq_single k]
  · simp
  · intro i _ hi
    have hki : k - i ≠ 0 := by
      intro h
      apply hi
      exact (sub_eq_zero.mp h).symm
    simp [hki]
  · intro h
    exact (h (Finset.mem_univ _)).elim

omit [DecidableEq G] in
lemma gconv_comm (f g : G → R) :
    gconv f g = gconv g f := by
  funext k
  simp only [gconv]
  calc
    (∑ i : G, f i * g (k - i)) = ∑ j : G, f (k - j) * g j := by
      symm
      refine Fintype.sum_equiv (Equiv.subLeft k) _ _ ?_
      intro j
      simp [Equiv.subLeft_apply]
    _ = ∑ j : G, g j * f (k - j) := by
      apply Finset.sum_congr rfl
      intro j _
      ring

omit [DecidableEq G] in
lemma gconv_assoc (f g h : G → R) :
    gconv (gconv f g) h = gconv f (gconv g h) := by
  funext k
  simp only [gconv]
  calc
    (∑ i : G, (∑ j : G, f j * g (i - j)) * h (k - i))
        = ∑ i : G, ∑ j : G, f j * (g (i - j) * h (k - i)) := by
          apply Finset.sum_congr rfl
          intro i _
          rw [Finset.sum_mul]
          apply Finset.sum_congr rfl
          intro j _
          ring
    _ = ∑ j : G, ∑ i : G, f j * (g (i - j) * h (k - i)) := Finset.sum_comm
    _ = ∑ j : G, f j * (∑ m : G, g m * h ((k - j) - m)) := by
          apply Finset.sum_congr rfl
          intro j _
          rw [Finset.mul_sum]
          symm
          refine Fintype.sum_equiv (Equiv.addLeft j) _ _ ?_
          intro m
          simp only [Equiv.coe_addLeft]
          have hsub : (j + m) - j = m := by abel
          have hk : k - (j + m) = (k - j) - m := by abel
          rw [hsub, hk]

end GeneralRing

/-- The Fourier/character transform on a finite abelian group. -/
def fourier {G : Type*} [AddCommGroup G] [Fintype G] (f : G → ℂ) (χ : AddChar G ℂ) : ℂ :=
  ∑ g : G, χ g * f g

variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

omit [DecidableEq G] in
/-- The group convolution theorem: Fourier transform turns convolution into
pointwise multiplication of characters. -/
theorem fourier_gconv (f g : G → ℂ) (χ : AddChar G ℂ) :
    fourier (gconv f g) χ = fourier f χ * fourier g χ := by
  unfold fourier gconv
  calc
    (∑ k : G, χ k * ∑ i : G, f i * g (k - i))
        = ∑ k : G, ∑ i : G, χ k * (f i * g (k - i)) := by
          apply Finset.sum_congr rfl
          intro k _
          rw [Finset.mul_sum]
    _ = ∑ i : G, ∑ k : G, χ k * (f i * g (k - i)) := Finset.sum_comm
    _ = ∑ i : G, χ i * (f i * ∑ m : G, χ m * g m) := by
          apply Finset.sum_congr rfl
          intro i _
          have hinner :
              (∑ k : G, χ k * (f i * g (k - i)))
                = χ i * (f i * ∑ m : G, χ m * g m) := by
            calc
              (∑ k : G, χ k * (f i * g (k - i)))
                  = ∑ m : G, χ (i + m) * (f i * g ((i + m) - i)) := by
                    symm
                    refine Fintype.sum_equiv (Equiv.addLeft i) _ _ ?_
                    intro m
                    simp only [Equiv.coe_addLeft]
              _ = ∑ m : G, (χ i * χ m) * (f i * g m) := by
                    apply Finset.sum_congr rfl
                    intro m _
                    have hsub : (i + m) - i = m := by abel
                    rw [hsub, AddChar.map_add_eq_mul]
              _ = χ i * (f i * ∑ m : G, χ m * g m) := by
                    rw [Finset.mul_sum]
                    rw [Finset.mul_sum]
                    apply Finset.sum_congr rfl
                    intro m _
                    ring
          exact hinner
    _ = ∑ i : G, (χ i * f i) * (∑ m : G, χ m * g m) := by
          apply Finset.sum_congr rfl
          intro i _
          ring
    _ = (∑ i : G, χ i * f i) * (∑ m : G, χ m * g m) := by
          rw [Finset.sum_mul]

/-- Fourier inversion on any finite abelian group, using character
orthogonality `∑_χ χ(a) = |G| δ_{a,0}`. -/
theorem fourier_inversion (f : G → ℂ) (i : G) :
    f i = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, χ (-i) * fourier f χ := by
  classical
  have hcard : (Fintype.card G : ℂ) ≠ 0 := by
    exact_mod_cast Fintype.card_ne_zero
  have hsum : (∑ χ : AddChar G ℂ, χ (-i) * fourier f χ)
      = ∑ j : G, f j * ∑ χ : AddChar G ℂ, χ (j - i) := by
    unfold fourier
    calc
      (∑ χ : AddChar G ℂ, χ (-i) * ∑ j : G, χ j * f j)
          = ∑ χ : AddChar G ℂ, ∑ j : G, χ (-i) * (χ j * f j) := by
            apply Finset.sum_congr rfl
            intro χ _
            rw [Finset.mul_sum]
      _ = ∑ j : G, ∑ χ : AddChar G ℂ, χ (-i) * (χ j * f j) := Finset.sum_comm
      _ = ∑ j : G, f j * ∑ χ : AddChar G ℂ, χ (j - i) := by
            apply Finset.sum_congr rfl
            intro j _
            rw [Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro χ _
            have hchar : χ (j - i) = χ j * χ (-i) := by
              rw [sub_eq_add_neg, AddChar.map_add_eq_mul]
            rw [hchar]
            ring
  have horth : (∑ j : G, f j * ∑ χ : AddChar G ℂ, χ (j - i))
      = (Fintype.card G : ℂ) * f i := by
    rw [Finset.sum_eq_single i]
    · simp only [AddChar.sum_apply_eq_ite, sub_self, if_true]
      ring
    · intro j _ hji
      have hsub : j - i ≠ 0 := by
        intro h
        exact hji (sub_eq_zero.mp h)
      simp [AddChar.sum_apply_eq_ite, hsub]
    · intro h
      exact (h (Finset.mem_univ _)).elim
  rw [hsum, horth]
  field_simp [hcard]

/-- General finite-abelian character/Möbius inversion at every group element:
if `Q = ζ * P` and every Fourier coefficient of `ζ` is nonzero, then
`P i = (1/|G|) ∑_χ χ(-i) (fourier Q χ / fourier ζ χ)`. -/
theorem seed_character_inversion_general_apply
    (ζ Q P : G → ℂ)
    (hQ : Q = gconv ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0)
    (i : G) :
    P i = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, χ (-i) * (fourier Q χ / fourier ζ χ) := by
  rw [fourier_inversion P i]
  congr 1
  apply Finset.sum_congr rfl
  intro χ _
  have hP : fourier P χ = fourier Q χ / fourier ζ χ := by
    rw [hQ, fourier_gconv]
    field_simp [hζ χ]
  rw [hP]

/-- The central class-index-`0` finite character formula on an arbitrary
finite abelian group:
```
P 0 = (1/|G|) ∑_χ fourier Q χ / fourier ζ χ.
```
This is the exact finite-group identity behind both the function-field and
number-field class-group inverse theorems and their ray-class versions. -/
theorem seed_character_inversion_general
    (ζ Q P : G → ℂ)
    (hQ : Q = gconv ζ P)
    (hζ : ∀ χ : AddChar G ℂ, fourier ζ χ ≠ 0) :
    P 0 = (Fintype.card G : ℂ)⁻¹ *
      ∑ χ : AddChar G ℂ, fourier Q χ / fourier ζ χ := by
  simpa using seed_character_inversion_general_apply ζ Q P hQ hζ 0

end

end RationalScale
