import RationalScale.Seed
import Mathlib.Analysis.Fourier.ZMod

/-!
# Finite cyclic group-ring convolution and character inversion

This file formalizes the finite-group algebraic content of the twisted
class-group inverse theorem (Round 16) in the cyclic case `G = ZMod N`.

For functions `f, g : ZMod N → ℂ`, `groupConv f g` is the group-ring
convolution
```
(groupConv f g) k = ∑ i, f i * g (k - i).
```
We prove:

* `dft_groupConv` : `𝓕 (f * g) = (𝓕 f) * (𝓕 g)` pointwise;
* `groupConv_comm`, `groupConv_assoc`, `groupConv_delta_left` : convolution
  gives a commutative monoid with identity `delta0`;
* `seed_character_inversion` and
  `seed_character_inversion_apply`: if `Q = ζ * P` and every character
  value `𝓕 ζ k` is nonzero, then
  ```
  P 0 = (1/|G|) ∑_χ 𝓕 Q χ / 𝓕 ζ χ,
  ```
  and its translate to every group element, exactly the finite
  Fourier/Möbius inversion formula behind the class-group convolution
  `Q_k = Σ_l ζ_l * P_{k-l}`.
-/

namespace RationalScale

open scoped BigOperators

noncomputable section

variable {N : ℕ} [NeZero N]

/-- Convolution on functions on the finite cyclic group `ZMod N`. -/
def groupConv (f g : ZMod N → ℂ) : ZMod N → ℂ :=
  fun k => ∑ i : ZMod N, f i * g (k - i)

/-- The identity element for group convolution: the Dirac mass at `0`. -/
def delta0 : ZMod N → ℂ :=
  fun x => if x = 0 then 1 else 0

lemma groupConv_delta_left (f : ZMod N → ℂ) :
    groupConv delta0 f = f := by
  funext k
  simp only [groupConv, delta0]
  rw [Finset.sum_eq_single (0 : ZMod N)]
  · simp
  · intro i _ hi
    simp [hi]
  · intro h
    exact (h (Finset.mem_univ _)).elim

lemma groupConv_delta_right (f : ZMod N → ℂ) :
    groupConv f delta0 = f := by
  funext k
  simp only [groupConv, delta0]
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

/-- The discrete Fourier transform turns group convolution into pointwise
multiplication. -/
theorem dft_groupConv (f g : ZMod N → ℂ) (k : ZMod N) :
    ZMod.dft (groupConv f g) k = ZMod.dft f k * ZMod.dft g k := by
  have hinner (i : ZMod N) :
      (∑ j : ZMod N,
          ZMod.stdAddChar (-(j * k)) * (f i * g (j - i)))
        = ZMod.stdAddChar (-(i * k)) *
            (f i * ∑ m : ZMod N,
              ZMod.stdAddChar (-(m * k)) * g m) := by
    calc
      (∑ j : ZMod N,
          ZMod.stdAddChar (-(j * k)) * (f i * g (j - i)))
          = ∑ m : ZMod N,
              ZMod.stdAddChar (-((i + m) * k)) *
                (f i * g ((i + m) - i)) := by
            symm
            refine Fintype.sum_equiv (Equiv.addLeft i) _ _ ?_
            intro m
            rfl
      _ = ∑ m : ZMod N,
              (ZMod.stdAddChar (-(i * k)) *
                ZMod.stdAddChar (-(m * k))) * (f i * g m) := by
            apply Finset.sum_congr rfl
            intro m _
            have h1 : (i + m) * k = i * k + m * k := add_mul i m k
            have h2 : -((i + m) * k) = -(i * k) + -(m * k) := by
              rw [h1, neg_add]
            have h3 : (i + m) - i = m := add_sub_cancel_left i m
            rw [h2, AddChar.map_add_eq_mul, h3]
      _ = ZMod.stdAddChar (-(i * k)) *
            (f i * ∑ m : ZMod N,
              ZMod.stdAddChar (-(m * k)) * g m) := by
            rw [Finset.mul_sum]
            rw [Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro m _
            ring
  calc
    ZMod.dft (groupConv f g) k
        = ∑ j : ZMod N,
            ZMod.stdAddChar (-(j * k)) * (groupConv f g j) := by
          simp [ZMod.dft_apply, smul_eq_mul]
    _ = ∑ j : ZMod N, ∑ i : ZMod N,
            ZMod.stdAddChar (-(j * k)) * (f i * g (j - i)) := by
          simp [groupConv, Finset.mul_sum]
    _ = ∑ i : ZMod N, ∑ j : ZMod N,
            ZMod.stdAddChar (-(j * k)) * (f i * g (j - i)) := by
          rw [Finset.sum_comm]
    _ = ∑ i : ZMod N,
            ZMod.stdAddChar (-(i * k)) *
              (f i * ∑ m : ZMod N,
                ZMod.stdAddChar (-(m * k)) * g m) := by
          apply Finset.sum_congr rfl
          intro i _
          exact hinner i
    _ = (∑ i : ZMod N, ZMod.stdAddChar (-(i * k)) * f i) *
          (∑ m : ZMod N, ZMod.stdAddChar (-(m * k)) * g m) := by
          rw [Finset.sum_mul]
          apply Finset.sum_congr rfl
          intro i _
          ring
    _ = ZMod.dft f k * ZMod.dft g k := by
          simp [ZMod.dft_apply, smul_eq_mul]

lemma groupConv_comm (f g : ZMod N → ℂ) :
    groupConv f g = groupConv g f := by
  apply ZMod.dft.injective
  funext k
  rw [dft_groupConv, dft_groupConv, mul_comm]

lemma groupConv_assoc (f g h : ZMod N → ℂ) :
    groupConv (groupConv f g) h = groupConv f (groupConv g h) := by
  apply ZMod.dft.injective
  funext k
  rw [dft_groupConv, dft_groupConv, dft_groupConv, dft_groupConv, mul_assoc]

/-- Fourier inversion at every point: if `Q = ζ * P` and all Fourier
coefficients of `ζ` are nonzero, then `P` is recovered from the ratios
`𝓕 Q k / 𝓕 ζ k`. -/
theorem seed_character_inversion_apply
    (ζ Q P : ZMod N → ℂ)
    (hQ : Q = groupConv ζ P)
    (hζ : ∀ k : ZMod N, ZMod.dft ζ k ≠ 0)
    (i : ZMod N) :
    P i = (N : ℂ)⁻¹ *
      ∑ k : ZMod N,
        ZMod.stdAddChar (k * i) * (ZMod.dft Q k / ZMod.dft ζ k) := by
  have hratio : ∀ k : ZMod N,
      ZMod.dft Q k / ZMod.dft ζ k = ZMod.dft P k := by
    intro k
    rw [hQ, dft_groupConv]
    field_simp [hζ k]
  calc
    P i = ZMod.dft.symm (ZMod.dft P) i := by
          rw [ZMod.dft.symm_apply_apply]
    _ = (N : ℂ)⁻¹ *
          ∑ k : ZMod N,
            ZMod.stdAddChar (k * i) * ZMod.dft P k := by
          rw [ZMod.invDFT_apply]
          simp [smul_eq_mul]
    _ = (N : ℂ)⁻¹ *
          ∑ k : ZMod N,
            ZMod.stdAddChar (k * i) * (ZMod.dft Q k / ZMod.dft ζ k) := by
          simp_rw [hratio]

/-- The central class-index-`0` finite character formula:
for `Q = ζ * P` on the cyclic group `ZMod N`, with all character values
`𝓕 ζ k` nonzero,
```
P 0 = (1/N) ∑_k 𝓕 Q k / 𝓕 ζ k.
``` -/
theorem seed_character_inversion
    (ζ Q P : ZMod N → ℂ)
    (hQ : Q = groupConv ζ P)
    (hζ : ∀ k : ZMod N, ZMod.dft ζ k ≠ 0) :
    P 0 = (N : ℂ)⁻¹ *
      ∑ k : ZMod N, ZMod.dft Q k / ZMod.dft ζ k := by
  simpa using seed_character_inversion_apply ζ Q P hQ hζ 0

end

end RationalScale
