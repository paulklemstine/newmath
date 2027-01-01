import RationalScale.ArtinTransport
import RationalScale.HilbertClassField

/-!
# Concrete Artin transport from the Hilbert-class-field datum

`HilbertClassField.lean` (copied read-only from
`Catalog/Pythagorean/NumberTheory/HilbertClassField.lean` with its namespace
renamed to `RationalScale.HilbertClassField`) bundles a Hilbert class field
datum as

```
IsHilbertClassField K H :=
  finiteDimensional : FiniteDimensional K H
  galois            : IsGalois K H
  unramified        : unramified at every finite prime of H over 𝒪_K
  artin             : (H ≃ₐ[K] H) ≃* Cl(𝒪_K).
```

This file turns the `artin` field into an `ArtinTransport` with Galois group
`H ≃ₐ[K] H` and class group `Additive (ClassGroup (𝓞 K))`, and instantiates
the character/L-series transport theorems of `ArtinTransport.lean` and the
formal inversion theorem of `FormalLSeries.lean` at:

* an arbitrary number field `K` equipped with a Hilbert class field datum
  `h : IsHilbertClassField K H`;
* the unconditional case `K = H = ℚ` (`ratIsHilbertClassField`);
* finite abelian group models `ZMod 2` and `ZMod 3` (the class-group shapes
  `C_2` and `C_3` of the imaginary quadratic fields `ℚ(√-5)` and
  `ℚ(√-23)`), where the Artin map is the identity equivalence.

The global class-field-theory existence theorem (`ClassFieldTheory.existence_theorem`
in the external `gln` repository) is not imported here because `gln` uses a
different Lean/Mathlib version.  Supplying that existence proof for an
arbitrary number field would discharge the `h` parameter uniformly; every
algebraic/character-transport result below is already proved from the datum.
-/

namespace RationalScale

open NumberField
open RationalScale.HilbertClassField

noncomputable section

/-- The Artin transport determined by a Hilbert class field datum. -/
def hilbertTransport {K H : Type*} [Field K] [NumberField K]
    [Field H] [NumberField H] [Algebra K H]
    (h : IsHilbertClassField K H) :
    ArtinTransport (Additive (ClassGroup (𝓞 K))) (H ≃ₐ[K] H) where
  artin := h.artin.trans
    (MulEquiv.toMultiplicative_toAdditive (G := ClassGroup (𝓞 K))).symm

lemma hilbertTransport_artin_apply {K H : Type*} [Field K] [NumberField K]
    [Field H] [NumberField H] [Algebra K H]
    (h : IsHilbertClassField K H) (σ : H ≃ₐ[K] H) :
    Multiplicative.toAdd ((hilbertTransport h).artin σ) =
      Additive.ofMul (h.artin σ) := by
  simp [hilbertTransport]

section HilbertInstance

variable {K H : Type*} [Field K] [NumberField K]
  [Field H] [NumberField H] [Algebra K H] [FiniteDimensional K H]

/-- The Hilbert class field degree is the class number, read on the Artin
transport side as the cardinality of the Galois group. -/
theorem hilbertTransport_card (h : IsHilbertClassField K H) :
    Fintype.card (H ≃ₐ[K] H) = classNumber K := by
  have hcard := ArtinTransport.card_eq (hilbertTransport h)
  simpa [NumberField.classNumber] using hcard

/-- The degree formula transported to a genuine `Module.finrank`. -/
theorem hilbertTransport_card_finrank (h : IsHilbertClassField K H) :
    Fintype.card (H ≃ₐ[K] H) = Module.finrank K H := by
  haveI : IsGalois K H := h.galois
  have hnat := IsGalois.card_aut_eq_finrank K H
  simpa [Nat.card_eq_fintype_card] using hnat

omit [FiniteDimensional K H] in
/-- Explicit evaluation of the transported character on the Galois side. -/
lemma hilbert_transportChar_apply (h : IsHilbertClassField K H)
    (χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ) (σ : H ≃ₐ[K] H) :
    ArtinTransport.transportChar (hilbertTransport h) χ σ =
      χ (Additive.ofMul (h.artin σ)) := by
  rw [ArtinTransport.transportChar_apply, hilbertTransport_artin_apply]

/-- Transport of the class-group L-series to the Galois side for an actual
Hilbert class field datum. -/
theorem hilbert_galoisL_transportChar (h : IsHilbertClassField K H)
    (zeta : Additive (ClassGroup (𝓞 K)) → ℕ → ℂ)
    (χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ) :
    ArtinTransport.galoisL (hilbertTransport h) zeta
        (ArtinTransport.transportChar (hilbertTransport h) χ) =
      ArtinTransport.classL zeta χ :=
  ArtinTransport.galoisL_transportChar (hilbertTransport h) zeta χ

/-- Recovery of class-group partial zeta coefficients from the transported
Galois-side character sums. -/
theorem hilbert_galoisL_recovery (h : IsHilbertClassField K H)
    (zeta : Additive (ClassGroup (𝓞 K)) → ℕ → ℂ)
    (k : Additive (ClassGroup (𝓞 K))) (n : ℕ) :
    zeta k n = (Fintype.card (Additive (ClassGroup (𝓞 K))) : ℂ)⁻¹ *
      ∑ χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ,
        ArtinTransport.transportChar (hilbertTransport h) χ
            ((hilbertTransport h).artin.symm (Multiplicative.ofAdd (-k))) *
          ArtinTransport.galoisL (hilbertTransport h) zeta
            (ArtinTransport.transportChar (hilbertTransport h) χ) n :=
  ArtinTransport.galoisL_recovery (hilbertTransport h) zeta k n

/-- Concrete formal ideal-pair inverse theorem at a Hilbert class field
datum: the recovered `L`-coefficient agrees with its transported Galois-side
Artin L-value. -/
theorem hilbert_artin_formalL_recovery (h : IsHilbertClassField K H)
    (zeta P : Additive (ClassGroup (𝓞 K)) → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hP1 : coeffNormalized P)
    (χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ) (m : ℕ) (hm : m ≠ 0) :
    formalLhat zeta χ m =
        dirQuot (formalQhat zeta χ) (formalPhat P χ) (m ^ 4) ∧
      ArtinTransport.galoisL (hilbertTransport h) zeta
          (ArtinTransport.transportChar (hilbertTransport h) χ) m =
        formalLhat zeta χ m :=
  ArtinTransport.artin_formalL_recovery (hilbertTransport h) zeta P
    hconv hP1 χ m hm

omit [FiniteDimensional K H] in
/-- The primitive class-`0` coefficient recovery attached to a Hilbert class
field datum. -/
theorem hilbert_artin_P0_recovery (h : IsHilbertClassField K H)
    (zeta P : Additive (ClassGroup (𝓞 K)) → ℕ → ℂ)
    (hconv : ∀ k, idealPairQ zeta k = idealPairR zeta P k)
    (hznorm : coeffNormalized zeta)
    {n : ℕ} (hn : n ≠ 0) :
    P 0 n = (Fintype.card (Additive (ClassGroup (𝓞 K))) : ℂ)⁻¹ *
      ∑ χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ,
        dirQuot (formalQhat zeta χ) (powScale 4 (formalLhat zeta χ)) n :=
  ArtinTransport.artin_P0_recovery (hilbertTransport h) zeta P
    hconv hznorm hn

end HilbertInstance

/-- Unconditional concrete instance over `ℚ`, where `ℚ` is its own Hilbert
class field (class number one). -/
noncomputable def ratHilbertTransport :
    ArtinTransport (Additive (ClassGroup (𝓞 ℚ))) (ℚ ≃ₐ[ℚ] ℚ) :=
  hilbertTransport (K := ℚ) (H := ℚ) ratIsHilbertClassField

theorem ratHilbertTransport_card :
    Fintype.card (ℚ ≃ₐ[ℚ] ℚ) = 1 := by
  have h := hilbertTransport_card (K := ℚ) (H := ℚ) ratIsHilbertClassField
  rw [h]
  exact Rat.classNumber_eq

/-- Finite abelian group model for `D = -20` (`Cl = C_2`): the Artin transport
is the identity equivalence. -/
def c2Transport :
    ArtinTransport (ZMod 2) (Multiplicative (ZMod 2)) where
  artin := MulEquiv.refl _

/-- Finite abelian group model for `D = -23` (`Cl = C_3`). -/
def c3Transport :
    ArtinTransport (ZMod 3) (Multiplicative (ZMod 3)) where
  artin := MulEquiv.refl _

theorem c2Transport_card : Fintype.card (Multiplicative (ZMod 2)) = 2 := by
  rw [Fintype.card_congr Multiplicative.toAdd]
  exact ZMod.card 2

theorem c3Transport_card : Fintype.card (Multiplicative (ZMod 3)) = 3 := by
  rw [Fintype.card_congr Multiplicative.toAdd]
  exact ZMod.card 3

theorem c2_galoisL_transportChar
    (zeta : ZMod 2 → ℕ → ℂ) (χ : AddChar (ZMod 2) ℂ) :
    ArtinTransport.galoisL c2Transport zeta
        (ArtinTransport.transportChar c2Transport χ) =
      ArtinTransport.classL zeta χ :=
  ArtinTransport.galoisL_transportChar c2Transport zeta χ

theorem c3_galoisL_transportChar
    (zeta : ZMod 3 → ℕ → ℂ) (χ : AddChar (ZMod 3) ℂ) :
    ArtinTransport.galoisL c3Transport zeta
        (ArtinTransport.transportChar c3Transport χ) =
      ArtinTransport.classL zeta χ :=
  ArtinTransport.galoisL_transportChar c3Transport zeta χ

end

end RationalScale
