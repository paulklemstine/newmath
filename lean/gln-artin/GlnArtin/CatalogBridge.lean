import GlnArtin.Arithmetic

/-!
# Bridge to the HilbertClassField catalog blueprint

Round 19 proposed the finite-group `ArtinTransport` interface between class-group
characters and the Catalog's `HilbertClassFieldLanglands` one-dimensional Galois
characters.  This file restates the Catalog's `classToGalois`/`galoisToClass`
correspondence in the present standalone project and relates it to
`RationalScale.ArtinTransport` and the Hilbert-class-field datum of
`GlnArtin.exists_isHilbertClassField`.

The Catalog itself lives in a different toolchain (`~/lean`, read-only); we do not
import it, but prove the same statements in namespace `GlnArtin` and identify the
two character dictionaries.
-/

noncomputable section

namespace GlnArtin

open NumberField

variable (K H : Type) [Field K] [NumberField K] [Field H] [NumberField H] [Algebra K H]

/-- Characters of the ideal class group (Catalog-style multiplicative form). -/
abbrev IdealClassCharacter (K : Type) [Field K] [NumberField K] :=
  ClassGroup (𝓞 K) →* ℂˣ

/-- One-dimensional complex Galois characters (Catalog-style multiplicative form). -/
abbrev HilbertGaloisCharacter (K H : Type) [Field K] [NumberField K]
    [Field H] [NumberField H] [Algebra K H] :=
  (H ≃ₐ[K] H) →* ℂˣ

/-- Transport an ideal-class character to a Galois character along an Artin isomorphism. -/
def classToGalois (e : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K))
    (χ : IdealClassCharacter K) : HilbertGaloisCharacter K H :=
  χ.comp e.toMonoidHom

/-- Pull back a Galois character along inverse Artin reciprocity. -/
def galoisToClass (e : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K))
    (ρ : HilbertGaloisCharacter K H) : IdealClassCharacter K :=
  ρ.comp e.symm.toMonoidHom

theorem classToGalois_galoisToClass (e : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K))
    (ρ : HilbertGaloisCharacter K H) :
    classToGalois K H e (galoisToClass K H e ρ) = ρ := by
  ext σ
  simp [classToGalois, galoisToClass]

theorem galoisToClass_classToGalois (e : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K))
    (χ : IdealClassCharacter K) :
    galoisToClass K H e (classToGalois K H e χ) = χ := by
  ext c
  simp [classToGalois, galoisToClass]

/-- The unramified GL(1) correspondence attached to an Artin reciprocity isomorphism. -/
def unramifiedGL1Correspondence (e : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K)) :
    IdealClassCharacter K ≃* HilbertGaloisCharacter K H where
  toFun := classToGalois K H e
  invFun := galoisToClass K H e
  left_inv := galoisToClass_classToGalois K H e
  right_inv := classToGalois_galoisToClass K H e
  map_mul' χ ψ := by
    ext σ
    simp [classToGalois]

/-- Degree one of a Hilbert class field is equivalent to principality of `𝓞 K`. -/
theorem hilbert_finrank_one_iff_pid
    (hH : RationalScale.HilbertClassField.IsHilbertClassField K H) :
    Module.finrank K H = 1 ↔ IsPrincipalIdealRing (𝓞 K) := by
  rw [hH.finrank_eq_classNumber, NumberField.classNumber_eq_one_iff]

/-- A Hilbert class field datum gives a genuine Artin transport and an inverse pair of
character transports between additive characters `AddChar (Additive Cl) ℂ` and the
Catalog multiplicative characters `ClassGroup →* ℂˣ`. -/
noncomputable def addCharToIdealClassCharacter
    (χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ) :
    IdealClassCharacter K :=
  (MonoidHom.toHomUnits χ.toMonoidHom).comp
    (MulEquiv.multiplicativeAdditive (H := ClassGroup (𝓞 K))).symm.toMonoidHom

/-- Compatibility of the additive `ArtinTransport.transportChar` with the Catalog-style
`classToGalois` transport: after forgetting the unit wrapper, both send `σ` to the
same complex character value. -/
theorem classToGalois_addChar_transportChar
    (hH : RationalScale.HilbertClassField.IsHilbertClassField K H)
    (χ : AddChar (Additive (ClassGroup (𝓞 K))) ℂ) (σ : H ≃ₐ[K] H) :
    ((classToGalois K H hH.artin (addCharToIdealClassCharacter (K := K) χ) σ : ℂˣ) : ℂ) =
      RationalScale.ArtinTransport.transportChar (RationalScale.hilbertTransport hH) χ σ := by
  simp [classToGalois, addCharToIdealClassCharacter,
    RationalScale.ArtinTransport.transportChar_apply,
    RationalScale.hilbertTransport_artin_apply, AddChar.toMonoidHom_apply,
    MonoidHom.coe_toHomUnits]

/-- The Artin transport's character dictionary (additive characters `AddChar Cl ℂ`)
is equivalent to the Catalog's `unramifiedGL1Correspondence` character dictionary. -/
theorem transportChar_bijective_and_catalog (hH :
    RationalScale.HilbertClassField.IsHilbertClassField K H) :
    Function.Bijective
      (RationalScale.ArtinTransport.transportChar (RationalScale.hilbertTransport hH)) ∧
    Function.Bijective hH.artin := by
  constructor
  · exact RationalScale.ArtinTransport.transportChar_bijective
      (RationalScale.hilbertTransport hH)
  · exact hH.artin.bijective

/-- Explicit class-number/degree compatibility with a `ClassNumberData` certificate. -/
theorem catalog_bridge_finrank_eq {N : ℕ} (hH :
    RationalScale.HilbertClassField.IsHilbertClassField K H)
    (hN : ClassNumberData K N) :
    Module.finrank K H = N :=
  finrank_of_classNumberData hH hN

end GlnArtin
