import GlnArtin.Concrete
import GlnArtin.RealQuadratic

/-!
# Arithmetic identifications and conditional class-number bridges

This file connects the abstract Hilbert-class-field/Artin-transport construction to
explicit algebraic number theory available in Mathlib, and records exact conditional
inputs where the class number is not yet formalized.

Proved unconditionally for `K = ℚ(ζ₃) = CyclotomicField 3 ℚ`:

* `discr_cyclotomic3 : NumberField.discr K = -3`;
* `finrank_cyclotomic3 : Module.finrank ℚ K = 2`;
* `isPrincipalIdealRing_cyclotomic3 : IsPrincipalIdealRing (𝓞 K)` (Mathlib's
  `IsCyclotomicExtension.Rat.three_pid`);
* `classNumber_cyclotomic3 : classNumber K = 1`;
* `isHilbertClassField_self_cyclotomic3 : IsHilbertClassField K K` and the
  corresponding Artin transport with trivial Galois group.

For `Quad5 = ℚ(√-5)` and `Quad23 = ℚ(√-23)` we prove their degree over `ℚ` and give
explicit conditional theorems: if the Minkowski-bound/nonprincipality inputs
`Quad5ClassNumberInputs` / `Quad23ClassNumberInputs` hold, then the class numbers are
`2` and `3`, hence any Hilbert class field has relative degree `2` or `3`.  The
remaining arithmetic lemmas (ring of integers, explicit nonprincipal prime ideal,
Minkowski upper bound) are isolated as those named `Prop` inputs rather than assumed
silently.

Finally, we specialize the formal ideal-pair recovery theorem to the class-group shapes
`ZMod 2` / `ZMod 3` and to concrete Hilbert class field data for the three fields.
-/

noncomputable section

namespace GlnArtin

open NumberField Polynomial
open scoped Classical BigOperators

/-- `CyclotomicField 3 ℚ` carries its canonical cyclotomic structure. -/
instance isCyclotomicExtension_cyclotomic3 :
    IsCyclotomicExtension {3} ℚ (CyclotomicField 3 ℚ) :=
  CyclotomicField.isCyclotomicExtension (n := 3) (K := ℚ)

/-- The discriminant of `ℚ(ζ₃)` is `-3`. -/
theorem discr_cyclotomic3 : NumberField.discr (CyclotomicField 3 ℚ) = -3 := by
  haveI : Fact (Nat.Prime 3) := ⟨Nat.prime_three⟩
  rw [IsCyclotomicExtension.Rat.discr_prime 3 (CyclotomicField 3 ℚ)]
  norm_num

/-- The degree of `ℚ(ζ₃)` over `ℚ` is two. -/
theorem finrank_cyclotomic3 : Module.finrank ℚ (CyclotomicField 3 ℚ) = 2 := by
  rw [IsCyclotomicExtension.finrank (CyclotomicField 3 ℚ)
    (Polynomial.cyclotomic.irreducible_rat (n := 3) (by norm_num))]
  rw [Nat.totient_prime Nat.prime_three]

/-- Mathlib's `three_pid`: the ring of integers of `ℚ(ζ₃)` is a PID. -/
instance isPrincipalIdealRing_cyclotomic3 :
    IsPrincipalIdealRing (𝓞 (CyclotomicField 3 ℚ)) :=
  IsCyclotomicExtension.Rat.three_pid (CyclotomicField 3 ℚ)

/-- The class number of `ℚ(ζ₃)` is one. -/
theorem classNumber_cyclotomic3 : classNumber (CyclotomicField 3 ℚ) = 1 :=
  NumberField.classNumber_eq_one_iff.mpr isPrincipalIdealRing_cyclotomic3

/-- `ℚ(ζ₃)` is its own Hilbert class field. -/
noncomputable def isHilbertClassField_self_cyclotomic3 :
    RationalScale.HilbertClassField.IsHilbertClassField
      (CyclotomicField 3 ℚ) (CyclotomicField 3 ℚ) :=
  RationalScale.HilbertClassField.IsHilbertClassField.self (CyclotomicField 3 ℚ)

/-- The Artin transport of the self Hilbert class field of `ℚ(ζ₃)`. -/
noncomputable def cyclotomic3HilbertTransport :
    RationalScale.ArtinTransport
      (Additive (ClassGroup (𝓞 (CyclotomicField 3 ℚ))))
      (CyclotomicField 3 ℚ ≃ₐ[CyclotomicField 3 ℚ] CyclotomicField 3 ℚ) :=
  RationalScale.hilbertTransport isHilbertClassField_self_cyclotomic3

/-- The self Hilbert class field of `ℚ(ζ₃)` has degree one. -/
theorem finrank_self_cyclotomic3 :
    Module.finrank (CyclotomicField 3 ℚ) (CyclotomicField 3 ℚ) = 1 := by
  rw [isHilbertClassField_self_cyclotomic3.finrank_eq_classNumber,
    classNumber_cyclotomic3]

/-- The transported Galois group of `ℚ(ζ₃)` is trivial. -/
theorem card_galois_self_cyclotomic3 :
    Fintype.card (CyclotomicField 3 ℚ ≃ₐ[CyclotomicField 3 ℚ] CyclotomicField 3 ℚ) = 1 := by
  rw [RationalScale.hilbertTransport_card isHilbertClassField_self_cyclotomic3]
  exact classNumber_cyclotomic3

/-- Any Hilbert class field of `ℚ(ζ₃)` has degree one. -/
theorem hilbertClassField_cyclotomic3_finrank_one
    {H : Type} [Field H] [NumberField H] [Algebra (CyclotomicField 3 ℚ) H]
    (h : RationalScale.HilbertClassField.IsHilbertClassField (CyclotomicField 3 ℚ) H) :
    Module.finrank (CyclotomicField 3 ℚ) H = 1 := by
  rw [h.finrank_eq_classNumber, classNumber_cyclotomic3]

/-- The degree of `ℚ(√-5) = AdjoinRoot (X² + 5)` over `ℚ` is two. -/
theorem finrank_quad5 : Module.finrank ℚ Quad5 = 2 := by
  have hf : ((X : ℚ[X]) ^ 2 + C 5) ≠ 0 := by
    intro h
    have := congrArg Polynomial.natDegree h
    simp [Polynomial.natDegree_X_pow_add_C] at this
  rw [(AdjoinRoot.powerBasis hf).finrank, AdjoinRoot.powerBasis_dim,
    Polynomial.natDegree_X_pow_add_C]

/-- The degree of `ℚ(√-23) = AdjoinRoot (X² + 23)` over `ℚ` is two. -/
theorem finrank_quad23 : Module.finrank ℚ Quad23 = 2 := by
  have hf : ((X : ℚ[X]) ^ 2 + C 23) ≠ 0 := by
    intro h
    have := congrArg Polynomial.natDegree h
    simp [Polynomial.natDegree_X_pow_add_C] at this
  rw [(AdjoinRoot.powerBasis hf).finrank, AdjoinRoot.powerBasis_dim,
    Polynomial.natDegree_X_pow_add_C]

/-- A class-number certificate: the class group has cardinality `N`. -/
structure ClassNumberData (K : Type) [Field K] [NumberField K] (N : ℕ) : Prop where
  card_classGroup : Fintype.card (ClassGroup (𝓞 K)) = N

/-- A Hilbert class field datum with class-number certificate `N` has degree `N`. -/
theorem finrank_of_classNumberData {K H : Type} [Field K] [NumberField K]
    [Field H] [NumberField H] [Algebra K H]
    (hH : RationalScale.HilbertClassField.IsHilbertClassField K H)
    {N : ℕ} (h : ClassNumberData K N) :
    Module.finrank K H = N := by
  rw [hH.finrank_eq_classNumber]
  exact h.card_classGroup

/-- Generic arithmetic lemma: `1 < h_K ≤ 2` forces `h_K = 2`. -/
theorem classNumber_eq_two_of_ne_one_le_two (K : Type) [Field K] [NumberField K]
    (hne : classNumber K ≠ 1) (hle : classNumber K ≤ 2) :
    classNumber K = 2 := by
  have hpos := NumberField.classNumber_pos K
  omega

/-- Generic arithmetic lemma: `h_K ∉ {1,2}` and `h_K ≤ 3` force `h_K = 3`. -/
theorem classNumber_eq_three_of_bounds (K : Type) [Field K] [NumberField K]
    (h1 : classNumber K ≠ 1) (h2 : classNumber K ≠ 2) (hle : classNumber K ≤ 3) :
    classNumber K = 3 := by
  have hpos := NumberField.classNumber_pos K
  omega

/-- Exact arithmetic inputs needed for `h(ℚ(√-5)) = 2`: nonprincipality and the
Minkowski bound. -/
def Quad5ClassNumberInputs : Prop :=
  classNumber Quad5 ≠ 1 ∧ classNumber Quad5 ≤ 2

/-- Exact arithmetic inputs needed for `h(ℚ(√-23)) = 3`: nonprincipality, exclusion of
class number `2`, and the Minkowski bound. -/
def Quad23ClassNumberInputs : Prop :=
  classNumber Quad23 ≠ 1 ∧ classNumber Quad23 ≠ 2 ∧ classNumber Quad23 ≤ 3

/-- Conditional class number `h(ℚ(√-5)) = 2`. -/
theorem classNumber_quad5_eq_two (h : Quad5ClassNumberInputs) :
    classNumber Quad5 = 2 :=
  classNumber_eq_two_of_ne_one_le_two Quad5 h.1 h.2

/-- Conditional class number `h(ℚ(√-23)) = 3`. -/
theorem classNumber_quad23_eq_three (h : Quad23ClassNumberInputs) :
    classNumber Quad23 = 3 :=
  classNumber_eq_three_of_bounds Quad23 h.1 h.2.1 h.2.2

/-- Conditional existence of a Hilbert class field of `ℚ(√-5)` with relative degree 2. -/
theorem exists_isHilbertClassField_quad5_finrank_two
    (h : Quad5ClassNumberInputs) :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad5 L),
      ∃ hH : RationalScale.HilbertClassField.IsHilbertClassField Quad5 L,
        Module.finrank Quad5 L = 2 := by
  obtain ⟨L, hField, hNum, hAlg, ⟨hH⟩⟩ := exists_isHilbertClassField Quad5
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra Quad5 L := hAlg
  refine ⟨L, hField, hNum, hAlg, hH, ?_⟩
  rw [hH.finrank_eq_classNumber, classNumber_quad5_eq_two h]

/-- Conditional existence of a Hilbert class field of `ℚ(√-23)` with relative degree 3. -/
theorem exists_isHilbertClassField_quad23_finrank_three
    (h : Quad23ClassNumberInputs) :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad23 L),
      ∃ hH : RationalScale.HilbertClassField.IsHilbertClassField Quad23 L,
        Module.finrank Quad23 L = 3 := by
  obtain ⟨L, hField, hNum, hAlg, ⟨hH⟩⟩ := exists_isHilbertClassField Quad23
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra Quad23 L := hAlg
  refine ⟨L, hField, hNum, hAlg, hH, ?_⟩
  rw [hH.finrank_eq_classNumber, classNumber_quad23_eq_three h]

/-- Conditional card-class-group rewrite for `ℚ(√-5)`. -/
theorem card_classGroup_quad5_eq_two (h : Quad5ClassNumberInputs) :
    Fintype.card (ClassGroup (𝓞 Quad5)) = 2 :=
  classNumber_quad5_eq_two h

/-- Conditional card-class-group rewrite for `ℚ(√-23)`. -/
theorem card_classGroup_quad23_eq_three (h : Quad23ClassNumberInputs) :
    Fintype.card (ClassGroup (𝓞 Quad23)) = 3 :=
  classNumber_quad23_eq_three h

/-- Concrete transported formal recovery for `ℚ(√-5)` at any Hilbert class field datum. -/
theorem hilbert_artin_formalL_recovery_quad5
    {L : Type} [Field L] [NumberField L] [Algebra Quad5 L]
    (hH : RationalScale.HilbertClassField.IsHilbertClassField Quad5 L)
    (zeta P : Additive (ClassGroup (𝓞 Quad5)) → ℕ → ℂ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (Additive (ClassGroup (𝓞 Quad5))) ℂ)
    (m : ℕ) (hm : m ≠ 0) :
    RationalScale.formalLhat zeta χ m =
        RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
          (RationalScale.formalPhat P χ) (m ^ 4) ∧
      RationalScale.ArtinTransport.galoisL (RationalScale.hilbertTransport hH) zeta
          (RationalScale.ArtinTransport.transportChar
            (RationalScale.hilbertTransport hH) χ) m =
        RationalScale.formalLhat zeta χ m :=
  RationalScale.hilbert_artin_formalL_recovery hH zeta P hconv hP1 χ m hm

/-- Concrete transported formal recovery for `ℚ(√-23)` at any Hilbert class field datum. -/
theorem hilbert_artin_formalL_recovery_quad23
    {L : Type} [Field L] [NumberField L] [Algebra Quad23 L]
    (hH : RationalScale.HilbertClassField.IsHilbertClassField Quad23 L)
    (zeta P : Additive (ClassGroup (𝓞 Quad23)) → ℕ → ℂ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (Additive (ClassGroup (𝓞 Quad23))) ℂ)
    (m : ℕ) (hm : m ≠ 0) :
    RationalScale.formalLhat zeta χ m =
        RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
          (RationalScale.formalPhat P χ) (m ^ 4) ∧
      RationalScale.ArtinTransport.galoisL (RationalScale.hilbertTransport hH) zeta
          (RationalScale.ArtinTransport.transportChar
            (RationalScale.hilbertTransport hH) χ) m =
        RationalScale.formalLhat zeta χ m :=
  RationalScale.hilbert_artin_formalL_recovery hH zeta P hconv hP1 χ m hm

/-- Concrete transported formal recovery for `ℚ(ζ₃)` at any Hilbert class field datum. -/
theorem hilbert_artin_formalL_recovery_cyclotomic3
    {L : Type} [Field L] [NumberField L] [Algebra (CyclotomicField 3 ℚ) L]
    (hH : RationalScale.HilbertClassField.IsHilbertClassField
      (CyclotomicField 3 ℚ) L)
    (zeta P : Additive (ClassGroup (𝓞 (CyclotomicField 3 ℚ))) → ℕ → ℂ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (Additive (ClassGroup (𝓞 (CyclotomicField 3 ℚ)))) ℂ)
    (m : ℕ) (hm : m ≠ 0) :
    RationalScale.formalLhat zeta χ m =
        RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
          (RationalScale.formalPhat P χ) (m ^ 4) ∧
      RationalScale.ArtinTransport.galoisL (RationalScale.hilbertTransport hH) zeta
          (RationalScale.ArtinTransport.transportChar
            (RationalScale.hilbertTransport hH) χ) m =
        RationalScale.formalLhat zeta χ m :=
  RationalScale.hilbert_artin_formalL_recovery hH zeta P hconv hP1 χ m hm

/-- Formal class-group recovery specialized to the `ZMod 2` model (the class-group
shape of `ℚ(√-5)` under the conditional class-number certificate). -/
theorem c2_artin_formalL_recovery
    (zeta P : ZMod 2 → ℕ → ℂ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (ZMod 2) ℂ) (m : ℕ) (hm : m ≠ 0) :
    RationalScale.formalLhat zeta χ m =
        RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
          (RationalScale.formalPhat P χ) (m ^ 4) ∧
      RationalScale.ArtinTransport.galoisL (C := ZMod 2) (Gal := Multiplicative (ZMod 2))
          RationalScale.c2Transport zeta
          (RationalScale.ArtinTransport.transportChar (C := ZMod 2)
            (Gal := Multiplicative (ZMod 2)) RationalScale.c2Transport χ) m =
        RationalScale.formalLhat zeta χ m :=
  RationalScale.ArtinTransport.artin_formalL_recovery RationalScale.c2Transport zeta P hconv hP1 χ m hm

/-- Formal class-group recovery specialized to the `ZMod 3` model (the class-group
shape of `ℚ(√-23)` under the conditional class-number certificate). -/
theorem c3_artin_formalL_recovery
    (zeta P : ZMod 3 → ℕ → ℂ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (ZMod 3) ℂ) (m : ℕ) (hm : m ≠ 0) :
    RationalScale.formalLhat zeta χ m =
        RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
          (RationalScale.formalPhat P χ) (m ^ 4) ∧
      RationalScale.ArtinTransport.galoisL (C := ZMod 3) (Gal := Multiplicative (ZMod 3))
          RationalScale.c3Transport zeta
          (RationalScale.ArtinTransport.transportChar (C := ZMod 3)
            (Gal := Multiplicative (ZMod 3)) RationalScale.c3Transport χ) m =
        RationalScale.formalLhat zeta χ m :=
  RationalScale.ArtinTransport.artin_formalL_recovery RationalScale.c3Transport zeta P hconv hP1 χ m hm

end GlnArtin

namespace GlnArtin

open NumberField Polynomial

/-- The principal modulus generated by `2` in a number field. -/
def modulusTwo (K : Type) [Field K] [NumberField K] : Ideal (𝓞 K) :=
  Ideal.span {((2 : ℕ) : 𝓞 K)}

/-- The modulus `(2)` is nonzero in a number field. -/
theorem modulusTwo_ne_bot (K : Type) [Field K] [NumberField K] :
    modulusTwo K ≠ ⊥ := by
  rw [modulusTwo, Ne, Ideal.span_singleton_eq_bot]
  exact_mod_cast (show (2 : ℕ) ≠ 0 by norm_num)

/-- A concrete nonempty-modulus ray class field for any number field, at `m = (2)`. -/
theorem exists_isRayClassField_modulusTwo (K : Type) [Field K] [NumberField K] :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (IsRayClassFieldDatum K L (modulusTwo K)) :=
  exists_isRayClassField (modulusTwo K) (modulusTwo_ne_bot K)

/-- Concrete ray-class Artin transport at modulus `(2)` for any number field. -/
theorem exists_artinTransport_rayClass_modulusTwo (K : Type) [Field K] [NumberField K] :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassFieldTheory.RayClassGroup (modulusTwo K)))
        (L ≃ₐ[K] L)) :=
  exists_artinTransport_rayClass (modulusTwo K) (modulusTwo_ne_bot K)

/-- Concrete nonempty-modulus ray class field over `ℚ`, at `m = (2)`. -/
theorem exists_isRayClassField_modulusTwo_rat :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra ℚ L),
      Nonempty (IsRayClassFieldDatum ℚ L (modulusTwo ℚ)) :=
  exists_isRayClassField_modulusTwo ℚ

/-- Concrete nonempty-modulus ray class field over `ℚ(√-5)`, at `m = (2)`. -/
theorem exists_isRayClassField_modulusTwo_quad5 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad5 L),
      Nonempty (IsRayClassFieldDatum Quad5 L (modulusTwo Quad5)) :=
  exists_isRayClassField_modulusTwo Quad5

/-- Concrete nonempty-modulus ray class field over the real quadratic `ℚ(√2)`, at `m = (2)`. -/
theorem exists_isRayClassField_modulusTwo_quad2 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad2 L),
      Nonempty (IsRayClassFieldDatum Quad2 L (modulusTwo Quad2)) :=
  exists_isRayClassField_modulusTwo Quad2

end GlnArtin
