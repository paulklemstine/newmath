import GlnArtin.Hilbert

/-!
# Concrete totally imaginary number fields

We provide three concrete tests of the global-CFT construction of Hilbert class fields:
`ℚ(ζ₃) = CyclotomicField 3 ℚ`, and the imaginary quadratic fields
`ℚ(√-5) = AdjoinRoot (X² + 5)` and `ℚ(√-23) = AdjoinRoot (X² + 23)`.
For each we prove that there is no ring homomorphism to `ℝ`, apply
`exists_isHilbertClassField_of_noRealEmbeddings`, and obtain both a Hilbert class
field datum and an `ArtinTransport`.
-/

noncomputable section

namespace GlnArtin

open NumberField Polynomial
open scoped Classical

/-- A totally complex number field has no real embedding. -/
theorem noRealEmbeddings_of_isTotallyComplex (K : Type) [Field K] [NumberField K]
    [IsTotallyComplex K] : NoRealEmbeddings K := by
  intro φ
  let ψ : K →+* ℂ := (algebraMap ℝ ℂ).comp φ
  have hreal : NumberField.ComplexEmbedding.IsReal ψ := by
    rw [NumberField.ComplexEmbedding.isReal_iff]
    ext x
    simp [ψ]
  exact IsTotallyComplex.complexEmbedding_not_isReal ψ hreal

/-- `X^2 + d` is irreducible over `ℚ` for rational `d > 0`. -/
theorem irreducible_X_sq_add_C {d : ℚ} (hd : 0 < d) :
    Irreducible ((X : ℚ[X]) ^ 2 + C d) := by
  have hdeg : ((X : ℚ[X]) ^ 2 + C d).natDegree = 2 := by
    rw [Polynomial.natDegree_X_pow_add_C]
  rw [Polynomial.irreducible_iff_roots_eq_zero_of_degree_le_three
    (by rw [hdeg]) (by rw [hdeg]; norm_num)]
  apply Multiset.eq_zero_of_forall_notMem
  intro x hx
  have hne : ((X : ℚ[X]) ^ 2 + C d) ≠ 0 := by
    intro h
    rw [h] at hdeg
    simp at hdeg
  rw [Polynomial.mem_roots hne, Polynomial.IsRoot] at hx
  simp only [Polynomial.eval_add, Polynomial.eval_pow, Polynomial.eval_X,
    Polynomial.eval_C] at hx
  nlinarith [sq_nonneg x]

/-- An algebro-geometric version of `AdjoinRoot (X^2 + d)` has no real embedding
when `d > 0`. -/
theorem noRealEmbeddings_adjoinRoot_X_sq_add (d : ℚ) (hd : 0 < d)
    [Fact (Irreducible ((X : ℚ[X]) ^ 2 + C d))] :
    NoRealEmbeddings (AdjoinRoot ((X : ℚ[X]) ^ 2 + C d)) := by
  intro φ
  let f : ℚ[X] := (X : ℚ[X]) ^ 2 + C d
  let r : AdjoinRoot f := AdjoinRoot.root f
  have hroot := AdjoinRoot.eval₂_root (f := f)
  have hφ := congrArg φ hroot
  rw [map_zero, Polynomial.hom_eval₂] at hφ
  have hcomp : φ.comp (AdjoinRoot.of f) = algebraMap ℚ ℝ :=
    RingHom.ext_rat _ _
  rw [hcomp] at hφ
  simp only [f, Polynomial.eval₂_add, Polynomial.eval₂_pow, Polynomial.eval₂_X,
    Polynomial.eval₂_C] at hφ
  have hφ' : (φ r) ^ 2 + algebraMap ℚ ℝ d = 0 := by simpa [r, f] using hφ
  have hdR : (0 : ℝ) < (d : ℝ) := by exact_mod_cast hd
  have hd' : (0 : ℝ) < algebraMap ℚ ℝ d := by simpa using hdR
  nlinarith [sq_nonneg (φ r), hd']

instance fact_irreducible_X_sq_add_five :
    Fact (Irreducible ((X : ℚ[X]) ^ 2 + C 5)) :=
  ⟨irreducible_X_sq_add_C (by norm_num)⟩

instance fact_irreducible_X_sq_add_twentyThree :
    Fact (Irreducible ((X : ℚ[X]) ^ 2 + C 23)) :=
  ⟨irreducible_X_sq_add_C (by norm_num)⟩

/-- `ℚ(√-5)` as a concrete `AdjoinRoot` model. -/
abbrev Quad5 : Type := AdjoinRoot ((X : ℚ[X]) ^ 2 + C 5)

/-- `ℚ(√-23)` as a concrete `AdjoinRoot` model. -/
abbrev Quad23 : Type := AdjoinRoot ((X : ℚ[X]) ^ 2 + C 23)

theorem noRealEmbeddings_quad5 : NoRealEmbeddings Quad5 :=
  noRealEmbeddings_adjoinRoot_X_sq_add 5 (by norm_num)

theorem noRealEmbeddings_quad23 : NoRealEmbeddings Quad23 :=
  noRealEmbeddings_adjoinRoot_X_sq_add 23 (by norm_num)

/-- `ℚ(ζ₃)` is totally complex. -/
theorem isTotallyComplex_cyclotomic3 : IsTotallyComplex (CyclotomicField 3 ℚ) := by
  haveI : IsCyclotomicExtension {3} ℚ (CyclotomicField 3 ℚ) :=
    CyclotomicField.isCyclotomicExtension (n := 3) (K := ℚ)
  exact IsCyclotomicExtension.Rat.isTotallyComplex (K := CyclotomicField 3 ℚ) (n := 3)
    (by norm_num)

/-- `ℚ(ζ₃)` has no real embedding. -/
theorem noRealEmbeddings_cyclotomic3 :
    NoRealEmbeddings (CyclotomicField 3 ℚ) :=
  @noRealEmbeddings_of_isTotallyComplex (CyclotomicField 3 ℚ) _ _
    isTotallyComplex_cyclotomic3

/-- A Hilbert class field datum for `ℚ(√-5)` exists by global CFT. -/
theorem exists_isHilbertClassField_quad5 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad5 L),
      Nonempty (RationalScale.HilbertClassField.IsHilbertClassField Quad5 L) :=
  exists_isHilbertClassField_of_noRealEmbeddings noRealEmbeddings_quad5

/-- A Hilbert class field datum for `ℚ(√-23)` exists by global CFT. -/
theorem exists_isHilbertClassField_quad23 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad23 L),
      Nonempty (RationalScale.HilbertClassField.IsHilbertClassField Quad23 L) :=
  exists_isHilbertClassField_of_noRealEmbeddings noRealEmbeddings_quad23

/-- An Artin transport for `ℚ(√-5)` exists by global CFT. -/
theorem exists_artinTransport_quad5 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad5 L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 Quad5))) (L ≃ₐ[Quad5] L)) :=
  exists_artinTransport_of_noRealEmbeddings noRealEmbeddings_quad5

/-- An Artin transport for `ℚ(√-23)` exists by global CFT. -/
theorem exists_artinTransport_quad23 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad23 L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 Quad23))) (L ≃ₐ[Quad23] L)) :=
  exists_artinTransport_of_noRealEmbeddings noRealEmbeddings_quad23

/-- A Hilbert class field datum for `ℚ(ζ₃)` exists by global CFT. -/
theorem exists_isHilbertClassField_cyclotomic3 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra (CyclotomicField 3 ℚ) L),
      Nonempty (RationalScale.HilbertClassField.IsHilbertClassField
        (CyclotomicField 3 ℚ) L) :=
  exists_isHilbertClassField_of_noRealEmbeddings noRealEmbeddings_cyclotomic3

/-- An Artin transport for `ℚ(ζ₃)` exists by global CFT. -/
theorem exists_artinTransport_cyclotomic3 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra (CyclotomicField 3 ℚ) L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 (CyclotomicField 3 ℚ))))
        (L ≃ₐ[CyclotomicField 3 ℚ] L)) :=
  exists_artinTransport_of_noRealEmbeddings noRealEmbeddings_cyclotomic3
