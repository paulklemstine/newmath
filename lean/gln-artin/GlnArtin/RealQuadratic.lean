import GlnArtin.RayClass

/-!
# Real quadratic fields, real places, and the narrow/wide distinction

The Round-22 development handled totally imaginary fields by observing that total
positivity is vacuous there.  This file tests the opposite extreme: real quadratic
fields `ℚ(√2)` and `ℚ(√5)`, for which `NoRealEmbeddings` is *false*.

The main findings formalized here are:

* `not_noRealEmbeddings_quad2` / `not_noRealEmbeddings_realQuad5`: explicit ring
  homomorphisms into `ℝ` (evaluation at `√2`, `√5`).
* Ordinary Hilbert class fields and Artin transports exist unconditionally for these
  fields via `GlnArtin.exists_isHilbertClassField` / `exists_artinTransport`, using
  the subgroup `principalIdealHom.range` rather than `rayIdeals ⊤`.
* The `rayIdeals ⊤` construction still gives a genuine **narrow** ray class field
  (`exists_isRayClassField` at `m = ⊤`), with Galois group the narrow ray class group
  `RayClassGroup ⊤`, which maps to the ordinary class group.  A conditional theorem
  `isHilbertClassField_of_rayIdeals_top_eq` upgrades a modulus-`⊤` ray class datum to a
  Hilbert class field datum exactly when `rayIdeals ⊤ = principalIdealHom.range`, i.e.
  when every principal ideal admits a totally positive generator.  In general this
  fails (the sign/unit obstruction), which is the formal shadow of the real-place and
  narrow-class-group caveat.

No regulator or unit computation is asserted.
-/

noncomputable section

namespace GlnArtin

open NumberField Polynomial AlgebraicNumberTheory
open scoped Classical

/-- `X^2 - 2` is irreducible over `ℚ`. -/
theorem irreducible_X_sq_sub_two : Irreducible ((X : ℚ[X]) ^ 2 - C 2) := by
  have hdeg : ((X : ℚ[X]) ^ 2 - C 2).natDegree = 2 := by
    rw [Polynomial.natDegree_X_pow_sub_C]
  rw [Polynomial.irreducible_iff_roots_eq_zero_of_degree_le_three
    (by rw [hdeg]) (by rw [hdeg]; norm_num)]
  apply Multiset.eq_zero_of_forall_notMem
  intro x hx
  have hne : ((X : ℚ[X]) ^ 2 - C 2) ≠ 0 := by
    intro h
    rw [h] at hdeg
    simp at hdeg
  rw [Polynomial.mem_roots hne, Polynomial.IsRoot] at hx
  simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X,
    Polynomial.eval_C] at hx
  apply show ¬ IsSquare (2 : ℚ) by norm_num
  exact ⟨x, by nlinarith⟩

/-- `X^2 - 5` is irreducible over `ℚ`. -/
theorem irreducible_X_sq_sub_five : Irreducible ((X : ℚ[X]) ^ 2 - C 5) := by
  have hdeg : ((X : ℚ[X]) ^ 2 - C 5).natDegree = 2 := by
    rw [Polynomial.natDegree_X_pow_sub_C]
  rw [Polynomial.irreducible_iff_roots_eq_zero_of_degree_le_three
    (by rw [hdeg]) (by rw [hdeg]; norm_num)]
  apply Multiset.eq_zero_of_forall_notMem
  intro x hx
  have hne : ((X : ℚ[X]) ^ 2 - C 5) ≠ 0 := by
    intro h
    rw [h] at hdeg
    simp at hdeg
  rw [Polynomial.mem_roots hne, Polynomial.IsRoot] at hx
  simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X,
    Polynomial.eval_C] at hx
  apply show ¬ IsSquare (5 : ℚ) by norm_num
  exact ⟨x, by nlinarith⟩

instance fact_irreducible_X_sq_sub_two :
    Fact (Irreducible ((X : ℚ[X]) ^ 2 - C 2)) :=
  ⟨irreducible_X_sq_sub_two⟩

instance fact_irreducible_X_sq_sub_five :
    Fact (Irreducible ((X : ℚ[X]) ^ 2 - C 5)) :=
  ⟨irreducible_X_sq_sub_five⟩

/-- `ℚ(√2)` as a concrete `AdjoinRoot` model. -/
abbrev Quad2 : Type := AdjoinRoot ((X : ℚ[X]) ^ 2 - C 2)

/-- `ℚ(√5)` as a concrete `AdjoinRoot` model. -/
abbrev RealQuad5 : Type := AdjoinRoot ((X : ℚ[X]) ^ 2 - C 5)

/-- Evaluation at `√2` gives a real embedding of `ℚ(√2)`. -/
def realEmbedding_quad2 : Quad2 →+* ℝ :=
  AdjoinRoot.lift (algebraMap ℚ ℝ) (Real.sqrt 2) (by
    simp [eval₂_sub, eval₂_pow])

/-- Evaluation at `√5` gives a real embedding of `ℚ(√5)`. -/
def realEmbedding_realQuad5 : RealQuad5 →+* ℝ :=
  AdjoinRoot.lift (algebraMap ℚ ℝ) (Real.sqrt 5) (by
    simp [eval₂_sub, eval₂_pow])

/-- `NoRealEmbeddings` fails for `ℚ(√2)`. -/
theorem not_noRealEmbeddings_quad2 : ¬ NoRealEmbeddings Quad2 :=
  fun h => h realEmbedding_quad2

/-- `NoRealEmbeddings` fails for `ℚ(√5)`. -/
theorem not_noRealEmbeddings_realQuad5 : ¬ NoRealEmbeddings RealQuad5 :=
  fun h => h realEmbedding_realQuad5

/-- The degree of `ℚ(√2)` over `ℚ` is two. -/
theorem finrank_quad2 : Module.finrank ℚ Quad2 = 2 := by
  have hf : ((X : ℚ[X]) ^ 2 - C 2) ≠ 0 := by
    intro h
    have := congrArg Polynomial.natDegree h
    simp [Polynomial.natDegree_X_pow_sub_C] at this
  rw [(AdjoinRoot.powerBasis hf).finrank, AdjoinRoot.powerBasis_dim,
    Polynomial.natDegree_X_pow_sub_C]

/-- The degree of `ℚ(√5)` over `ℚ` is two. -/
theorem finrank_realQuad5 : Module.finrank ℚ RealQuad5 = 2 := by
  have hf : ((X : ℚ[X]) ^ 2 - C 5) ≠ 0 := by
    intro h
    have := congrArg Polynomial.natDegree h
    simp [Polynomial.natDegree_X_pow_sub_C] at this
  rw [(AdjoinRoot.powerBasis hf).finrank, AdjoinRoot.powerBasis_dim,
    Polynomial.natDegree_X_pow_sub_C]

/-- Ordinary Hilbert class fields exist for the real quadratic field `ℚ(√2)`. -/
theorem exists_isHilbertClassField_quad2 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad2 L),
      Nonempty (RationalScale.HilbertClassField.IsHilbertClassField Quad2 L) :=
  exists_isHilbertClassField Quad2

/-- Ordinary Hilbert class fields exist for the real quadratic field `ℚ(√5)`. -/
theorem exists_isHilbertClassField_realQuad5 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra RealQuad5 L),
      Nonempty (RationalScale.HilbertClassField.IsHilbertClassField RealQuad5 L) :=
  exists_isHilbertClassField RealQuad5

/-- Ordinary Artin transports exist for `ℚ(√2)`. -/
theorem exists_artinTransport_quad2 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad2 L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 Quad2))) (L ≃ₐ[Quad2] L)) :=
  exists_artinTransport Quad2

/-- Ordinary Artin transports exist for `ℚ(√5)`. -/
theorem exists_artinTransport_realQuad5 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra RealQuad5 L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 RealQuad5))) (L ≃ₐ[RealQuad5] L)) :=
  exists_artinTransport RealQuad5

/-- The top ideal is nonzero. -/
theorem ideal_top_ne_bot (K : Type) [Field K] [NumberField K] :
    (⊤ : Ideal (𝓞 K)) ≠ ⊥ := by
  intro h
  have h1 : (1 : 𝓞 K) ∈ (⊥ : Ideal (𝓞 K)) := by rw [← h]; simp
  rw [Ideal.mem_bot] at h1
  exact one_ne_zero h1

/-- **Narrow ray class field** of modulus `⊤` for any number field: a finite abelian
extension unramified at every finite prime whose Galois group is the narrow ray class
group `RayClassGroup ⊤`. -/
theorem exists_narrowRayClassField (K : Type) [Field K] [NumberField K] :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (IsRayClassFieldDatum K L (⊤ : Ideal (𝓞 K))) :=
  exists_isRayClassField (⊤ : Ideal (𝓞 K)) (ideal_top_ne_bot K)

/-- The narrow ray class field of modulus `⊤` for `ℚ(√2)`. -/
theorem exists_narrowRayClassField_quad2 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra Quad2 L),
      Nonempty (IsRayClassFieldDatum Quad2 L (⊤ : Ideal (𝓞 Quad2))) :=
  exists_narrowRayClassField Quad2

/-- The narrow ray class field of modulus `⊤` for `ℚ(√5)`. -/
theorem exists_narrowRayClassField_realQuad5 :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra RealQuad5 L),
      Nonempty (IsRayClassFieldDatum RealQuad5 L (⊤ : Ideal (𝓞 RealQuad5))) :=
  exists_narrowRayClassField RealQuad5

/-- **Conditional elimination of the narrow/wide gap.**  If `rayIdeals ⊤` equals the
group of all principal ideals, then any modulus-`⊤` ray class field datum is a
Hilbert class field datum (with the Artin isomorphism composed with the quotient
isomorphism to `ClassGroup`). -/
theorem isHilbertClassField_of_rayIdeals_top_eq
    {K H : Type} [Field K] [NumberField K] [Field H] [NumberField H] [Algebra K H]
    (hEq : ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) =
      (ClassFieldTheory.principalIdealHom K).range)
    (h : IsRayClassFieldDatum K H (⊤ : Ideal (𝓞 K))) :
    Nonempty (RationalScale.HilbertClassField.IsHilbertClassField K H) := by
  classical
  letI : IsAbelianGalois K H := h.abelian
  have hcop : ClassFieldTheory.coprimeIdeals (⊤ : Ideal (𝓞 K)) = ⊤ := by
    refine eq_top_iff.2 fun d _ =>
      (ClassFieldTheory.mem_coprimeIdeals _ d).2 fun v hv => ?_
    exact (v.isPrime.ne_top (top_le_iff.1 (Ideal.le_of_dvd hv))).elim
  let C := ClassFieldTheory.coprimeIdeals (⊤ : Ideal (𝓞 K))
  have hsurjC : Function.Surjective (Subgroup.subtype C) := by
    intro x
    refine ⟨⟨x, ?_⟩, rfl⟩
    change x ∈ ClassFieldTheory.coprimeIdeals (⊤ : Ideal (𝓞 K))
    rw [hcop]; trivial
  let eC : ↥C ≃* ClassFieldTheory.IdealGroup K :=
    MulEquiv.ofBijective (Subgroup.subtype C)
      ⟨Subtype.val_injective, hsurjC⟩
  let G' : Subgroup ↥C :=
    (ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K))).subgroupOf C
  have hmap : G'.map (eC : ↥C →* ClassFieldTheory.IdealGroup K) =
      ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) := by
    ext x
    constructor
    · rintro ⟨y, hy, rfl⟩
      exact hy
    · intro hx
      refine ⟨⟨x, ?_⟩, hx, rfl⟩
      change x ∈ ClassFieldTheory.coprimeIdeals (⊤ : Ideal (𝓞 K))
      rw [hcop]; trivial
  have hquot : ClassFieldTheory.RayClassGroup (⊤ : Ideal (𝓞 K)) ≃*
      ClassFieldTheory.IdealGroup K ⧸
        ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) :=
    QuotientGroup.congr G' (ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K))) eC hmap
  have hartin : (H ≃ₐ[K] H) ≃* ClassGroup (𝓞 K) :=
    h.artin.trans (hquot.trans ((QuotientGroup.quotientMulEquivOfEq hEq).trans
      (idealClassEquiv K)))
  refine ⟨{
    finiteDimensional := inferInstance
    galois := h.abelian.toIsGalois
    unramified := ?_
    artin := hartin }⟩
  intro Q hQ
  by_cases hQ0 : Q = ⊥
  · subst hQ0
    exact Algebra.isUnramifiedAt_bot
  · let w : NonzeroPrime H := ⟨Q, hQ, hQ0⟩
    have hnot : ¬ (w.under (𝓞 K)).asIdeal ∣ (⊤ : Ideal (𝓞 K)) := by
      intro hd
      exact (w.under (𝓞 K)).isPrime.ne_top (top_le_iff.1 (Ideal.le_of_dvd hd))
    have hu := h.unramified (w.under (𝓞 K)) hnot
    have hlies : Q.LiesOver (w.under (𝓞 K)).asIdeal := by
      change Q.LiesOver (Q.under (𝓞 K))
      infer_instance
    exact hu Q hQ hlies

/-- For totally imaginary fields, the conditional hypothesis of
`isHilbertClassField_of_rayIdeals_top_eq` is discharged by
`GlnArtin.rayIdeals_top_eq_principalRange`; hence narrow and wide class fields agree. -/
theorem isHilbertClassField_of_noRealEmbeddings
    {K H : Type} [Field K] [NumberField K] [Field H] [NumberField H] [Algebra K H]
    (hK : NoRealEmbeddings K)
    (h : IsRayClassFieldDatum K H (⊤ : Ideal (𝓞 K))) :
    Nonempty (RationalScale.HilbertClassField.IsHilbertClassField K H) :=
  isHilbertClassField_of_rayIdeals_top_eq (rayIdeals_top_eq_principalRange hK) h

end GlnArtin
