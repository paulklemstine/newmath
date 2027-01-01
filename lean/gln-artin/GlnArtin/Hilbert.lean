import ForMathlib.NumberTheory.ClassFieldTheory.Existence.ExistenceTheorem
import RationalScale.HilbertClassField
import RationalScale.ConcreteArtin

/-!
# From global class field theory to the Hilbert-class-field datum

This file instantiates the abstract `RationalScale.HilbertClassField.IsHilbertClassField`
interface using the global existence theorem of class field theory proved in the
`gln` development (`ClassFieldTheory.existence_theorem`), copied under `ForMathlib/`.

For a number field `K` with no real embedding (`NoRealEmbeddings K`), we take the
modulus `m = ⊤` and the subgroup `H = rayIdeals ⊤`.  Because there are no real places,
total positivity is vacuous, and `rayIdeals ⊤` is precisely the subgroup of principal
fractional ideals.  The existence theorem then produces a finite abelian extension
`L/K`, unramified outside `⊤` (i.e. everywhere), with
`Gal(L/K) ≃* IdealGroup K / rayIdeals ⊤ ≃* ClassGroup (𝓞 K)`.
This yields a genuine `IsHilbertClassField K L` and hence an `ArtinTransport`.
-/

noncomputable section

namespace GlnArtin

open NumberField AlgebraicNumberTheory
open scoped Classical

/-- A number field has no real embeddings if there is no ring homomorphism to `ℝ`. -/
def NoRealEmbeddings (K : Type) [Field K] : Prop := ∀ φ : K →+* ℝ, False

variable {K : Type} [Field K] [NumberField K]

/-- For a number field with no real embeddings, the ray ideals modulo `⊤` are
exactly the principal fractional ideals. -/
theorem rayIdeals_top_eq_principalRange (hK : NoRealEmbeddings K) :
    ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) =
      (ClassFieldTheory.principalIdealHom K).range := by
  classical
  apply le_antisymm
  · refine (Subgroup.closure_le _).2 ?_
    rintro d ⟨a, h0, -, -, rfl⟩
    exact ⟨Units.mk0 (a : K) (RingOfIntegers.coe_ne_zero_iff.2 h0), rfl⟩
  · rintro d ⟨x, rfl⟩
    obtain ⟨a, b, hb, hx⟩ := exists_eq_coe_div_coe (K := K) (x : K)
    have ha : a ≠ 0 := by
      rintro rfl
      apply x.ne_zero
      rw [hx]
      simp
    have hxK : (x : K) = (a : K) / (b : K) := hx
    rw [ClassFieldTheory.principalIdealHom_apply, hxK,
      ClassFieldTheory.principalIdeal_coe_div_coe ha hb]
    have hposa : ClassFieldTheory.IsTotallyPositive (a : K) := fun φ => (hK φ).elim
    have hposb : ClassFieldTheory.IsTotallyPositive (b : K) := fun φ => (hK φ).elim
    have ha_mem : ClassFieldTheory.principalIdeal (a : K) ∈
        ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) :=
      ClassFieldTheory.principalIdeal_coe_mem_rayIdeals ha (by simp) hposa
    have hb_mem : ClassFieldTheory.principalIdeal (b : K) ∈
        ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) :=
      ClassFieldTheory.principalIdeal_coe_mem_rayIdeals hb (by simp) hposb
    exact Subgroup.div_mem (ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K))) ha_mem hb_mem

/-- The ideal group modulo principal ideals is the ideal class group. -/
noncomputable def idealClassEquiv (K : Type) [Field K] [NumberField K] :
    ClassFieldTheory.IdealGroup K ⧸ (ClassFieldTheory.principalIdealHom K).range ≃*
      ClassGroup (𝓞 K) := by
  classical
  let e : ClassFieldTheory.IdealGroup K ≃*
      (FractionalIdeal (nonZeroDivisors (𝓞 K)) K)ˣ :=
    MulEquiv.ofBijective (ClassFieldTheory.toFractionalIdeal (K := K))
      ClassFieldTheory.toFractionalIdeal_bijective
  have hmap : (ClassFieldTheory.principalIdealHom K).range.map
      (e : ClassFieldTheory.IdealGroup K →*
        (FractionalIdeal (nonZeroDivisors (𝓞 K)) K)ˣ) =
      (toPrincipalIdeal (𝓞 K) K).range := by
    rw [MonoidHom.map_range]
    refine congrArg MonoidHom.range (MonoidHom.ext fun x => Units.ext ?_)
    rw [coe_toPrincipalIdeal]
    simpa [e, ClassFieldTheory.principalIdealHom_apply] using
      ClassFieldTheory.coe_toFractionalIdeal_principalIdeal (K := K) (x := (x : K)) x.ne_zero
  exact (QuotientGroup.congr _ _ e hmap).trans
    (ClassGroup.equiv (R := 𝓞 K) K).symm

/-- For a field with no real embeddings, quotienting by the ray ideals of `⊤`
gives the ideal class group. -/
noncomputable def quotientRayIdealsEquivClassGroup (hK : NoRealEmbeddings K) :
    ClassFieldTheory.IdealGroup K ⧸
        ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) ≃*
      ClassGroup (𝓞 K) :=
  (QuotientGroup.quotientMulEquivOfEq
      (rayIdeals_top_eq_principalRange hK)).trans (idealClassEquiv K)

/-- **Global class field theory gives Hilbert class fields.**  For every number
field `K` with no real embedding, there exists a finite abelian Galois extension
`L/K`, unramified at every finite prime, with `Gal(L/K) ≃* Cl(𝓞 K)`. -/
theorem exists_isHilbertClassField_of_noRealEmbeddings (hK : NoRealEmbeddings K) :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (RationalScale.HilbertClassField.IsHilbertClassField K L) := by
  classical
  have hm : (⊤ : Ideal (𝓞 K)) ≠ ⊥ := by
    intro h
    have h1 : (1 : 𝓞 K) ∈ (⊥ : Ideal (𝓞 K)) := by rw [← h]; simp
    rw [Ideal.mem_bot] at h1
    exact one_ne_zero h1
  have hcop : ClassFieldTheory.coprimeIdeals (⊤ : Ideal (𝓞 K)) = ⊤ := by
    refine eq_top_iff.2 fun d _ =>
      (ClassFieldTheory.mem_coprimeIdeals _ d).2 fun v hv => ?_
    exact (v.isPrime.ne_top (top_le_iff.1 (Ideal.le_of_dvd hv))).elim
  obtain ⟨L, hField, hNum, hAlg, hAb, hunr, hmap, hker, _hnorm⟩ :=
    ClassFieldTheory.existence_theorem K (⊤ : Ideal (𝓞 K))
      (ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)))
      hm le_rfl (ClassFieldTheory.rayIdeals_le_coprimeIdeals ⊤)
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra K L := hAlg
  letI : IsAbelianGalois K L := hAb
  have hmap' : (ClassFieldTheory.artinMap (K := K) L).range = ⊤ := by
    rw [← Subgroup.map_top (ClassFieldTheory.artinMap (K := K) L), ← hcop]
    exact hmap
  have hker' : (ClassFieldTheory.artinMap (K := K) L).ker =
      ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) := by
    simpa [hcop] using hker
  have hsurj : Function.Surjective (ClassFieldTheory.artinMap (K := K) L) := by
    intro σ
    have hmem : σ ∈ (ClassFieldTheory.artinMap (K := K) L).range := by
      rw [hmap']; trivial
    simpa [MonoidHom.mem_range] using hmem
  have hartin : (L ≃ₐ[K] L) ≃* ClassGroup (𝓞 K) :=
    (QuotientGroup.quotientKerEquivOfSurjective
        (ClassFieldTheory.artinMap (K := K) L) hsurj).symm.trans
      ((QuotientGroup.quotientMulEquivOfEq hker').trans
        (quotientRayIdealsEquivClassGroup hK))
  refine ⟨L, hField, hNum, hAlg, ?_⟩
  refine ⟨{
    finiteDimensional := ?_
    galois := hAb.toIsGalois
    unramified := ?_
    artin := hartin }⟩
  · infer_instance
  · intro Q hQ
    by_cases hQ0 : Q = ⊥
    · subst hQ0
      exact Algebra.isUnramifiedAt_bot
    · let w : NonzeroPrime L := ⟨Q, hQ, hQ0⟩
      have hnot : ¬ (w.under (𝓞 K)).asIdeal ∣ (⊤ : Ideal (𝓞 K)) := by
        intro h
        exact (w.under (𝓞 K)).isPrime.ne_top (top_le_iff.1 (Ideal.le_of_dvd h))
      have hu : Algebra.IsUnramifiedIn (𝓞 L)
          (w.under (𝓞 K)).asIdeal :=
        hunr (w.under (𝓞 K)) hnot
      have hlies : Q.LiesOver (w.under (𝓞 K)).asIdeal := by
        change Q.LiesOver (Q.under (𝓞 K))
        infer_instance
      exact hu Q hQ hlies

/-- **Artin transport from global class field theory.**  Every number field with no
real embedding is equipped (in a finite abelian extension `L/K`) with an abstract
Artin transport `Gal(L/K) ≃* Cl(𝓞 K)`, hence with the transported character and
L-series dictionary of `RationalScale.ArtinTransport`. -/
theorem exists_artinTransport_of_noRealEmbeddings (hK : NoRealEmbeddings K) :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 K))) (L ≃ₐ[K] L)) := by
  obtain ⟨L, hField, hNum, hAlg, ⟨hHCF⟩⟩ :=
    exists_isHilbertClassField_of_noRealEmbeddings (K := K) hK
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra K L := hAlg
  exact ⟨L, hField, hNum, hAlg, ⟨RationalScale.hilbertTransport hHCF⟩⟩
