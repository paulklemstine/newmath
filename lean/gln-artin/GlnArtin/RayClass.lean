import GlnArtin.Hilbert
import ForMathlib.NumberTheory.ClassFieldTheory.RayClassGroup
import RationalScale.ClassGroupApplications

/-!
# Ray class fields, arbitrary Hilbert class fields, and ray-class transport

This file extends the Round-22 construction in three directions.

1. **Ordinary Hilbert class fields for every number field.**  The existence theorem of
   global class field theory accepts any subgroup `H` with `rayIdeals m ≤ H ≤ coprimeIdeals m`.
   Taking `m = ⊤` and `H = (principalIdealHom K).range` (rather than `rayIdeals ⊤`)
   yields the *wide* Hilbert class field for an arbitrary number field `K`, with no
   hypothesis on real embeddings.  The previous `noRealEmbeddings` theorem is retained
   in `GlnArtin/Hilbert.lean`; here `exists_isHilbertClassField` has no such hypothesis.

2. **Ray class fields for every nonempty modulus `m`.**  Taking `H = rayIdeals m` gives a
   finite abelian extension unramified outside `m` together with an Artin isomorphism
   `Gal(L/K) ≃* RayClassGroup m`, where `RayClassGroup m = coprimeIdeals m / rayIdeals m`.
   This is packaged as `IsRayClassFieldDatum` and converted to an `ArtinTransport`
   on `Additive (RayClassGroup m)`.

3. **Formal ray-class convolution/recovery and an analytic interface.**  The finite-group
   ray-class convolution theorem of `RationalScale.ClassGroupApplications` is combined
   with Artin transport and formal Dirichlet inversion, and paired with an abstract
   `RayClassAnalyticInterface` describing the Dirichlet-coefficient side of an analytic
   L-function.  No analytic continuation is asserted; the interface isolates exactly the
   coefficient identity needed to connect Hecke L-series to recovered coefficients.
-/

noncomputable section

namespace GlnArtin

open NumberField AlgebraicNumberTheory
open scoped Classical BigOperators

variable {K : Type} [Field K] [NumberField K]

/-- For any number field and any modulus, ray ideals are principal ideals whose
generator is totally positive and congruent to `1` modulo `m`. -/
theorem rayIdeals_le_principalRange (m : Ideal (𝓞 K)) :
    ClassFieldTheory.rayIdeals m ≤ (ClassFieldTheory.principalIdealHom K).range := by
  refine (Subgroup.closure_le _).2 ?_
  rintro d ⟨a, h0, -, -, rfl⟩
  exact ⟨Units.mk0 (a : K) (RingOfIntegers.coe_ne_zero_iff.2 h0), rfl⟩

/-- **Unconditional Hilbert class field.**  Every number field has a finite abelian
extension unramified at every finite prime with Galois group isomorphic to its ideal
class group, obtained from global CFT by taking modulus `⊤` and subgroup
`principalIdealHom.range`. -/
theorem exists_isHilbertClassField (K : Type) [Field K] [NumberField K] :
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
  have hH : ClassFieldTheory.rayIdeals (⊤ : Ideal (𝓞 K)) ≤
      (ClassFieldTheory.principalIdealHom K).range :=
    rayIdeals_le_principalRange _
  have hHle : (ClassFieldTheory.principalIdealHom K).range ≤
      ClassFieldTheory.coprimeIdeals (⊤ : Ideal (𝓞 K)) := by
    rw [hcop]; exact le_top
  obtain ⟨L, hField, hNum, hAlg, hAb, hunr, hmap, hker, _hnorm⟩ :=
    ClassFieldTheory.existence_theorem K (⊤ : Ideal (𝓞 K))
      (ClassFieldTheory.principalIdealHom K).range hm hH hHle
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra K L := hAlg
  letI : IsAbelianGalois K L := hAb
  have hmap' : (ClassFieldTheory.artinMap (K := K) L).range = ⊤ := by
    rw [← Subgroup.map_top (ClassFieldTheory.artinMap (K := K) L), ← hcop]
    exact hmap
  have hker' : (ClassFieldTheory.artinMap (K := K) L).ker =
      (ClassFieldTheory.principalIdealHom K).range := by
    simpa [hcop] using hker
  have hsurj : Function.Surjective (ClassFieldTheory.artinMap (K := K) L) := by
    intro σ
    have hmem : σ ∈ (ClassFieldTheory.artinMap (K := K) L).range := by
      rw [hmap']; trivial
    simpa [MonoidHom.mem_range] using hmem
  have hartin : (L ≃ₐ[K] L) ≃* ClassGroup (𝓞 K) :=
    (QuotientGroup.quotientKerEquivOfSurjective
        (ClassFieldTheory.artinMap (K := K) L) hsurj).symm.trans
      ((QuotientGroup.quotientMulEquivOfEq hker').trans (idealClassEquiv K))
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

/-- **Unconditional Artin transport.**  Every number field has an Artin transport
`Gal(L/K) ≃* Cl(𝒪_K)` for some finite abelian Hilbert class field `L/K`. -/
theorem exists_artinTransport (K : Type) [Field K] [NumberField K] :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassGroup (𝓞 K))) (L ≃ₐ[K] L)) := by
  obtain ⟨L, hField, hNum, hAlg, ⟨hHCF⟩⟩ := exists_isHilbertClassField K
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra K L := hAlg
  exact ⟨L, hField, hNum, hAlg, ⟨RationalScale.hilbertTransport hHCF⟩⟩

/-- A **ray class field datum** for modulus `m`: an abelian extension unramified outside
`m` with an Artin reciprocity isomorphism `Gal(H/K) ≃* RayClassGroup m`. -/
structure IsRayClassFieldDatum (K H : Type) [Field K] [NumberField K]
    [Field H] [NumberField H] [Algebra K H] (m : Ideal (𝓞 K)) where
  /-- `H/K` is abelian Galois. -/
  abelian : IsAbelianGalois K H
  /-- `H/K` is unramified at primes not dividing `m`. -/
  unramified : ∀ v : NonzeroPrime K, ¬ v.asIdeal ∣ m →
    Algebra.IsUnramifiedIn (𝓞 H) v.asIdeal
  /-- Artin reciprocity identifies the Galois group with the ray class group mod `m`. -/
  artin : (H ≃ₐ[K] H) ≃* ClassFieldTheory.RayClassGroup m

/-- The Artin transport attached to a ray class field datum. -/
def rayClassTransport {H : Type} [Field H] [NumberField H] [Algebra K H]
    {m : Ideal (𝓞 K)} (h : IsRayClassFieldDatum K H m) :
    RationalScale.ArtinTransport
      (Additive (ClassFieldTheory.RayClassGroup m)) (H ≃ₐ[K] H) where
  artin := h.artin.trans
    (MulEquiv.multiplicativeAdditive (H := ClassFieldTheory.RayClassGroup m)).symm

/-- **Ray class field existence** for every nonempty modulus. -/
theorem exists_isRayClassField (m : Ideal (𝓞 K)) (hm : m ≠ ⊥) :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (IsRayClassFieldDatum K L m) := by
  classical
  obtain ⟨L, hField, hNum, hAlg, hAb, hunr, hmap, hker, _hnorm⟩ :=
    ClassFieldTheory.existence_theorem K m (ClassFieldTheory.rayIdeals m)
      hm le_rfl (ClassFieldTheory.rayIdeals_le_coprimeIdeals m)
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra K L := hAlg
  letI : IsAbelianGalois K L := hAb
  let f : ↥(ClassFieldTheory.coprimeIdeals m) →* (L ≃ₐ[K] L) :=
    (ClassFieldTheory.artinMap (K := K) L).comp
      (ClassFieldTheory.coprimeIdeals m).subtype
  have hsurj : Function.Surjective f := by
    intro σ
    have hmem : σ ∈ (ClassFieldTheory.coprimeIdeals m).map
        (ClassFieldTheory.artinMap (K := K) L) := by
      rw [hmap]; trivial
    obtain ⟨d, hd, hfd⟩ := hmem
    exact ⟨⟨d, hd⟩, hfd⟩
  have hkerf : f.ker =
      (ClassFieldTheory.rayIdeals m).subgroupOf (ClassFieldTheory.coprimeIdeals m) := by
    ext x
    constructor
    · intro hx
      have hxmem : (x : ClassFieldTheory.IdealGroup K) ∈
          (ClassFieldTheory.artinMap (K := K) L).ker ⊓
            ClassFieldTheory.coprimeIdeals m := by
        refine ⟨?_, x.2⟩
        exact MonoidHom.mem_ker.mp hx
      rw [hker] at hxmem
      exact hxmem
    · intro hx
      apply MonoidHom.mem_ker.mpr
      have hxmem : (x : ClassFieldTheory.IdealGroup K) ∈
          (ClassFieldTheory.artinMap (K := K) L).ker ⊓
            ClassFieldTheory.coprimeIdeals m := by
        rw [hker]
        exact hx
      exact hxmem.1
  let e : (L ≃ₐ[K] L) ≃* ClassFieldTheory.RayClassGroup m :=
    (QuotientGroup.quotientKerEquivOfSurjective f hsurj).symm.trans
      (QuotientGroup.quotientMulEquivOfEq hkerf)
  refine ⟨L, hField, hNum, hAlg, ?_⟩
  exact ⟨{ abelian := hAb, unramified := hunr, artin := e }⟩

/-- **Ray class Artin transport** for every nonempty modulus. -/
theorem exists_artinTransport_rayClass (m : Ideal (𝓞 K)) (hm : m ≠ ⊥) :
    ∃ (L : Type) (_ : Field L) (_ : NumberField L) (_ : Algebra K L),
      Nonempty (RationalScale.ArtinTransport
        (Additive (ClassFieldTheory.RayClassGroup m)) (L ≃ₐ[K] L)) := by
  obtain ⟨L, hField, hNum, hAlg, ⟨hR⟩⟩ := exists_isRayClassField (K := K) m hm
  letI : Field L := hField
  letI : NumberField L := hNum
  letI : Algebra K L := hAlg
  exact ⟨L, hField, hNum, hAlg, ⟨rayClassTransport hR⟩⟩

/-- The ray class group modulo a nonempty modulus is finite. -/
theorem finite_rayClassGroup (m : Ideal (𝓞 K)) (hm : m ≠ ⊥) :
    Finite (ClassFieldTheory.RayClassGroup m) := by
  classical
  haveI : (ClassFieldTheory.rayIdeals m).IsFiniteRelIndex
      (ClassFieldTheory.coprimeIdeals m) :=
    (Subgroup.isFiniteRelIndex_iff_relIndex_ne_zero).2
      (ClassFieldTheory.relIndex_rayIdeals_ne_zero m hm)
  infer_instance

/-- A bundled `Fintype` instance for the ray class group modulo a nonempty modulus
(the quotient's base type is a subtype of the ideal group, so this is noncomputable). -/
noncomputable def rayClassGroupFintype (m : Ideal (𝓞 K)) (hm : m ≠ ⊥) :
    Fintype (ClassFieldTheory.RayClassGroup m) := by
  classical
  haveI := finite_rayClassGroup (K := K) m hm
  exact Fintype.ofFinite _

/-- A class recording that a modulus ideal is nonzero, used to register the finite
ray class group as a typeclass instance. -/
class NonzeroModulus (m : Ideal (𝓞 K)) : Prop where
  ne_bot : m ≠ ⊥

lemma NonzeroModulus.ne_bot' {m : Ideal (𝓞 K)} [h : NonzeroModulus m] : m ≠ ⊥ :=
  h.ne_bot

/-- A bundled `Fintype` instance for the additive ray class group modulo a nonempty
modulus. -/
noncomputable def rayClassAdditiveFintype (m : Ideal (𝓞 K)) (hm : m ≠ ⊥) :
    Fintype (Additive (ClassFieldTheory.RayClassGroup m)) := by
  classical
  haveI := rayClassGroupFintype (K := K) m hm
  haveI : Finite (Additive (ClassFieldTheory.RayClassGroup m)) := inferInstance
  exact Fintype.ofFinite _

noncomputable instance instFiniteRayClassGroup (m : Ideal (𝓞 K)) [NonzeroModulus m] :
    Finite (ClassFieldTheory.RayClassGroup m) :=
  finite_rayClassGroup m NonzeroModulus.ne_bot

noncomputable instance instFintypeAdditiveRayClassGroup (m : Ideal (𝓞 K))
    [NonzeroModulus m] :
    Fintype (Additive (ClassFieldTheory.RayClassGroup m)) :=
  rayClassAdditiveFintype m NonzeroModulus.ne_bot

/-- Formula-level ray-class convolution theorem, transported along an Artin isomorphism. -/
theorem rayClass_galoisL_transportChar
    {H : Type} [Field H] [NumberField H] [Algebra K H]
    {m : Ideal (𝓞 K)} [NonzeroModulus m] (h : IsRayClassFieldDatum K H m)
    (zeta : Additive (ClassFieldTheory.RayClassGroup m) → ℕ → ℂ)
    (χ : AddChar (Additive (ClassFieldTheory.RayClassGroup m)) ℂ) :
    letI : IsAbelianGalois K H := h.abelian
    letI : Fintype (H ≃ₐ[K] H) := inferInstance
    RationalScale.ArtinTransport.galoisL (rayClassTransport h) zeta
        (RationalScale.ArtinTransport.transportChar (rayClassTransport h) χ) =
      RationalScale.ArtinTransport.classL zeta χ := by
  letI : IsAbelianGalois K H := h.abelian
  letI : Fintype (H ≃ₐ[K] H) := inferInstance
  exact RationalScale.ArtinTransport.galoisL_transportChar (rayClassTransport h) zeta χ

/-- Formal ideal-pair recovery of ray-class L-coefficients, transported to the
Galois side of a ray class field datum. -/
theorem rayClass_artin_formalL_recovery
    {H : Type} [Field H] [NumberField H] [Algebra K H]
    {m : Ideal (𝓞 K)} [NonzeroModulus m] (h : IsRayClassFieldDatum K H m)
    (zeta P : Additive (ClassFieldTheory.RayClassGroup m) → ℕ → ℂ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (Additive (ClassFieldTheory.RayClassGroup m)) ℂ)
    (n : ℕ) (hn : n ≠ 0) :
    letI : IsAbelianGalois K H := h.abelian
    letI : Fintype (H ≃ₐ[K] H) := inferInstance
    RationalScale.formalLhat zeta χ n =
        RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
          (RationalScale.formalPhat P χ) (n ^ 4) ∧
      RationalScale.ArtinTransport.galoisL (rayClassTransport h) zeta
          (RationalScale.ArtinTransport.transportChar (rayClassTransport h) χ) n =
        RationalScale.formalLhat zeta χ n := by
  letI : IsAbelianGalois K H := h.abelian
  letI : Fintype (H ≃ₐ[K] H) := inferInstance
  exact RationalScale.ArtinTransport.artin_formalL_recovery
    (rayClassTransport h) zeta P hconv hP1 χ n hn

/-- Abstract analytic interface for ray-class L-functions: an analytic function for each
ray-class character together with its Dirichlet coefficient sequence and the Dirichlet
series identity on `Re s > 1`. -/
structure RayClassAnalyticInterface (G : Type) [AddCommGroup G] where
  /-- The analytic L-function of a class-group character. -/
  L : AddChar G ℂ → ℂ → ℂ
  /-- Its Dirichlet coefficients. -/
  coeff : AddChar G ℂ → ℕ → ℂ
  /-- Dirichlet series representation on the half-plane `Re s > 1`. -/
  hasSum_dirichlet : ∀ (χ : AddChar G ℂ) (s : ℂ), 1 < s.re →
    HasSum (fun n : ℕ => coeff χ n * (n : ℂ) ^ (-s)) (L χ s)

/-- If an analytic ray-class interface has coefficients equal to the class-group twists
of partial-zeta coefficients, then its coefficients are recovered by formal division and
agree with the Artin-transported Galois-side L-coefficients. -/
theorem rayClass_analytic_recovery
    {H : Type} [Field H] [NumberField H] [Algebra K H]
    {m : Ideal (𝓞 K)} [NonzeroModulus m] (h : IsRayClassFieldDatum K H m)
    (I : RayClassAnalyticInterface (Additive (ClassFieldTheory.RayClassGroup m)))
    (zeta P : Additive (ClassFieldTheory.RayClassGroup m) → ℕ → ℂ)
    (hcoeff : ∀ χ, I.coeff χ =
      RationalScale.ArtinTransport.classL zeta χ)
    (hconv : ∀ k, RationalScale.idealPairQ zeta k =
      RationalScale.idealPairR zeta P k)
    (hP1 : RationalScale.coeffNormalized P)
    (χ : AddChar (Additive (ClassFieldTheory.RayClassGroup m)) ℂ)
    (n : ℕ) (hn : n ≠ 0) :
    letI : IsAbelianGalois K H := h.abelian
    letI : Fintype (H ≃ₐ[K] H) := inferInstance
    I.coeff χ n = RationalScale.dirQuot (RationalScale.formalQhat zeta χ)
        (RationalScale.formalPhat P χ) (n ^ 4) ∧
      I.coeff χ n = RationalScale.ArtinTransport.galoisL (rayClassTransport h) zeta
        (RationalScale.ArtinTransport.transportChar (rayClassTransport h) χ) n := by
  letI : IsAbelianGalois K H := h.abelian
  letI : Fintype (H ≃ₐ[K] H) := inferInstance
  have hrec := rayClass_artin_formalL_recovery (K := K) (H := H) h zeta P hconv hP1 χ n hn
  constructor
  · rw [hcoeff χ]
    exact hrec.1
  · rw [hcoeff χ]
    exact hrec.2.symm

end GlnArtin
