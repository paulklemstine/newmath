import Mathlib
import Definitions.Def_ReciprocityTheory_NeutralLocalFields_HilbertClassField
import Definitions.Def_P2M_Def_Development_AbelianVarietyTheory_PublishedTheorems_AutomorphicForms__ExistsUniqueHcharOfFiniteOrder_ea3c3b0616a9bf04
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_FoundationProofs_MemConnectedComponentOfOneOfPos
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_DenseRangeUnits
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_AbsoluteGaloisAbelianizationEqOneOfMemOpenSubgro
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_IsOpenIdeleSubgroupContainsCongruenceUnits
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_FrobeniusRestrictScalarsPowModInertia
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_IntValuationNormEqSumResidueDegreeMul
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_NormCloseToOneOfCloseAbovePlace
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_IwasawaDecomposition_ExistsFinsetPlacesOverFinsetPlaces
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_SatakeParameters_ExistsIdeleClassGroupHomOpenKernel
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_SatakeParameters_InertiaElementEqOneOrLiesAboveFinitePlace
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_DecoratedLatticeProofs_ExistsNormNearNegOneAtRealPlaceStatement
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_DecoratedLatticeProofs_InfIdeleNegOneNotMemClosurePrincipalIdentityCompStatement
import Definitions.Def_Development_AbelianVarietyTheory_Proofs_DecoratedLatticeProofs_HilbertClassFieldOfGlobalArtinReciprocity
import Theorems.Thm_GlobalTheory_HilbertFromArtin_art_sign_eq
import Theorems.Thm_GlobalTheory_HilbertFromArtin_classHom_surjective
import Theorems.Thm_GlobalTheory_HilbertFromArtin_mem_ine_iff
import Theorems.Thm_GlobalTheory_HilbertFromArtin_mem_hilbertSubgroup
import Theorems.Thm_Formalism_FrobeniusOrbits_Final_frob
import Theorems.Thm_GlobalTheory_HeckeGal_IsLAdicOf_frob
import Theorems.Thm_GlobalTheory_HeckeGal_toAb_surjective
import Theorems.Thm_GlobalTheory_IdeleClass_classHom_eq_one_of_mem_unitIdl
import Theorems.Thm_GlobalTheory_IdeleClass_classHom_localIdele_unif
import Theorems.Thm_GlobalTheory_IdeleClass_diagUnits_range_le_ker
import Theorems.Thm_GlobalTheory_IdeleClass_infConn_le_unitIdl
import Theorems.Thm_GlobalTheory_IdeleClass_localIdele_mem_unitIdl
import Theorems.Thm_GlobalTheory_IdeleClass_unitIdl_le_ker
import Theorems.Thm_GlobalTheory_Mem_UnitOpen_isOpen_unitIdl
import Theorems.Thm_GlobalTheory_inertiaEl_eq_one_or_liesAbove
import Theorems.Thm_ReciprocityTheory_Neutral_Bridge_HCF_mem_inertia_map_iff


-- BEGIN pinned source Lake options
set_option autoImplicit false
set_option maxHeartbeats 4000000
set_option maxSynthPendingDepth 3
set_option pp.unicode.fun true
set_option relaxedAutoImplicit false
-- END pinned source Lake options
set_option autoImplicit false
noncomputable section
open NumberField IsDedekindDomain Neutral.B1 ReciprocityTheory.Neutral.Bridge.HCFR Formalism.ConjugateSelfDual ReciprocityTheory.Gal Formalism.L2.Host GlobalTheory.HeckeGal
open GlobalTheory.NormCompat Neutral.HilbertClassField
open GlobalTheory.HilbertFromArtin
namespace GlobalTheory.Published.GlobalArtinReciprocity
theorem _root_.solution :
    GlobalTheory.Published.GlobalArtinReciprocity → Neutral.HilbertClassField.Statement := by
  intro H E Ω _ _ _ _ _
  obtain ⟨art, ha⟩ := H E Ω
  let cl := GlobalTheory.Mem.UnitIndex.classHom E
  have hclo : IsOpen (cl.ker : Set (Ideles E)) :=
    Subgroup.isOpen_mono (GlobalTheory.IdeleClass.unitIdl_le_ker E) GlobalTheory.Mem.UnitOpen.isOpen_unitIdl
  have hker : art.ker ≤ cl.ker := by
    rw [ha.ker]
    exact Subgroup.topologicalClosure_minimal _ (sup_le (GlobalTheory.IdeleClass.diagUnits_range_le_ker E)
      ((GlobalTheory.IdeleClass.infConn_le_unitIdl E).trans (GlobalTheory.IdeleClass.unitIdl_le_ker E)))
      (Subgroup.isClosed_of_isOpen _ hclo)
  let ρ := art.liftOfSurjective ha.quot.surjective ⟨cl, hker⟩
  have hρ : ∀ x, ρ (art x) = cl x := fun x => art.liftOfRightInverse_comp_apply _ _ ⟨cl, hker⟩ x
  have hρo : IsOpen (ρ.ker : Set (Gab E Ω)) := by
    rw [← ha.quot.isQuotientMap.isOpen_preimage]
    convert hclo using 1
    ext x
    rw [Set.mem_preimage, SetLike.mem_coe, SetLike.mem_coe, MonoidHom.mem_ker, hρ, MonoidHom.mem_ker]
  let ψ : (Ω ≃ₐ[E] Ω) →* ClassGroup (𝓞 E) := ρ.comp (GlobalTheory.HeckeGal.toAb E Ω)
  have hlies : ∀ (v : HeightOneSpectrum (𝓞 E)) (A : ValuationSubring Ω), LiesAbove A v → IsPlaceOver A v :=
    fun v A h x => by rw [← h x, A.mem_nonunits_iff]
  have hk : ∀ σ, σ ∈ (ψ⁻¹).ker ↔ ρ (GlobalTheory.HeckeGal.toAb E Ω σ) = 1 := fun σ => by
    rw [MonoidHom.mem_ker, MonoidHom.inv_apply, inv_eq_one]
    rfl
  refine ⟨ψ⁻¹, fun b => ?_, le_antisymm (fun σ hσ => ?_) ?_, fun v A φ hv hφ => ?_⟩
  · obtain ⟨x, hx⟩ := classHom_surjective (E := E) b⁻¹
    obtain ⟨σ, hσ⟩ := toAb_surjective (art x)
    refine ⟨σ, ?_⟩
    rw [MonoidHom.inv_apply, inv_eq_iff_eq_inv, ← hx, MonoidHom.comp_apply, hσ, hρ]
  · obtain ⟨x, hx⟩ := ha.quot.surjective (GlobalTheory.HeckeGal.toAb E Ω σ)
    refine mem_hilbertSubgroup ha σ x hx ?_
    rw [hk, ← hx, hρ] at hσ
    exact hσ
  · have ho : IsOpen ((ψ⁻¹).ker : Set (Ω ≃ₐ[E] Ω)) := by
      convert hρo.preimage (QuotientGroup.continuous_mk (N := (commutator (G E Ω)).topologicalClosure)) using 1
      exact Set.ext hk
    refine Subgroup.topologicalClosure_minimal _ ((Subgroup.closure_le _).2 ?_) (Subgroup.isClosed_of_isOpen _ ho)
    rintro g ((hg | ⟨A, hg⟩) | ⟨j, hg⟩)
    · exact Abelianization.commutator_subset_ker _ hg
    · have hg' := (ReciprocityTheory.Neutral.Bridge.HCF.mem_inertia_map_iff E A g).1 hg
      rcases GlobalTheory.inertiaEl_eq_one_or_liesAbove E Ω A g hg' with rfl | ⟨v, hv⟩
      · exact one_mem _
      obtain ⟨x, hu, hx⟩ := (ha.ine v A (hlies v A hv) _).2 ⟨g, (mem_ine_iff A g).1 hg, rfl⟩
      rw [SetLike.mem_coe, hk, ← hx, hρ]
      exact GlobalTheory.IdeleClass.classHom_eq_one_of_mem_unitIdl E (GlobalTheory.IdeleClass.localIdele_mem_unitIdl E v x hu)
    · rw [SetLike.mem_coe, hk, ← art_sign_eq ha j g hg, hρ]
      exact GlobalTheory.IdeleClass.classHom_eq_one_of_mem_unitIdl E fun v =>
        map_one (Valued.v : Valuation (v.adicCompletion E) _)
  · have hF : IsFrob (F := E) A (normV v) φ := ⟨hφ.1, fun x hx => by
      rw [← A.mem_nonunits_iff]
      exact hφ.2 x ((A.valuation_le_one_iff x).1 hx)⟩
    obtain ⟨x, hxu, hx⟩ := (ha.frob v A (hlies v A hv) (GlobalTheory.HeckeGal.toAb E Ω φ⁻¹)).2 ⟨φ, hF, rfl⟩
    rw [MonoidHom.inv_apply, ← map_inv]
    show ρ (GlobalTheory.HeckeGal.toAb E Ω φ⁻¹) = _
    rw [← hx, hρ]
    exact GlobalTheory.IdeleClass.classHom_localIdele_unif E v x hxu
end GlobalTheory.Published.GlobalArtinReciprocity
