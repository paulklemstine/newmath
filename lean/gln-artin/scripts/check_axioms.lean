import GlnArtin

-- Global CFT inputs copied from gln
#print axioms ClassFieldTheory.existence_theorem
#print axioms ClassFieldTheory.artin_reciprocity
#print axioms ClassFieldTheory.chebotarev

-- Round 22 declarations
#print axioms GlnArtin.rayIdeals_top_eq_principalRange
#print axioms GlnArtin.idealClassEquiv
#print axioms GlnArtin.exists_isHilbertClassField_of_noRealEmbeddings
#print axioms GlnArtin.exists_artinTransport_of_noRealEmbeddings
#print axioms GlnArtin.noRealEmbeddings_of_isTotallyComplex
#print axioms GlnArtin.irreducible_X_sq_add_C
#print axioms GlnArtin.noRealEmbeddings_adjoinRoot_X_sq_add
#print axioms GlnArtin.noRealEmbeddings_quad5
#print axioms GlnArtin.noRealEmbeddings_quad23
#print axioms GlnArtin.exists_isHilbertClassField_quad5
#print axioms GlnArtin.exists_isHilbertClassField_quad23
#print axioms GlnArtin.exists_artinTransport_quad5
#print axioms GlnArtin.exists_artinTransport_quad23
#print axioms GlnArtin.exists_isHilbertClassField_cyclotomic3
#print axioms GlnArtin.exists_artinTransport_cyclotomic3

-- Round 23: unconditional Hilbert/Artin and ray class fields
#print axioms GlnArtin.rayIdeals_le_principalRange
#print axioms GlnArtin.exists_isHilbertClassField
#print axioms GlnArtin.exists_artinTransport
#print axioms GlnArtin.finite_rayClassGroup
#print axioms GlnArtin.exists_isRayClassField
#print axioms GlnArtin.exists_artinTransport_rayClass
#print axioms GlnArtin.rayClass_galoisL_transportChar
#print axioms GlnArtin.rayClass_artin_formalL_recovery
#print axioms GlnArtin.rayClass_analytic_recovery

-- Round 23: real quadratic fields and narrow/wide class groups
#print axioms GlnArtin.irreducible_X_sq_sub_two
#print axioms GlnArtin.irreducible_X_sq_sub_five
#print axioms GlnArtin.not_noRealEmbeddings_quad2
#print axioms GlnArtin.not_noRealEmbeddings_realQuad5
#print axioms GlnArtin.finrank_quad2
#print axioms GlnArtin.finrank_realQuad5
#print axioms GlnArtin.exists_isHilbertClassField_quad2
#print axioms GlnArtin.exists_isHilbertClassField_realQuad5
#print axioms GlnArtin.exists_artinTransport_quad2
#print axioms GlnArtin.exists_artinTransport_realQuad5
#print axioms GlnArtin.ideal_top_ne_bot
#print axioms GlnArtin.exists_narrowRayClassField
#print axioms GlnArtin.exists_narrowRayClassField_quad2
#print axioms GlnArtin.exists_narrowRayClassField_realQuad5
#print axioms GlnArtin.isHilbertClassField_of_rayIdeals_top_eq
#print axioms GlnArtin.isHilbertClassField_of_noRealEmbeddings

-- Round 23: arithmetic identifications and conditional class numbers
#print axioms GlnArtin.discr_cyclotomic3
#print axioms GlnArtin.finrank_cyclotomic3
#print axioms GlnArtin.isPrincipalIdealRing_cyclotomic3
#print axioms GlnArtin.classNumber_cyclotomic3
#print axioms GlnArtin.finrank_self_cyclotomic3
#print axioms GlnArtin.card_galois_self_cyclotomic3
#print axioms GlnArtin.hilbertClassField_cyclotomic3_finrank_one
#print axioms GlnArtin.finrank_quad5
#print axioms GlnArtin.finrank_quad23
#print axioms GlnArtin.finrank_of_classNumberData
#print axioms GlnArtin.classNumber_eq_two_of_ne_one_le_two
#print axioms GlnArtin.classNumber_eq_three_of_bounds
#print axioms GlnArtin.classNumber_quad5_eq_two
#print axioms GlnArtin.classNumber_quad23_eq_three
#print axioms GlnArtin.exists_isHilbertClassField_quad5_finrank_two
#print axioms GlnArtin.exists_isHilbertClassField_quad23_finrank_three
#print axioms GlnArtin.card_classGroup_quad5_eq_two
#print axioms GlnArtin.card_classGroup_quad23_eq_three
#print axioms GlnArtin.hilbert_artin_formalL_recovery_quad5
#print axioms GlnArtin.hilbert_artin_formalL_recovery_quad23
#print axioms GlnArtin.hilbert_artin_formalL_recovery_cyclotomic3
#print axioms GlnArtin.c2_artin_formalL_recovery
#print axioms GlnArtin.c3_artin_formalL_recovery
#print axioms GlnArtin.modulusTwo_ne_bot
#print axioms GlnArtin.exists_isRayClassField_modulusTwo
#print axioms GlnArtin.exists_artinTransport_rayClass_modulusTwo
#print axioms GlnArtin.exists_isRayClassField_modulusTwo_rat
#print axioms GlnArtin.exists_isRayClassField_modulusTwo_quad5
#print axioms GlnArtin.exists_isRayClassField_modulusTwo_quad2

-- Round 23: Catalog blueprint bridge
#print axioms GlnArtin.classToGalois_galoisToClass
#print axioms GlnArtin.galoisToClass_classToGalois
#print axioms GlnArtin.hilbert_finrank_one_iff_pid
#print axioms GlnArtin.classToGalois_addChar_transportChar
#print axioms GlnArtin.transportChar_bijective_and_catalog
#print axioms GlnArtin.catalog_bridge_finrank_eq
