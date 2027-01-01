import RationalScale

-- Seed.lean (original core)
#print axioms RationalScale.sigmaB_sigmaB
#print axioms RationalScale.weightB_sigmaB
#print axioms RationalScale.cB_add_cB_sigmaB
#print axioms RationalScale.rootProdB_even
#print axioms RationalScale.sigmaG_sigmaG
#print axioms RationalScale.weightG_sigmaG
#print axioms RationalScale.cG_add_cG_sigmaG
#print axioms RationalScale.rootProdG_scale
#print axioms RationalScale.seed_of_two_by_two
#print axioms RationalScale.seed_of_two_by_two_other
#print axioms RationalScale.diagonal_seed_factor
#print axioms RationalScale.diagonal_seed_value

-- Values.lean
#print axioms RationalScale.seedValue_splits
#print axioms RationalScale.seedValue_diagonal
#print axioms RationalScale.b2_ZDelta_s2
#print axioms RationalScale.b2_PL_s2
#print axioms RationalScale.b2_PS_s2
#print axioms RationalScale.b2_PL_s4
#print axioms RationalScale.b2_PS_s4
#print axioms RationalScale.g2_SR_s2
#print axioms RationalScale.g2_E1_s2
#print axioms RationalScale.g2_E2_s2

-- Tuples.lean (Fin-indexed arbitrary exponent tuples, finite boxes, abstract splitting)
#print axioms RationalScale.sigmaBFin_sigmaBFin
#print axioms RationalScale.sigmaGFin_sigmaGFin
#print axioms RationalScale.weightBFin_sigmaBFin
#print axioms RationalScale.weightGFin_sigmaGFin
#print axioms RationalScale.cBFin_add_cBFin_sigmaBFin
#print axioms RationalScale.cGFin_add_cGFin_sigmaGFin
#print axioms RationalScale.rootProdBFin_even
#print axioms RationalScale.rootProdGFin_scale
#print axioms RationalScale.rootProdBFin_eq_rootProdB
#print axioms RationalScale.rootProdGFin_eq_rootProdG
#print axioms RationalScale.sigmaBFin_toVec
#print axioms RationalScale.sigmaGFin_toVec
#print axioms RationalScale.cBFin_eq_cB
#print axioms RationalScale.cGFin_eq_cG
#print axioms RationalScale.boxSumB_even
#print axioms RationalScale.boxSumG_scale
#print axioms RationalScale.seed_of_finite_splitting

-- GroupRing.lean (cyclic group-ring convolution and Fourier/character inversion)
#print axioms RationalScale.groupConv_delta_left
#print axioms RationalScale.groupConv_delta_right
#print axioms RationalScale.dft_groupConv
#print axioms RationalScale.groupConv_comm
#print axioms RationalScale.groupConv_assoc
#print axioms RationalScale.seed_character_inversion_apply
#print axioms RationalScale.seed_character_inversion

-- FunctionField.lean (formal power series reconstruction identity)
#print axioms RationalScale.PC3_constantCoeff
#print axioms RationalScale.PC3_ne_zero
#print axioms RationalScale.PC3_mul_inv
#print axioms RationalScale.PC3_inv_mul
#print axioms RationalScale.functionField_reconstruction_iff
#print axioms RationalScale.functionField_reconstruction_unique

-- GroupRingGeneral.lean (arbitrary finite abelian group convolution/character inversion)
#print axioms RationalScale.gconv_delta_left
#print axioms RationalScale.gconv_delta_right
#print axioms RationalScale.gconv_comm
#print axioms RationalScale.gconv_assoc
#print axioms RationalScale.fourier_gconv
#print axioms RationalScale.fourier_inversion
#print axioms RationalScale.seed_character_inversion_general_apply
#print axioms RationalScale.seed_character_inversion_general

-- NumberFieldClassGroup.lean (ideal-pair formal Dirichlet coefficient algebra)
#print axioms RationalScale.powScale_apply_pow
#print axioms RationalScale.powScale_zero_of_not_pow
#print axioms RationalScale.powScale_const_mul
#print axioms RationalScale.powScale_sum
#print axioms RationalScale.dirConv_sum_left
#print axioms RationalScale.dirConv_sum_right
#print axioms RationalScale.dirConv_const_mul_left
#print axioms RationalScale.dirConv_const_mul_right
#print axioms RationalScale.powScale_twisted
#print axioms RationalScale.twisted_idealPairR
#print axioms RationalScale.eq_of_twisted_eq
#print axioms RationalScale.idealPair_convolution_iff_twisted
#print axioms RationalScale.idealPairQ_twisted_factorization
#print axioms RationalScale.numberField_classGroup_inversion

-- ClassGroupApplications.lean (ray-class and function-field wrappers)
#print axioms RationalScale.rayClass_convolution_theorem
#print axioms RationalScale.rayClass_character_inversion_apply
#print axioms RationalScale.rayClass_character_inversion
#print axioms RationalScale.rayClass_convolution_iff_twisted
#print axioms RationalScale.functionField_classGroup_inversion
#print axioms RationalScale.functionField_rayClass_inversion

-- FunctionField.lean (symbolic quadratic curve polynomial and coefficient recovery)
#print axioms RationalScale.PCgen_constantCoeff
#print axioms RationalScale.PCgen_mul_inv
#print axioms RationalScale.PCgen_inv_mul
#print axioms RationalScale.PCgen_ne_zero
#print axioms RationalScale.functionField_reconstruction_symbolic
#print axioms RationalScale.functionField_reconstruction_symbolic_unique
#print axioms RationalScale.PCgen_coeff_zero
#print axioms RationalScale.PCgen_coeff_four
#print axioms RationalScale.PCgen_coeff_eight
#print axioms RationalScale.functionField_coeff_zero
#print axioms RationalScale.functionField_coeff_four
#print axioms RationalScale.functionField_coeff_eight
#print axioms RationalScale.functionField_recover_a
#print axioms RationalScale.functionField_recover_b
#print axioms RationalScale.PC3_eq_PCgen

-- FormalDirichlet.lean (formal Dirichlet series identity, inverse, quotient)
#print axioms RationalScale.dirConv_one_left
#print axioms RationalScale.dirConv_one_right
#print axioms RationalScale.dirConv_comm
#print axioms RationalScale.dirConv_assoc
#print axioms RationalScale.dirConv_dirInv
#print axioms RationalScale.dirInv_dirConv
#print axioms RationalScale.dirConv_dirQuot_apply
#print axioms RationalScale.dirQuot_unique_apply
#print axioms RationalScale.powScale_injective

-- FormalLSeries.lean (formal L-series factorization and inversion)
#print axioms RationalScale.twisted_one_of_normalized
#print axioms RationalScale.formalL_factorization
#print axioms RationalScale.formalL_recovered
#print axioms RationalScale.formalL_recovery_at_pow
#print axioms RationalScale.formalL_recovery_all
#print axioms RationalScale.formalL_unique
#print axioms RationalScale.formalP_recovered
#print axioms RationalScale.formalP0_recovery

-- ArtinTransport.lean (abstract Artin character/L-series transport)
#print axioms RationalScale.ArtinTransport.transportChar_pullbackChar
#print axioms RationalScale.ArtinTransport.pullbackChar_transportChar
#print axioms RationalScale.ArtinTransport.transportChar_bijective
#print axioms RationalScale.ArtinTransport.card_eq
#print axioms RationalScale.ArtinTransport.galoisL_transportChar
#print axioms RationalScale.ArtinTransport.classL_pullbackChar
#print axioms RationalScale.ArtinTransport.classL_orthogonality
#print axioms RationalScale.ArtinTransport.classL_recovery
#print axioms RationalScale.ArtinTransport.galoisL_orthogonality
#print axioms RationalScale.ArtinTransport.galoisL_recovery
#print axioms RationalScale.ArtinTransport.artin_formalL_recovery
#print axioms RationalScale.ArtinTransport.artin_P0_recovery

-- HilbertClassField.lean (copied Catalog Pythagorean Hilbert class field interface)
#print axioms RationalScale.HilbertClassField.IsHilbertClassField.finrank_eq_classNumber
#print axioms RationalScale.HilbertClassField.IsHilbertClassField.mul_comm
#print axioms RationalScale.HilbertClassField.IsHilbertClassField.rat_finrank_eq_one

-- ConcreteArtin.lean (concrete Hilbert class field and finite-model instances)
#print axioms RationalScale.hilbertTransport_card
#print axioms RationalScale.hilbertTransport_card_finrank
#print axioms RationalScale.hilbert_transportChar_apply
#print axioms RationalScale.hilbert_galoisL_transportChar
#print axioms RationalScale.hilbert_galoisL_recovery
#print axioms RationalScale.hilbert_artin_formalL_recovery
#print axioms RationalScale.hilbert_artin_P0_recovery
#print axioms RationalScale.ratHilbertTransport_card
#print axioms RationalScale.c2Transport_card
#print axioms RationalScale.c3Transport_card
#print axioms RationalScale.c2_galoisL_transportChar
#print axioms RationalScale.c3_galoisL_transportChar

-- ModelExample.lean (explicit unit-ideal model, discharging hconv for C2/C3)
#print axioms RationalScale.unitZeta_idealPairQ
#print axioms RationalScale.unitZeta_idealPairR
#print axioms RationalScale.unitZeta_idealPair_convolution
#print axioms RationalScale.unitZeta_formalL_recovery
#print axioms RationalScale.unitZeta_formalP0_recovery
#print axioms RationalScale.c2_unitZeta_formalL_recovery
#print axioms RationalScale.c3_unitZeta_formalL_recovery

-- PGLHeightZeta.lean (Round 22: PGL rational-scale height zeta and cusp-tail algebra)
#print axioms RationalScale.pglNum_geom_mul
#print axioms RationalScale.pglNum_mul_geom
#print axioms RationalScale.pgl_poly_partial_fraction
#print axioms RationalScale.pgl_partial_fraction
#print axioms RationalScale.pgl_poly_partial_fraction_real
#print axioms RationalScale.pgl_partial_fraction_real
#print axioms RationalScale.pglQ_eq_zero_iff
#print axioms RationalScale.pglDen_eq_zero_iff_real
#print axioms RationalScale.pglNum_eq_zero_iff
#print axioms RationalScale.pglNum_ne_zero_of_one_lt_norm
#print axioms RationalScale.pglNum_ne_zero_of_norm_lt_one
#print axioms RationalScale.pglF_ne_zero_of_norm_range
#print axioms RationalScale.pglSeries_coeff
#print axioms RationalScale.pgl_series_mul_den
#print axioms RationalScale.pgl_series_eq
#print axioms RationalScale.pglSeries_coeff_eq_A
#print axioms RationalScale.pgl_tail_series_eq
#print axioms RationalScale.pgl_tail_series_eq_formula
#print axioms RationalScale.pglA_zero_GL
#print axioms RationalScale.pglF_rank_two
#print axioms RationalScale.pglF_rank_two_catalog
#print axioms RationalScale.pglF_rank_three

-- RootSystemHeightZeta.lean (Round 23: general root-system face sum and explicit B2/C2/A3/D4/G2)
#print axioms RationalScale.faceZeta_rankTwo
#print axioms RationalScale.faceZeta_c2W1
#print axioms RationalScale.faceZeta_c2W2
#print axioms RationalScale.faceZeta_g2W1
#print axioms RationalScale.faceZeta_g2W2
#print axioms RationalScale.faceZeta_a3W2
#print axioms RationalScale.faceZeta_b2W1
#print axioms RationalScale.faceZeta_b2W2
#print axioms RationalScale.d4W1Den_eq_quartic
#print axioms RationalScale.c2W1Den_eq_zero_iff_real
#print axioms RationalScale.c2W2Den_eq_zero_iff_real
#print axioms RationalScale.g2W1Den_eq_zero_iff_real
#print axioms RationalScale.g2W2Den_eq_zero_iff_real
#print axioms RationalScale.a3W2Den_eq_zero_iff_real
#print axioms RationalScale.d4W1Den_eq_zero_iff_real
#print axioms RationalScale.c2W1Num_pos
#print axioms RationalScale.c2W2Num_pos
#print axioms RationalScale.g2W1Num_pos
#print axioms RationalScale.g2W2Num_pos
#print axioms RationalScale.a3W2Num_pos
#print axioms RationalScale.d4W1Num_pos
#print axioms RationalScale.c2W2_partial_fraction
#print axioms RationalScale.pglPoleS_exp_eq
#print axioms RationalScale.pglPoleS_d_mul
#print axioms RationalScale.pglPoleS_d_mul_eq_d2k_iff

-- CatalogHeightZeta.lean (Round 23: exact rank-two Catalog heightZeta connection)
#print axioms RationalScale.CatalogPGL.heightZeta_rank_two_eq_pglF
