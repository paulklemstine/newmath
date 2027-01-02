import BerggrenZeta

-- Main closed-form theorem
#print axioms BerggrenZeta.berggren_closed_form
#print axioms BerggrenZeta.Zarith_closed_form

-- Round 25: D4 boundary partition / exact boundary correction
#print axioms BerggrenZeta.primSet_card_eq_sum_parts
#print axioms BerggrenZeta.interiorOppPart_card
#print axioms BerggrenZeta.oddOddInteriorPart_card
#print axioms BerggrenZeta.boundary_partition_counts
#print axioms BerggrenZeta.boundary_partition_coeff
#print axioms BerggrenZeta.boundary_partition_formal_dirichlet

-- Round 25: Perron pole leakage algebraic kernel
#print axioms BerggrenZeta.perron_pole_leakage
#print axioms BerggrenZeta.perron_kernel_abs_le
#print axioms BerggrenZeta.perron_pole_leakage_bound


-- Round 26: parabolic submonoid height summability and D=5 finite-group model
#print axioms BerggrenZeta.Parabolic.parabolic_height_summable
#print axioms BerggrenZeta.Parabolic.parabolic_height_summable_49_50
#print axioms BerggrenZeta.Parabolic.height_rpow_le_codeWeight
#print axioms BerggrenZeta.Parabolic.codeWeight_summable
#print axioms BerggrenZeta.Parabolic.head_bounds
#print axioms BerggrenZeta.Parabolic.tsum_wA_le
#print axioms BerggrenZeta.Parabolic.tsum_wC_le
#print axioms BerggrenZeta.TwinForestD5.classDifference_eq_weighted_char
#print axioms BerggrenZeta.TwinForestD5.local_factor_identity

-- Round 27: D=-23 coefficient/class-character model
#print axioms BerggrenZeta.CubicForestD23.Q2_eq_Q3_neg_y
#print axioms BerggrenZeta.CubicForestD23.repCount_Q2_eq_Q3
#print axioms BerggrenZeta.CubicForestD23.primRepCount_Q2_eq_Q3
#print axioms BerggrenZeta.CubicForestD23.formalZ_Q2_eq_Q3
#print axioms BerggrenZeta.CubicForestD23.signedCoeff_eq_two_lCoeff
#print axioms BerggrenZeta.CubicForestD23.characterCombination_eq_signed
#print axioms BerggrenZeta.CubicForestD23.chi3_sum_zero
#print axioms BerggrenZeta.CubicForestD23.chi3_sq_sum_zero
#print axioms BerggrenZeta.CubicForestD23.classCharacterCoeff_eq_lCoeff
#print axioms BerggrenZeta.CubicForestD23.signedCoeff_eq_two_classCharacter
#print axioms BerggrenZeta.CubicForestD23.primSigned_eq_two_primClassCharacter


-- Round 28: D=-47 coefficient/class-character model
#print axioms BerggrenZeta.DihedralForestD47.Q2p_eq_Q2m_neg_y
#print axioms BerggrenZeta.DihedralForestD47.Q3p_eq_Q3m_neg_y
#print axioms BerggrenZeta.DihedralForestD47.repCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD47.repCount_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD47.primRepCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD47.formalZ_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD47.phi_pole_residue_cancellation
#print axioms BerggrenZeta.DihedralForestD47.goldenConj_eq_one_sub_goldenRatio
#print axioms BerggrenZeta.DihedralForestD47.goldenRatio_quadratic
#print axioms BerggrenZeta.DihedralForestD47.weight_sum_zero_at_phi
#print axioms BerggrenZeta.DihedralForestD47.L1Combination_diagonal_zero
#print axioms BerggrenZeta.DihedralForestD47.chi5_sum_zero
#print axioms BerggrenZeta.DihedralForestD47.chi5_sq_sum_zero
#print axioms BerggrenZeta.DihedralForestD47.pair_sum_quadratic
#print axioms BerggrenZeta.DihedralForestD47.symmetric_coefficients_sum_zero
#print axioms BerggrenZeta.DihedralForestD47.symmetricCharacterCombination_diagonal_zero

-- Round 28: E8 degree-8 zonal harmonic and root-shell evaluation
#print axioms BerggrenZeta.E8HarmonicDelta.zonal8_eq_C8
#print axioms BerggrenZeta.E8HarmonicDelta.zonal8_harmonic
#print axioms BerggrenZeta.E8HarmonicDelta.P8RootSum_eq_144
#print axioms BerggrenZeta.E8HarmonicDelta.e8_root_shell_P8_ne_zero
#print axioms BerggrenZeta.E8HarmonicDelta.P8ZonalShell_eq_103680

-- Round 29: induced jump maps of A and C
#print axioms BerggrenZeta.InducedJumpMap.NA_sq
#print axioms BerggrenZeta.InducedJumpMap.NC_sq
#print axioms BerggrenZeta.InducedJumpMap.MA_pow
#print axioms BerggrenZeta.InducedJumpMap.MC_pow
#print axioms BerggrenZeta.InducedJumpMap.MA_pow_explicit
#print axioms BerggrenZeta.InducedJumpMap.MC_pow_explicit
#print axioms BerggrenZeta.InducedJumpMap.MA_pow_modEq
#print axioms BerggrenZeta.InducedJumpMap.MC_pow_modEq
#print axioms BerggrenZeta.InducedJumpMap.hasDerivAt_gA
#print axioms BerggrenZeta.InducedJumpMap.hasDerivAt_gC
#print axioms BerggrenZeta.InducedJumpMap.deriv_gA_Icc
#print axioms BerggrenZeta.InducedJumpMap.deriv_gC_Icc
#print axioms BerggrenZeta.InducedJumpMap.deriv_gA_le
#print axioms BerggrenZeta.InducedJumpMap.deriv_gC_le
#print axioms BerggrenZeta.InducedJumpMap.gA_mem_Icc
#print axioms BerggrenZeta.InducedJumpMap.gC_mem_Icc
#print axioms BerggrenZeta.InducedJumpMap.deriv_gA_one_sharp
#print axioms BerggrenZeta.InducedJumpMap.deriv_gC_one_sharp

-- Round 29: general-k E8 zonal harmonic tower and degree-12 shell witness
#print axioms BerggrenZeta.E8HarmonicTower.c_recurrence
#print axioms BerggrenZeta.E8HarmonicTower.c_recurrence_directive
#print axioms BerggrenZeta.E8HarmonicTower.eval_Zpoly
#print axioms BerggrenZeta.E8HarmonicTower.laplacianPoly_Zpoly
#print axioms BerggrenZeta.E8HarmonicTower.eval_laplacianPoly_Zpoly
#print axioms BerggrenZeta.E8HarmonicTower.C12_eq_sum
#print axioms BerggrenZeta.E8HarmonicTower.E8RootShell_grouped_counts
#print axioms BerggrenZeta.E8HarmonicTower.shellSum12_eq
#print axioms BerggrenZeta.E8HarmonicTower.e8_shell_P12_ne_zero

-- Round 30: D=-71 finite dihedral class-character model
#print axioms BerggrenZeta.DihedralForestD71.Q2p_eq_Q2m_neg_y
#print axioms BerggrenZeta.DihedralForestD71.Q3p_eq_Q3m_neg_y
#print axioms BerggrenZeta.DihedralForestD71.Q4p_eq_Q4m_neg_y
#print axioms BerggrenZeta.DihedralForestD71.repCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.repCount_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.repCount_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.primRepCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.primRepCount_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.primRepCount_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.formalZ_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.formalZ_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.formalZ_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.primFormalZ_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.primFormalZ_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.primFormalZ_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.zeta7_isPrimitiveRoot
#print axioms BerggrenZeta.DihedralForestD71.zeta7_pow_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.cos_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_general
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_1
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_2
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_3
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_all
#print axioms BerggrenZeta.DihedralForestD71.heptagonalCombination_diagonal_zero
#print axioms BerggrenZeta.DihedralForestD71.seventh_root_pow_seven
#print axioms BerggrenZeta.DihedralForestD71.chi7_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.chi7_sq_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.chi7_pow_seven
#print axioms BerggrenZeta.DihedralForestD71.symmetricCharacterCombination_diagonal_zero

-- Round 31 Track 2: quaternion norm forms Q0, Q1 for B_{11,infty}
#print axioms BerggrenZeta.QuaternionX011.four_mul_Q0
#print axioms BerggrenZeta.QuaternionX011.eight_mul_Q1
#print axioms BerggrenZeta.QuaternionX011.Q0_eq_zero_iff
#print axioms BerggrenZeta.QuaternionX011.Q1_eq_zero_iff
#print axioms BerggrenZeta.QuaternionX011.Q0R_pos
#print axioms BerggrenZeta.QuaternionX011.Q1R_pos
#print axioms BerggrenZeta.QuaternionX011.Q0_pos_of_ne_zero
#print axioms BerggrenZeta.QuaternionX011.Q1_pos_of_ne_zero
#print axioms BerggrenZeta.QuaternionX011.eleven_mul_Q1_le
#print axioms BerggrenZeta.QuaternionX011.Q0_coord_bounds_of_le_four
#print axioms BerggrenZeta.QuaternionX011.Q1_coord_bounds_of_le_four
#print axioms BerggrenZeta.QuaternionX011.repCount_Q0_1
#print axioms BerggrenZeta.QuaternionX011.repCount_Q0_2
#print axioms BerggrenZeta.QuaternionX011.repCount_Q0_3
#print axioms BerggrenZeta.QuaternionX011.repCount_Q0_4
#print axioms BerggrenZeta.QuaternionX011.repCount_Q1_1
#print axioms BerggrenZeta.QuaternionX011.repCount_Q1_2
#print axioms BerggrenZeta.QuaternionX011.repCount_Q1_3
#print axioms BerggrenZeta.QuaternionX011.repCount_Q1_4
#print axioms BerggrenZeta.QuaternionX011.thetaDiff_values
#print axioms BerggrenZeta.QuaternionX011.normalizedDiff_values
#print axioms BerggrenZeta.QuaternionX011.normalizedDiff_eq_f11Leading
#print axioms BerggrenZeta.QuaternionX011.common_eisenstein_cancellation
#print axioms BerggrenZeta.QuaternionX011.classChar2_sum_zero
#print axioms BerggrenZeta.QuaternionX011.classResidue_zero
#print axioms BerggrenZeta.QuaternionX011.shared_pole_residue_cancellation

-- Round 32 Track 2: level-14 Eichler-order norm forms Q14_0, Q14_1
#print axioms BerggrenZeta.QuaternionX014.twelve_mul_Q0
#print axioms BerggrenZeta.QuaternionX014.twelve_mul_Q1
#print axioms BerggrenZeta.QuaternionX014.Q0_eq_zero_iff
#print axioms BerggrenZeta.QuaternionX014.Q1_eq_zero_iff
#print axioms BerggrenZeta.QuaternionX014.Q0R_pos
#print axioms BerggrenZeta.QuaternionX014.Q1R_pos
#print axioms BerggrenZeta.QuaternionX014.Q0_pos_of_ne_zero
#print axioms BerggrenZeta.QuaternionX014.Q1_pos_of_ne_zero
#print axioms BerggrenZeta.QuaternionX014.seven_mul_x1_sq_le_twelve_mul_Q0
#print axioms BerggrenZeta.QuaternionX014.seven_mul_x1_sq_le_six_mul_Q1
#print axioms BerggrenZeta.QuaternionX014.Q0_coord_bounds_of_le_four
#print axioms BerggrenZeta.QuaternionX014.Q1_coord_bounds_of_le_four
#print axioms BerggrenZeta.QuaternionX014.repCount_Q0_1
#print axioms BerggrenZeta.QuaternionX014.repCount_Q0_2
#print axioms BerggrenZeta.QuaternionX014.repCount_Q0_3
#print axioms BerggrenZeta.QuaternionX014.repCount_Q0_4
#print axioms BerggrenZeta.QuaternionX014.repCount_Q1_1
#print axioms BerggrenZeta.QuaternionX014.repCount_Q1_2
#print axioms BerggrenZeta.QuaternionX014.repCount_Q1_3
#print axioms BerggrenZeta.QuaternionX014.repCount_Q1_4
#print axioms BerggrenZeta.QuaternionX014.thetaDiff_values
#print axioms BerggrenZeta.QuaternionX014.thetaDiff_eq_six_mul_f14Leading
#print axioms BerggrenZeta.QuaternionX014.normalizedDiff_values
#print axioms BerggrenZeta.QuaternionX014.normalizedDiff_eq_f14Leading
#print axioms BerggrenZeta.QuaternionX014.common_eisenstein_cancellation
#print axioms BerggrenZeta.QuaternionX014.classChar2_sum_zero
#print axioms BerggrenZeta.QuaternionX014.classResidue_zero
#print axioms BerggrenZeta.QuaternionX014.shared_pole_residue_cancellation

-- Round 32 Track 2: symplectic GKP Hermite ladder and lattice certificates
#print axioms BerggrenZeta.SymplecticHermiteLadder.one_lt_two_div_sqrt_three
#print axioms BerggrenZeta.SymplecticHermiteLadder.two_div_sqrt_three_lt_sqrt_two
#print axioms BerggrenZeta.SymplecticHermiteLadder.sqrt_two_lt_two
#print axioms BerggrenZeta.SymplecticHermiteLadder.hermite_ladder_inequalities
#print axioms BerggrenZeta.SymplecticHermiteLadder.det_gramZ2
#print axioms BerggrenZeta.SymplecticHermiteLadder.det_gramA2
#print axioms BerggrenZeta.SymplecticHermiteLadder.det_gramD4
#print axioms BerggrenZeta.SymplecticHermiteLadder.normSq_A2
#print axioms BerggrenZeta.SymplecticHermiteLadder.normSq_D4
#print axioms BerggrenZeta.SymplecticHermiteLadder.normSq_E8
#print axioms BerggrenZeta.SymplecticHermiteLadder.twelve_mul_normSq_D4
#print axioms BerggrenZeta.SymplecticHermiteLadder.four_mul_normSq_E8
#print axioms BerggrenZeta.SymplecticHermiteLadder.Z2_minNormSq
#print axioms BerggrenZeta.SymplecticHermiteLadder.A2_minNormSq
#print axioms BerggrenZeta.SymplecticHermiteLadder.D4_minNormSq
#print axioms BerggrenZeta.SymplecticHermiteLadder.E8_minNormSq
#print axioms BerggrenZeta.SymplecticHermiteLadder.z2_hermite
#print axioms BerggrenZeta.SymplecticHermiteLadder.a2_hermite
#print axioms BerggrenZeta.SymplecticHermiteLadder.d4_hermite
#print axioms BerggrenZeta.SymplecticHermiteLadder.e8_hermite
#print axioms BerggrenZeta.SymplecticHermiteLadder.leech_hermite
#print axioms BerggrenZeta.SymplecticHermiteLadder.hermite_ladder_values
#print axioms BerggrenZeta.SymplecticHermiteLadder.hermite_ladder_strict
#print axioms BerggrenZeta.SymplecticHermiteLadder.z2_covolume
#print axioms BerggrenZeta.SymplecticHermiteLadder.a2_covolume
#print axioms BerggrenZeta.SymplecticHermiteLadder.d4_covolume
#print axioms BerggrenZeta.SymplecticHermiteLadder.e8_covolume
#print axioms BerggrenZeta.SymplecticHermiteLadder.leech_covolume
#print axioms BerggrenZeta.SymplecticHermiteLadder.z2Data_certified
#print axioms BerggrenZeta.SymplecticHermiteLadder.a2Data_certified
#print axioms BerggrenZeta.SymplecticHermiteLadder.d4Data_certified
#print axioms BerggrenZeta.SymplecticHermiteLadder.e8Data_certified
#print axioms BerggrenZeta.SymplecticHermiteLadder.leechData_certified

-- Round 33 Track 2: level-15 Eichler-order norm forms Q15_0, Q15_1
#print axioms BerggrenZeta.QuaternionX015.four_mul_Q0
#print axioms BerggrenZeta.QuaternionX015.eight_mul_Q1
#print axioms BerggrenZeta.QuaternionX015.Q0_eq_zero_iff
#print axioms BerggrenZeta.QuaternionX015.Q1_eq_zero_iff
#print axioms BerggrenZeta.QuaternionX015.Q0R_pos
#print axioms BerggrenZeta.QuaternionX015.Q1R_pos
#print axioms BerggrenZeta.QuaternionX015.Q0_pos_of_ne_zero
#print axioms BerggrenZeta.QuaternionX015.Q1_pos_of_ne_zero
#print axioms BerggrenZeta.QuaternionX015.repCount_Q0_1
#print axioms BerggrenZeta.QuaternionX015.repCount_Q0_2
#print axioms BerggrenZeta.QuaternionX015.repCount_Q0_3
#print axioms BerggrenZeta.QuaternionX015.repCount_Q0_4
#print axioms BerggrenZeta.QuaternionX015.repCount_Q1_1
#print axioms BerggrenZeta.QuaternionX015.repCount_Q1_2
#print axioms BerggrenZeta.QuaternionX015.repCount_Q1_3
#print axioms BerggrenZeta.QuaternionX015.repCount_Q1_4
#print axioms BerggrenZeta.QuaternionX015.thetaDiff_values
#print axioms BerggrenZeta.QuaternionX015.thetaDiff_eq_four_mul_f15Leading
#print axioms BerggrenZeta.QuaternionX015.normalizedDiff_values
#print axioms BerggrenZeta.QuaternionX015.normalizedDiff_eq_f15Leading
#print axioms BerggrenZeta.QuaternionX015.common_eisenstein_cancellation
#print axioms BerggrenZeta.QuaternionX015.classChar2_sum_zero
#print axioms BerggrenZeta.QuaternionX015.classResidue_zero
#print axioms BerggrenZeta.QuaternionX015.shared_pole_residue_cancellation

-- Round 33 Track 2: norm bounds and reduction inequalities for quaternary forms
#print axioms BerggrenZeta.QuaternionNormBounds.cauchy_schwarz_sq
#print axioms BerggrenZeta.QuaternionNormBounds.normSq_eq_qform
#print axioms BerggrenZeta.QuaternionNormBounds.bilin_swap
#print axioms BerggrenZeta.QuaternionNormBounds.qform_add
#print axioms BerggrenZeta.QuaternionNormBounds.qform_sub
#print axioms BerggrenZeta.QuaternionNormBounds.reduction_step_le
#print axioms BerggrenZeta.QuaternionNormBounds.qform_subScaled
#print axioms BerggrenZeta.QuaternionNormBounds.reduction_step_mul_le
#print axioms BerggrenZeta.QuaternionNormBounds.gramD4_symmetric
#print axioms BerggrenZeta.QuaternionNormBounds.gramD4_reduction_step
#print axioms BerggrenZeta.QuaternionNormBounds.gram4Q0_symmetric
#print axioms BerggrenZeta.QuaternionNormBounds.gram8Q1_symmetric
#print axioms BerggrenZeta.QuaternionNormBounds.qform_gram4Q0
#print axioms BerggrenZeta.QuaternionNormBounds.qform_gram8Q1
#print axioms BerggrenZeta.QuaternionNormBounds.qform_gram4Q0_nonneg
#print axioms BerggrenZeta.QuaternionNormBounds.qform_gram8Q1_nonneg
#print axioms BerggrenZeta.QuaternionNormBounds.gram4Q0_reduction_step
#print axioms BerggrenZeta.QuaternionNormBounds.gram8Q1_reduction_step
#print axioms BerggrenZeta.QuaternionNormBounds.Q15_0_coord_sq_bounds
#print axioms BerggrenZeta.QuaternionNormBounds.Q15_1_coord_sq_bounds
#print axioms BerggrenZeta.QuaternionNormBounds.Q15_0_coord_sq_le_of_le
#print axioms BerggrenZeta.QuaternionNormBounds.Q15_1_coord_sq_le_of_le
#print axioms BerggrenZeta.QuaternionNormBounds.abs_le_two_of_fifteen_mul_sq_le_sixtyfour
#print axioms BerggrenZeta.QuaternionNormBounds.abs_le_one_of_fifteen_mul_sq_le_thirtytwo
#print axioms BerggrenZeta.QuaternionNormBounds.abs_le_one_of_fifteen_mul_sq_le_sixteen
#print axioms BerggrenZeta.QuaternionNormBounds.Q15_0_coord_abs_le_of_le_four
#print axioms BerggrenZeta.QuaternionNormBounds.Q15_1_coord_abs_le_of_le_four

-- Round 34 Track 1: Brandt matrices for B_{11,infty} and Hecke commutativity
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B2_mul_B3_eq_B3_mul_B2
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B2_mul_B5_eq_B5_mul_B2
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B3_mul_B5_eq_B5_mul_B3
#print axioms BerggrenZeta.BrandtHeckeCommutativity.pairwise_commute
#print axioms BerggrenZeta.BrandtHeckeCommutativity.common_eisenstein_eigenvector
#print axioms BerggrenZeta.BrandtHeckeCommutativity.common_cusp_eigenvector
#print axioms BerggrenZeta.BrandtHeckeCommutativity.common_eisenstein_left_eigenvector
#print axioms BerggrenZeta.BrandtHeckeCommutativity.common_cusp_left_eigenvector
#print axioms BerggrenZeta.BrandtHeckeCommutativity.trace_eq_p_add_one_add_ap
#print axioms BerggrenZeta.BrandtHeckeCommutativity.det_eq_p_add_one_mul_ap
#print axioms BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_2
#print axioms BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_3
#print axioms BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_5
#print axioms BerggrenZeta.BrandtHeckeCommutativity.ramanujan_petersson_all
#print axioms BerggrenZeta.BrandtHeckeCommutativity.repCount_Q0_5
#print axioms BerggrenZeta.BrandtHeckeCommutativity.repCount_Q1_5
#print axioms BerggrenZeta.BrandtHeckeCommutativity.Q0_coord_bounds_of_eq_five
#print axioms BerggrenZeta.BrandtHeckeCommutativity.Q1_coord_bounds_of_eq_five
#print axioms BerggrenZeta.BrandtHeckeCommutativity.thetaVec2_eq_repCount
#print axioms BerggrenZeta.BrandtHeckeCommutativity.thetaVec3_eq_repCount
#print axioms BerggrenZeta.BrandtHeckeCommutativity.thetaVec5_eq_repCount
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B2_mulVec_thetaAt1
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B3_mulVec_thetaAt1
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B5_mulVec_thetaAt1
#print axioms BerggrenZeta.BrandtHeckeCommutativity.B2_mulVec_thetaVec2

-- Round 34 Track 1: general-dimension zonal Gegenbauer tower and d=24 instantiation
#print axioms BerggrenZeta.Gegenbauer24DTower.cD_recurrence
#print axioms BerggrenZeta.Gegenbauer24DTower.eval_Zpoly
#print axioms BerggrenZeta.Gegenbauer24DTower.laplacianPoly_monomial
#print axioms BerggrenZeta.Gegenbauer24DTower.laplacianPoly_Zpoly
#print axioms BerggrenZeta.Gegenbauer24DTower.eval_laplacianPoly_Zpoly
#print axioms BerggrenZeta.Gegenbauer24DTower.lambdaD_24
#print axioms BerggrenZeta.Gegenbauer24DTower.laplacianPoly_Zpoly24
#print axioms BerggrenZeta.Gegenbauer24DTower.eval_laplacianPoly_Zpoly24
#print axioms BerggrenZeta.Gegenbauer24DTower.P2_24_eq_Z24
#print axioms BerggrenZeta.Gegenbauer24DTower.laplacianPoly_P2_24
#print axioms BerggrenZeta.Gegenbauer24DTower.rising_three
#print axioms BerggrenZeta.Gegenbauer24DTower.cD_eight_eq_c

-- Round 35 Track 1: Schottky genus-4 Gram matrices, GL4(Z) invariance, D4 root Gram
#print axioms BerggrenZeta.SchottkyGenus4Gram.T4_symm
#print axioms BerggrenZeta.SchottkyGenus4Gram.T4_isHermitian
#print axioms BerggrenZeta.SchottkyGenus4Gram.dotProduct_T4_mulVec
#print axioms BerggrenZeta.SchottkyGenus4Gram.T4_posSemidef
#print axioms BerggrenZeta.SchottkyGenus4Gram.T4_det_nonneg
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_liftInt4
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_conj_transpose_mul_4
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_conj_transpose_mul_eq_of_det_pm_one
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_T4_conj_unimodular
#print axioms BerggrenZeta.SchottkyGenus4Gram.swapU_det
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_T4_swap_unimodular
#print axioms BerggrenZeta.SchottkyGenus4Gram.evenLattice_gramInt4_diag_even
#print axioms BerggrenZeta.SchottkyGenus4Gram.T4_toRealVec_eq_map_gramInt4
#print axioms BerggrenZeta.SchottkyGenus4Gram.evenLattice_T4_diagonal_even
#print axioms BerggrenZeta.SchottkyGenus4Gram.D4Lattice_isEven
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_TD4
#print axioms BerggrenZeta.SchottkyGenus4Gram.det_TD4R
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4_leading_minor_det_1
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4_leading_minor_det_2
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4_leading_minor_det_3
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4_leading_minor_det_4
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4_leading_minors
#print axioms BerggrenZeta.SchottkyGenus4Gram.quad_TD4
#print axioms BerggrenZeta.SchottkyGenus4Gram.twelve_mul_quad_TD4
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4_quadForm_pos_of_ne_zero
#print axioms BerggrenZeta.SchottkyGenus4Gram.quad_TD4R
#print axioms BerggrenZeta.SchottkyGenus4Gram.twelve_mul_quad_TD4R
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4R_isHermitian
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4R_posDef
#print axioms BerggrenZeta.SchottkyGenus4Gram.TD4R_quadForm_pos_of_ne_zero

-- Round 35 Track 1: level-14 Brandt matrices and Hecke commutativity
#print axioms BerggrenZeta.BrandtLevel14Commutativity.B14_3_mul_B14_5_eq_B14_5_mul_B14_3
#print axioms BerggrenZeta.BrandtLevel14Commutativity.pairwise_commute
#print axioms BerggrenZeta.BrandtLevel14Commutativity.common_eisenstein_eigenvector
#print axioms BerggrenZeta.BrandtLevel14Commutativity.common_cusp_eigenvector
#print axioms BerggrenZeta.BrandtLevel14Commutativity.eisVec_cuspVec_linIndep
#print axioms BerggrenZeta.BrandtLevel14Commutativity.eisVec_cuspVec_linIndep_ne_zero
#print axioms BerggrenZeta.BrandtLevel14Commutativity.common_eisenstein_left_eigenvector
#print axioms BerggrenZeta.BrandtLevel14Commutativity.common_cusp_left_eigenvector
#print axioms BerggrenZeta.BrandtLevel14Commutativity.trace_eq_p_add_one_add_ap
#print axioms BerggrenZeta.BrandtLevel14Commutativity.det_eq_p_add_one_mul_ap
#print axioms BerggrenZeta.BrandtLevel14Commutativity.ramanujan_petersson_3
#print axioms BerggrenZeta.BrandtLevel14Commutativity.ramanujan_petersson_5
#print axioms BerggrenZeta.BrandtLevel14Commutativity.ramanujan_petersson_all
#print axioms BerggrenZeta.BrandtLevel14Commutativity.f14Coeff_values
#print axioms BerggrenZeta.BrandtLevel14Commutativity.f14Coeff_3
#print axioms BerggrenZeta.BrandtLevel14Commutativity.f14Coeff_5
#print axioms BerggrenZeta.BrandtLevel14Commutativity.a3_eq_f14Coeff3
#print axioms BerggrenZeta.BrandtLevel14Commutativity.a5_eq_f14Coeff5
#print axioms BerggrenZeta.BrandtLevel14Commutativity.a3_eq_normalizedDiff3
#print axioms BerggrenZeta.BrandtLevel14Commutativity.thetaVec3_eq_repCount
#print axioms BerggrenZeta.BrandtLevel14Commutativity.B14_3_mulVec_thetaAt1
#print axioms BerggrenZeta.BrandtLevel14Commutativity.B14_5_mulVec_thetaAt1
#print axioms BerggrenZeta.BrandtLevel14Commutativity.first_column_from_theta

-- Round 36 Track 1: level-15 Brandt matrices & cross-era Brandt -> Ihara Graph RH bridge
#print axioms BerggrenZeta.BrandtLevel15Commutativity.B15_2_mul_B15_7_eq_B15_7_mul_B15_2
#print axioms BerggrenZeta.BrandtLevel15Commutativity.common_eisenstein_eigenvector
#print axioms BerggrenZeta.BrandtLevel15Commutativity.common_cusp_eigenvector
#print axioms BerggrenZeta.BrandtLevel15Commutativity.trace_eq_p_add_one_add_ap
#print axioms BerggrenZeta.BrandtLevel15Commutativity.det_eq_p_add_one_mul_ap
#print axioms BerggrenZeta.BrandtLevel15Commutativity.ramanujan_petersson_all
#print axioms BerggrenZeta.BrandtLevel15Commutativity.f15Coeff_values
#print axioms BerggrenZeta.BrandtLevel15Commutativity.a2_eq_normalizedDiff2
#print axioms BerggrenZeta.BrandtLevel15Commutativity.thetaVec2_eq_repCount
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.root_normSq_of_ramanujan
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.ramanujan_of_root_normSq
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.ihara_RH_iff_ramanujan
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.root_norm_of_ramanujan
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.trivial_eisenstein_factor
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.trivial_eisenstein_breaks_RH
#print axioms BerggrenZeta.BrandtIharaRamanujanBridge.brandt_trilogy_graph_RH

-- Round 37 Track 1: B2 ~= C2 Saito-Kurokawa spinor Euler factor & palindromic symmetry
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.spinorEuler_expand
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.spinorEuler_palindromic
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.spinorEuler_zero
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.chi12_hecke_2
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.chi12_hecke_3
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.chi12_hecke_5
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.f22_ramanujan_2_3_5
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.tau_substitution_values
#print axioms BerggrenZeta.B2C2SpinorEulerFactor.chi12_hecke_ne_tau_substitution

-- Round 38 (Golden Jubilee Modules #48 and #49): Genus-2 Brandt-Ihara N=23 & BB qLDPC CSS Orthogonality
#print axioms BerggrenZeta.BrandtGenus2D23.eichler_mass_23
#print axioms BerggrenZeta.BrandtGenus2D23.B23_2_3_comm
#print axioms BerggrenZeta.BrandtGenus2D23.B23_2_5_comm
#print axioms BerggrenZeta.BrandtGenus2D23.B23_3_5_comm
#print axioms BerggrenZeta.BrandtGenus2D23.B23_2_detailed_balance
#print axioms BerggrenZeta.BrandtGenus2D23.B23_3_detailed_balance
#print axioms BerggrenZeta.BrandtGenus2D23.B23_5_detailed_balance
#print axioms BerggrenZeta.BrandtGenus2D23.B23_2_charpoly_factored
#print axioms BerggrenZeta.BrandtGenus2D23.B23_3_charpoly_factored
#print axioms BerggrenZeta.BrandtGenus2D23.B23_5_charpoly_factored
#print axioms BerggrenZeta.BrandtGenus2D23.brandt_level23_graph_RH
#print axioms BerggrenZeta.CSSOrthogonalityQLDPC.css_orthogonality_of_commute
#print axioms BerggrenZeta.CSSOrthogonalityQLDPC.bivPoly_commute
#print axioms BerggrenZeta.CSSOrthogonalityQLDPC.torusShiftX_comm_Y
#print axioms BerggrenZeta.CSSOrthogonalityQLDPC.bivariate_bicycle_css_orthogonal
#print axioms BerggrenZeta.CSSOrthogonalityQLDPC.grossCode_144_12_12_css_orthogonal
#print axioms BerggrenZeta.CSSOrthogonalityQLDPC.bb72_12_6_css_orthogonal

-- Round 39 (Modules #51 and #52): Nahm Rogers-Ramanujan & Prime-Chord Incommensurability
#print axioms BerggrenZeta.NahmRogersRamanujanBridge.rrRoot_nahm_eq
#print axioms BerggrenZeta.NahmRogersRamanujanBridge.rrRoot_unique_pos
#print axioms BerggrenZeta.NahmRogersRamanujanBridge.fibTau_fusion
#print axioms BerggrenZeta.NahmRogersRamanujanBridge.rrRoot_eq_a23_2_plus
#print axioms BerggrenZeta.NahmRogersRamanujanBridge.rrProd10_mul_denom
#print axioms BerggrenZeta.NahmRogersRamanujanBridge.rogers_ramanujan_mod_q10
#print axioms BerggrenZeta.PrimeChordIncommensurability.prime_log_linear_independent_int
#print axioms BerggrenZeta.PrimeChordIncommensurability.prime_log_linear_independent_rat

-- Round 40 (Modules #55 and #56 — Gems 6 & 7): MZV Stuffle & Silver-Ratio Pell Spine
#print axioms BerggrenZeta.MZVStuffleIdentity.mzv_stuffle_identity
#print axioms BerggrenZeta.MZVStuffleIdentity.mzv_stuffle_2_2
#print axioms BerggrenZeta.MZVStuffleIdentity.mzv_stuffle_2_3
#print axioms BerggrenZeta.MZVStuffleIdentity.harmSum_2_3_val
#print axioms BerggrenZeta.MZVStuffleIdentity.doubleHarmSum_2_2_3_val
#print axioms BerggrenZeta.SilverRatioPellSpine.MB_det
#print axioms BerggrenZeta.SilverRatioPellSpine.MB_trace
#print axioms BerggrenZeta.SilverRatioPellSpine.deltaS_sq
#print axioms BerggrenZeta.SilverRatioPellSpine.silver_hypotenuse_eigenvalue
#print axioms BerggrenZeta.SilverRatioPellSpine.MB_silver_eigenvector
#print axioms BerggrenZeta.SilverRatioPellSpine.bTriple_pythagorean
#print axioms BerggrenZeta.SilverRatioPellSpine.bTriple_leg_diff_alternating
#print axioms BerggrenZeta.SilverRatioPellSpine.bTriple_leg_diff_abs_one

-- Round 41 (Modules #57 and #58): Fibonacci Yang-Baxter Braid & Tachyon-Free p-Adic AdS
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.Fmat_sq
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.Fmat_unitary
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.Rfib_unitary
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.sigma2_fib_unitary
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.yang_baxter_of_quad
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.fib_phases_quad
#print axioms BerggrenZeta.FibonacciYangBaxterBraid.fibonacci_yang_baxter
#print axioms BerggrenZeta.PadicAdSTachyonFree.padic_bf_square_identity
#print axioms BerggrenZeta.PadicAdSTachyonFree.padic_ads_margin_ge
#print axioms BerggrenZeta.PadicAdSTachyonFree.padic_ads_tachyon_free
#print axioms BerggrenZeta.PadicAdSTachyonFree.non_ramanujan_tachyonic_at_bf
#print axioms BerggrenZeta.PadicAdSTachyonFree.sqisign_genus1_tachyon_free
#print axioms BerggrenZeta.PadicAdSTachyonFree.sqisign_genus2_N23_tachyon_free

-- Round 42 (Modules #60 and #61 — 60th-Module Diamond Milestone!): Simplicial Hodge & Rogers Dilogarithm Pentagon
#print axioms BerggrenZeta.SimplicialHodgeComplex.hodgeLaplacian1_symm
#print axioms BerggrenZeta.SimplicialHodgeComplex.hodgeLaplacian1_quadForm
#print axioms BerggrenZeta.SimplicialHodgeComplex.hodgeLaplacian1_quadForm_nonneg
#print axioms BerggrenZeta.SimplicialHodgeComplex.hodge_kernel_iff
#print axioms BerggrenZeta.SimplicialHodgeComplex.down_up_orthogonal
#print axioms BerggrenZeta.SimplicialHodgeComplex.homological_css_orthogonality
#print axioms BerggrenZeta.RogersDilogarithmPentagon.u3_mem_Ioo
#print axioms BerggrenZeta.RogersDilogarithmPentagon.u4_mem_Ioo
#print axioms BerggrenZeta.RogersDilogarithmPentagon.u5_mem_Ioo
#print axioms BerggrenZeta.RogersDilogarithmPentagon.pentagon_cross_ratio_prod
#print axioms BerggrenZeta.RogersDilogarithmPentagon.pentagon_shift_u3_u4
#print axioms BerggrenZeta.RogersDilogarithmPentagon.nahm_T2_elim
#print axioms BerggrenZeta.RogersDilogarithmPentagon.nahmT2_solution

-- Round 43 (Modules #63 and #65): Lewis-Zagier Period Cocycle & Kauffman Skein Bracket
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.Smat_sq
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.Umat_cube
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.slashS_involutive
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.slashS_preserves_LZ
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.lz_parity_decomp
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.slashS_lzEven
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.slashS_lzOdd
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.lzEven_isLZPeriod
#print axioms BerggrenZeta.LewisZagierPeriodCocycle.lzOdd_isLZPeriod
#print axioms BerggrenZeta.KauffmanSkeinBracket.reidemeister_II_cancel
#print axioms BerggrenZeta.KauffmanSkeinBracket.reidemeister_I_pos
#print axioms BerggrenZeta.KauffmanSkeinBracket.reidemeister_I_neg
#print axioms BerggrenZeta.KauffmanSkeinBracket.kauffmanLoop_expIUnit
#print axioms BerggrenZeta.KauffmanSkeinBracket.kauffmanLoop_pi_div_four
#print axioms BerggrenZeta.KauffmanSkeinBracket.kauffmanLoop_pi_div_five
#print axioms BerggrenZeta.KauffmanSkeinBracket.kauffmanLoop_pi_div_ten

-- Round 44 (Modules #66 and #67): Universal Spectral Conservation & Octonary Cubic Seed
#print axioms BerggrenZeta.UniversalSpectralBridge.spectral_gap_ge_sqrt_sub_one_sq
#print axioms BerggrenZeta.UniversalSpectralBridge.universal_spectral_conservation
#print axioms BerggrenZeta.UniversalSpectralBridge.sqisign_N11_p2_universal
#print axioms BerggrenZeta.UniversalSpectralBridge.sqisign_N14_p3_universal
#print axioms BerggrenZeta.UniversalSpectralBridge.sqisign_N15_p2_universal
#print axioms BerggrenZeta.UniversalSpectralBridge.sqisign_N23_p2_plus_universal
#print axioms BerggrenZeta.UniversalSpectralBridge.sqisign_N23_p3_plus_universal
#print axioms BerggrenZeta.UniversalSpectralBridge.sqisign_N23_p5_plus_universal
#print axioms BerggrenZeta.OctonaryCubicDeltaSeed.diagOctonaryCubic_isHomog
#print axioms BerggrenZeta.OctonaryCubicDeltaSeed.diagOctonaryCubic_euler_identity
#print axioms BerggrenZeta.OctonaryCubicDeltaSeed.diagOctonaryCubic_nonsingular_iff
#print axioms BerggrenZeta.OctonaryCubicDeltaSeed.paired_octonaryCubic_globally_soluble
#print axioms BerggrenZeta.OctonaryCubicDeltaSeed.altFermat_nonsingular_and_soluble

-- Round 45 (Module #69): Extended Binary Golay C24, PSL2(F23) < M24 Invariance & [[23,1,7]] CSS
#print axioms BerggrenZeta.Golay24SelfDual.G24_rows_linearIndependent
#print axioms BerggrenZeta.Golay24SelfDual.G24_self_orthogonal
#print axioms BerggrenZeta.Golay24SelfDual.H23_rows_linearIndependent
#print axioms BerggrenZeta.Golay24SelfDual.H23_css_orthogonal
#print axioms BerggrenZeta.Golay24SelfDual.H23_logical_commutes
#print axioms BerggrenZeta.Golay24SelfDual.logical23_self_anticomm
#print axioms BerggrenZeta.Golay24SelfDual.inGolay24_eq_rowSum
#print axioms BerggrenZeta.Golay24SelfDual.permTau_preserves_golay24
#print axioms BerggrenZeta.Golay24SelfDual.permMu_preserves_golay24
#print axioms BerggrenZeta.Golay24SelfDual.permSigma_preserves_golay24
#print axioms BerggrenZeta.Golay24SelfDual.psl2_23_le_golayAut
#print axioms BerggrenZeta.Golay24SelfDual.G24RowsBV_matches_G24
#print axioms BerggrenZeta.Golay24SelfDual.G24RowsBV_doubly_even

-- Round 46 (Modules #72 & #73): Golay Exact Minimum Distance (d=8, d=7) & Octonary Chevalley-Hensel
#print axioms BerggrenZeta.Golay24ExactDistance.golay24_all_weights_div4
#print axioms BerggrenZeta.Golay24ExactDistance.wtRight12_pos_of_ne_zero
#print axioms BerggrenZeta.Golay24ExactDistance.golay24_min_distance_eight
#print axioms BerggrenZeta.Golay24ExactDistance.golay24_weight8_witness
#print axioms BerggrenZeta.Golay24ExactDistance.golay23_punctured_distance_seven
#print axioms BerggrenZeta.Golay24ExactDistance.golay23_weight7_witness
#print axioms BerggrenZeta.OctonaryChevalleyHensel.octonary_cubic_chevalley_warning
#print axioms BerggrenZeta.OctonaryChevalleyHensel.octonary_cubic_nontrivial_mod_p_zero
#print axioms BerggrenZeta.OctonaryChevalleyHensel.diagOctonaryCubic_hensel_lift

-- Round 46B (Module #75): Brandt Homological 2-Complex & Level N=37 [[18,2,3]] CSS Code
#print axioms BerggrenZeta.BrandtHomologicalCode37.css_orthogonality_of_chain_complex
#print axioms BerggrenZeta.BrandtHomologicalCode37.prodD1_mul_prodD2_eq_zero
#print axioms BerggrenZeta.BrandtHomologicalCode37.prod_css_orthogonal
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_chain_zero
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_css_orthogonal
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_HX_row_weight
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_HZ_row_weight
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_logical_weights
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_logX_in_ker_HZ
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_logZ_in_ker_HX
#print axioms BerggrenZeta.BrandtHomologicalCode37.brandt37_two_logical_qubits
