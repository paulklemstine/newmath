# Round 20 — Catalog applications mining (read-only)

**Date:** 2026-12-30. **Scope:** `/home/raver1975/lean/Catalog` in `Applications`, `Novelty`,
`Physics`, `Geometry`, `Combinatorics`, `Probability`, `Cryptography`, `Tropical`, `EML`,
`Logic`, `Shared`, `Speculative`, `MachineLearning` (`.lake` excluded; `/home/raver1975/lean`
never modified). **Outputs:** this report, `~/newmath/lean/round20-blueprint.md`,
`~/newmath/experiments/round20_catalog_scan.py` (+ `output_round20_catalog_scan.txt`),
`~/newmath/experiments/round20_hypotheses_check.py` (+ `output_round20_hypotheses.txt`).
**Method:** static read-only scan of paths, headers, declarations, duplicate hashes and lexical
`sorry`/`axiom`/`native_decide` counts; no Catalog build (zero `.olean` in checkout).

## 1. Inventory summary

Scanned 5,338 `.lean` files, 1,103,486 lines, 76,030 declarations (lexical counts, not a kernel audit).

| dir | files | lines | decls | sorry | axiom | native_decide |
|---|---:|---:|---:|---:|---:|---:|
| Applications | 498 | 100,941 | 6,840 | 1 | 2 | 20 |
| Novelty | 990 | 210,354 | 13,852 | 6 | 5 | 73 |
| Physics | 409 | 85,108 | 5,634 | 2 | 1 | 40 |
| Geometry | 547 | 104,255 | 7,736 | 3 | 1 | 176 |
| Combinatorics | 308 | 71,893 | 4,889 | 2 | 4 | 11 |
| Probability | 534 | 108,976 | 6,540 | 4 | 1 | 27 |
| Cryptography | 398 | 77,264 | 5,574 | 16 | 1 | 16 |
| Tropical | 316 | 59,086 | 4,414 | 0 | 2 | 11 |
| EML | 47 | 7,201 | 740 | 0 | 0 | 31 |
| Logic | 258 | 62,128 | 4,686 | 5 | 5 | 18 |
| Shared | 398 | 75,629 | 5,244 | 2 | 0 | 20 |
| Speculative | 209 | 42,017 | 3,064 | 108 | 1 | 224 |
| MachineLearning | 426 | 98,634 | 6,817 | 2 | 0 | 18 |
| **TOTAL** | **5,338** | **1,103,486** | **76,030** | **151** | **23** | **685** |

Structural findings: 161 files contain a `sorry`/`axiom` token; 176 exact-duplicate content
groups contain 424 files; several zero-byte/path-wrapper files are not Lean modules.
High-signal files: `Novelty/WeightMonodromy*`, `Novelty/MirrorWeil*`,
`Applications/Combinatorics/TropicalModuliDimension.lean`, `Combinatorics/{Jacobian,
Hyperelliptic,Gonality,Elliptic*}.lean`, `Geometry/Teichmuller/*`, `Geometry/SchubertCalculus/*`,
`Geometry/HodgeTheory/*`, `MachineLearning/BerggrenBoundaryHecke.lean`, `Shared/BerggrenTQC/*`,
`Physics/{QuantumSL2Braiding,QuantumDoubleBraided,QuantumGravityTuraevViro,Chaos/*}.lean`,
`Novelty/{StrangeAttractorZeta,SiegelWeilE8Theta*,DiophantineLattice*}.lean`,
`MachineLearning/{GoldenMeanZeta,PRNG*}.lean`, `Probability/PRNG*`,
`Logic/AlmostLossless/Hashing.lean`, `Applications/BettiWhittaker/PeriodAlgebra.lean`,
`Novelty/HRRMatroidBoolean.lean`, `Cryptography/BerggrenSpectral/*`.

## 2. Top 15 hidden gems

All 15 families are `sorry=0`, `axiom=0`, MD5-unique in scope (one has one `native_decide`).
"Hidden" = not cited in `newmath/round9`–`round19` notes.

1. **Tropical graph Jacobian.** `Combinatorics/Jacobian.lean`: `TropicalRR.finite_jac`, `jacEquivQReduced`, `jac_subsingleton_iff_isTree`, `card_jac_le_prod_degree`; quote "the Jacobian of a connected graph is finite". Pairs with `Hyperelliptic.lean` (`hyperelliptic_iff_gonality_eq_two`) and `Gonality.lean` (`gonality_top`). **Why:** finite abelian `Jac(G)` is the tropical/function-field class-group analogue. 0 sorry.

2. **Tropical moduli `M_g^trop`.** `Applications/Combinatorics/TropicalModuliDimension.lean`: `StableType.vertex_bound` (`v+2≤2g`), `StableType.edge_bound` (`e+3≤3g`), `StableType.jacobianDim_eq`, `stableTypes_finite`; quote "for fixed `g` there are only finitely many types, so the cone complex is a finite fan." **Why:** exact combinatorial backbone for tropical moduli, paired with graph Jacobian. 0 sorry.

3. **Torus moduli, systole, length spectrum.** `Geometry/Teichmuller/SystoleFunctional.lean`: `sys_isLeast`, `sys_smul`, `sys_le_hermite`, `sys_rho`, `sys_I`, `log_sys_div_le_moduliDist`; `ModuliSpace.lean`: `exists_nontrivial_stabilizer`, `exists_order_three_stabilizer`; `LengthSpectrum.lean`: `mem_lengthSpectrum_iff` ("spectrum is exactly `{log((n+√(n²−4))/2) : n≥3}`"). **Why:** `SL(2,ℤ)` cusps/orbifolds and geodesic lengths calibrate our cusp/Maass/Mayer model. 0 sorry.

4. **Berggren boundary Hecke/transfer operator.** `MachineLearning/BerggrenBoundaryHecke.lean`: `hecke_transl` (`TU=3·id`), `heckeSq`, `hecke_eigen_decomposition`, `hecke_eigenvalue_dichotomy`, `silver_unit_not_hecke_eigenvalue`, `hecke_eigenvalue_not_tempered`, `satake_product_ne_two`; quote "every observable splits canonically into Hecke eigencomponents." **Why:** exact transfer/Hecke spectral dichotomy plus Satake obstruction; links our Maass/Selberg and Berggren transfer work. 0 sorry.

5. **Dynamical zeta / Artin–Mazur / Ruelle cluster.** `Novelty/StrangeAttractorZeta.lean`: `adjMatrix_pow_apply`, `card_closedWalk_eq_trace`, `trace_pow_eq_of_conjugate`; `MachineLearning/GoldenMeanZeta.lean`: `trace_transferMatrix_pow`, `censusSeries_rational`, `censusSeries_det_transferMatrix` (zeta `1/(1−X−X²)`); `Physics/Chaos/ChaosExtensions.lean`: `SymplecticRuelleData`, `two_mul_entropy_le`, `symplectic_horseshoe_bound`; `EntropyLyapunov.lean`: `RuelleData`, `catMapRuelleData`. **Why:** exact spectral determinants/traces and entropy bounds for our Mayer/zero-sum tests.

6. **Weight-graded formality / Massey vanishing.** `Novelty/WeightMonodromyFormality.lean`: `WeightedDGA`, `IsWeightPure`, `StrictFormalityData`, `nonempty_strictFormalityData_of_weight_purity`; `WeightMonodromyScaled.lean`: `formality_of_pureFor`; `WeightMonodromyMassey.lean`: `massey_zero_of_formality`, `massey_zero_of_weightPure`, `not_weightPure_of_massey`; quote "purity kills everything off the diagonal." **Why:** motive/period bridge to level-2 MZV via Massey products. 0 sorry.

7. **Weight-two Hodge filtration.** `Geometry/HodgeTheory/Filtration.lean`: `recover_H11`, `filtration_determines_decomposition`, `nonempty_of_trivial`; `Defs.lean`: `WeightOneHodgeData`; `TensorHom.lean`: `HodgeMorphism`; quote "`H^{p,q}=Fᵖ ∩ conj(F^q)`" and "linear-algebraic shadow of the degeneration of the Hodge-to-de Rham spectral sequence." **Why:** formal period/motive skeleton for `P_C`.

8. **Arithmetic mirror symmetry / Newton polygon.** `Novelty/MirrorWeilReciprocity.lean`: `middleFactor_functional_equation`, `prompt_exponent_is_refuted`; `MirrorWeilCoefficients.lean`: `middlePoly_graded_palindromy`, `prompt_coefficient_exponent_refuted`; `MirrorWeilNewton.lean`/`MirrorWeilSlopes.lean`: `middlePoly_hodge_divisibility`, `middlePoly_sign_eq_normalized_det`; quote functional equation is "a palindromy of the integer coefficient vector with graded weights." **Why:** coefficient-level functional equation/Newton inequalities for our genus-2 `P_C`/L-polynomials. One `native_decide` in `MirrorWeilCoefficients`, rest 0 sorry.

9. **Betti–Whittaker period sign.** `Applications/BettiWhittaker/PeriodAlgebra.lean`: `relation_involutive_forces_sq`, `selfDual_compatible_iff`, `no_selfDual_of_odd`, `selfDual_iff_even_bDeg`; `BottomDegreeParity.lean`: `bDeg` and `n mod 4` trichotomy; quote involutivity of `π↦π∨` "forces `s²=1`". **Why:** exact period signs constrain our MZV/cusp parity relations. 0 sorry.

10. **Braiding, anyons, TQFT state sums.** `Physics/QuantumSL2Braiding.lean`: `kauffman_braid_relation`, `braidRep_of`, `matrixBraidRep`; `QuantumDoubleBraided.lean`: `rack_yang_baxter`, `conj_braid_relation`, `anyon_yang_baxter`, `smatrix_orthogonality`, `smatrix_mul_eq`; `QuantumGravityTuraevViro.lean`: `partitionFunction_eq_turaevViro`, `turaevViro_invariant`, `mappingClassAction_unitary`; `JonesPolynomialTL.lean`: `bracket_closed_form`, `jones_trefoil`; quote "nondegeneracy of `χ` implies the `S`-matrix ... is invertible." **Why:** closest kernel-checked Chern–Simons/braiding proxy (finite TQFT, no analytic path integral). 0 sorry.

11. **Berggren boundary Cantor / Ising non-universality.** `Shared/BerggrenTQC/ BoundaryBraiding.lean`: `boundary_uncountable`, `wordMat_charge`, `no_berggren_braid_rep` ("no representation of `B₃` sends ... to distinct Berggren generators"); `IsingBraiding.lean`: `ising_braid`, `isingRep`, `Amat_mem_cliff`, `ising_not_dense`; `SilverSpectrum.lean`: `silver_sq`, `bSpine_recurrence`, `W_pow_not_orthogonal`. **Why:** careful negative braiding results for the Berggren/silver spectrum. 0 sorry.

12. **Schubert calculus on flags/Grassmannians.** `Geometry/SchubertCalculus/FlagVariety.lean`: `flagOfPerm`, `eq_flagOfPerm_of_transverse`, `ncard_transverse_flags_eq_factorial` ("exactly `n!` complete flags transverse to a pair of flags in general position"); `FiniteField.lean`: `card_grassmannian_eq_poincare`; `CellCount.lean`: cells have `q^dimCell` elements; `Pieri.lean`: `boxChains_eq_catalan`. **Why:** finite-field AG point counts for function-field tests. 0 sorry.

13. **Elliptic point counts and Frobenius moments.** `Combinatorics/EllipticPointCount.lean`: `card_affineLocus`, `frobTrace_eq_neg_charSum`, `two_dvd_cardPoints_iff`, `frobTrace_twist`; `EllipticSecondMoment.lean`: `second_moment_charSum` (`∑_{a,b}S(a,b)²=q³−q²`), `card_large_frobTrace_le` ("Hasse on average"); `EllipticVerticalMoment.lean`: `vertical_second_moment`, `vertical_second_moment_zero_eq_zero_iff`. **Why:** exact elementary moment toolkit for finite-field coefficient experiments. 0 sorry (`native_decide` only in lab notes).

14. **Covering radius, shifted theta, E8 Hecke data.** `Novelty/DiophantineLatticeShiftedTheta.lean`: `deepHole_isInhomMin`, `standard_covering_radius_least` (`ℤⁿ` radius² `n/4`), `deepHole_spectrum`, `deepHole_gap_two_attained`; `DiophantineLatticeWeightEnumerator.lean`: `diagonal_gap_spectrum_eq`, `standard_multiplicity_even_iff`, `parity_conjecture_false`; `Physics/DiophantineLatticeCoveringRadius.lean`: `covRad` (`ac(a−b+c)/(4ac−b²)`), `coverEnum_complete_invariant`; `SiegelWeilE8Theta{Deepening,Moebius}.lean`: `sigma_hecke_identity`, `rE8_hecke_Tp`, `rE8_moebius_inversion`; quote "covering weight enumerator ... is a complete isometry invariant"; "`r(n)=240σ₃(n)`". **Why:** lattices/ theta/covering/E8 bridge to our `Z_E8^prim(−2)`; theta is shifted lattice count, not holomorphic theta. 0 sorry.

15. **PRNG compression / LFSR complexity / universal hashing.** `MachineLearning/ PRNGCompressionBound.lean`: `KC`, `hybridDecoder`, pigeonhole bound ("PRNGs Cannot Beat the Pigeonhole Bound"); `Probability/PRNGComplexityHierarchy.lean`: `lowComplexityWords_eq_lfsrWords`, `card_lfsrWords_saturate` ("for `n≥2L` ... does not depend on `n`"); `Logic/AlmostLossless/Hashing.lean`: `TwoUniversal`, `collisionProb_le`, `exists_perfect_seed`, `twoUniversal_dotHash`. **Why:** honest PRNG/hash bounds; `2L` saturation is a concrete linear-complexity test bed. 0 sorry.

**Honorable mentions:** `Novelty/HRRMatroidBoolean.lean` (Boolean matroid Chow ring/Hilbert
series); `Cryptography/BerggrenSpectral/*` (exact resonance order, Berggren–Lucas trace
`t_{k+3}=5t_{k+2}+5t_{k+1}−t_k`, `t_p≡5 mod p`); `Novelty/AiryODE.lean` (Airy Wronskian);
`Geometry/Teichmuller/{CuspExhaustion,MahlerCompactness,SecondMinimum}.lean`;
`Shared/ChebotarevGeodesic*.lean` (round-10 noted); `Applications/SelbergCensus/Census.lean`
(countable finite-invariant model only; round-10 noted).

## 3. Eight new hypotheses / projects

**H1. Tropical graph-Jacobian class-group inversion.** Catalog `Combinatorics/Jacobian.lean`
(`finite_jac`, `jacEquivQReduced`, `jac_subsingleton_iff_isTree`). Hypothesis: `Jac(G)` with
`q`-reduced divisors admits the graph analogue of our `P_0=|Cl|⁻¹Σ_χ Qhat_χ/L_A(x⁴,χ)`;
genus 1 (`|Jac|=1`) degenerates as predicted. Experiment: enumerate `q`-reduced divisors and
DFT over `Jac(G)` for `K_4,K_5,C_5` and small graphs (our check: `|Jac|=16,125,5` = spanning
trees), verify convolution/inversion. Novelty check: Catalog has divisor theory only; twisted
character L-functions over tropical Jacobians not found.

**H2. MZV relations as Massey/purity obstructions.** Catalog
`Novelty/WeightMonodromy{Formality,Scaled,Massey}.lean`, `Geometry/HodgeTheory/Filtration.lean`,
`Applications/BettiWhittaker/PeriodAlgebra.lean`. Hypothesis: Round-19 extra level-2 MZV
relations (six at weight 12, nine at weight 16; counts `2D−3−⌊D/2⌋`) are generated by a
purity/triple-Massey mechanism; period signs force remaining parity. Experiment: bigraded MZV
word space `D=4..16`, span of DS+cusp+Hirose+Massey-vanishing relations vs LLL/PSLQ residuals;
finite non-pure `squareDGA` failure test. Novelty check: double-shuffle/Massey literature is
extensive; compare exact `5D−6` formula and formal Massey interpretation carefully.

**H3. Finite transfer-matrix models of Mayer/Maass determinants.** Catalog
`Novelty/StrangeAttractorZeta.lean`, `MachineLearning/{GoldenMeanZeta,BerggrenBoundaryHecke}.lean`,
`Physics/Chaos/*`. Hypothesis: finite Markov truncations of the Mayer operator give rational
`1/det(1−XA)` whose trace/pole expansion approximates Maass/Mayer zeros; `TU=3` and
`silver_unit_not_hecke_eigenvalue` explain absence of nontrivial tempered eigencomponents.
Experiment: compare finite-section `det(1−L_s²)` with Round-19 Mayer roots/residues, fit
Artin–Mazur traces to `Y=10^6` atom counts, check Ruelle equality on cat maps. Novelty check:
Catalog has toy spectral/Ihara RH but no analytic Selberg zeta; inspect dynamical-zeta literature.

**H4. Zero-sum/residue benchmark on finite graph zetas.** Catalog
`Novelty/{StrangeAttractorZeta,GraphZetaGlobalRH,IharaZeta}.lean`. Hypothesis: Round-19
zero-sum residue bookkeeping is exactly verifiable on rational graph zetas with known
determinant and Ramanujan critical circle; signed cancellation criteria become finite
identities. Experiment: apply the `C_c^∞` reconstruction routine to small regular graphs/cycles
with `N` known poles/zeros, measure RMS vs `N` against the 60-zero curve. Novelty check: finite
algebraic explicit formulas exist in `Bridges/GraphZetaPrimeCycle` (round 9/10), so benchmark only.

**H5. Theta-covering + E8 primitive negative theta values.** Catalog
`Novelty/DiophantineLattice{ShiftedTheta,WeightEnumerator}.lean`,
`Physics/DiophantineLatticeCoveringRadius.lean`, `Novelty/SiegelWeilE8Theta*.lean`.
Hypothesis: shifted `2`-torsion gap/covering enumerators plus E8 Hecke arithmetic yield a
finite decomposition or check of `Z_E8^prim(−2)=10π²ζ(3)/(63ζ(5))` and a rank-2/rank-8
theta-Witten dictionary. Experiment: enumerate `2`-torsion cosets of `E8/D4/A2/E6`, compute
shifted theta/cover-enumerator statistics, compare with Witten `B2/G2` values and `Z_E8^prim`;
test binary complete invariant. Novelty check: `θ_E8=E4` coefficient laws are round-9/10
items; novelty is shifted-covering + negative special-value bridge.

**H6. Torus length spectrum as trace-formula calibration.** Catalog
`Geometry/Teichmuller/{SystoleFunctional,ModuliSpace,LengthSpectrum,CuspExhaustion,
MahlerCompactness}.lean`. Hypothesis: exact lengths `log((n+√(n²−4))/2)` and orbifold data
(`i`,`ρ`) test the Selberg/Mayer positive expansion and expose missing cusp/elliptic
corrections; near-degenerate `j=34,35` may reflect orbifold symmetry. Experiment: primitive
torus geodesic counts from `mem_lengthSpectrum_iff`, smoothed `S_{d,m}` Fourier/pole
predictions at `d=1,2,3`, add cone-point terms and measure `R²`/RMS. Novelty check: spectrum
classical; bridge + quantitative test is new.

**H7. Function-field class-group L-functions inside mirror-cohomology palindromy.** Catalog
`Novelty/MirrorWeil{Reciprocity,Coefficients,Newton,Slopes}.lean`,
`Novelty/MirrorPointCountCongruence.lean`, `Geometry/HodgeTheory/Filtration.lean`,
`Geometry/SchubertCalculus/*`. Hypothesis: our genus-2 `C3` curve
`P_C(T)=1−3T+5T²−9T³+9T⁴` and recovered class-group L-polynomials obey
`middleFactor_functional_equation`/`middlePoly_hodge_divisibility`; Newton reflection predicts
slope symmetry, while `MirrorPointCountCongruence` is Hodge–Tate-only and fails generically.
Experiment: verify `S_k=−T P'/P` recurrence (script: `3,−1,9,23,−12,…`, order 4), check
palindromy/Newton slopes, test congruence on `F3` data and Grassmannian `[n choose k]_q`
controls. Novelty check: functional equation classical; new hook is explicit `P_C`/ERH link.

**H8. LFSR/PRNG complexity of primitive-count streams.** Catalog
`Probability/PRNGComplexityHierarchy.lean`, `MachineLearning/PRNGCompressionBound.lean`,
`Logic/AlmostLossless/Hashing.lean`, `Cryptography/BerggrenSpectral/*`,
`Combinatorics/Elliptic*`. Hypothesis: function-field primitive-count/Frobenius-trace sequences
satisfy order-`2g` recurrences, so LFSR complexity `≤2g` and they are non-pseudorandom in the
Catalog `2L` saturation sense — a formal crypto-boundary negative for the class-group inverse
oracle. Experiment: Berlekamp–Massey over `F_p`/`ℚ` on our round-14/15/17 streams, `P_C`
traces and Berggren–Lucas `t_k`; verify saturation at `N=2L`. Novelty check: Catalog has PRNG
limits and elliptic traces separately; link to class-group inverse sequences not found.

## 4. Formalization/implementation hooks and warnings

**Hooks under `~/newmath/lean/`:** `round20-blueprint.md` proposes
`Round20/TropicalJacobian.lean`, `TorusModuliHooks.lean`, `ThetaCovering.lean`,
`WeightMasseyInterface.lean`, `PRNGLinearComplexity.lean`, `PeriodSign.lean`,
`GraphZetaExplicit.lean`. Reuse `RationalScale.*`, `catalog-additions/Algebra/WittenZeta*`,
`berggren-zeta/BerggrenZeta*` and the Round-19 `ArtinTransport` blueprint.

**Warnings:**
- Catalog libraries are top-level (`Combinatorics`, `Novelty`, ...), not `Catalog.*`; several
  files re-declare parent definitions (`Geometry/HodgeTheory/Filtration.lean` repeats
  `HodgeStructureWeightTwo`). Check namespaces/imports before porting.
- Path-wrapper/non-module files: `Geometry/CakeModuli.lean`,
  `Geometry/HodgeTheory/HodgeTheory_Theorems.lean`, `Geometry/HyperbolicPacking_Theorems.lean`,
  `Geometry/TensorHom.lean`; do not import.
- `EML/SPBExtended/SpectralReciprocity.lean` and `LatticeTreeCorrespondence.lean` are
  auto-generated stubs (`SelbergIharaBridge` is three `String` fields; no Selberg-Ihara theorem).
- Exact duplicates: `Novelty/LFunctions/SelbergClassCensus.lean`,
  `Shared/LFunctions/SelbergClassCensus.lean`, `Shared/SelbergClassCensus.lean` identical;
  many `*_Defs.lean`/cross-directory copies; parallel `DiophantineLattice*`/`SiegelWeilE8*`
  variants use different conventions/names — choose one canonical path.
- `Speculative/` is heavily unfinished (108 `sorry`, 224 `native_decide`; e.g.
  `AutoResearch/KleinFourClassField.lean` has 5 `sorry`); `Cryptography/FactoringBarriers/*`
  has several one-`sorry` frontier files. Do not build trusted chains on these.
- Semantic scope traps: `SelbergCensus` is a finite-invariant countability model (explicit
  disclaimer), not analytic Selberg class/zeros; `SiegelWeilE8Theta*` is coefficient/Hecke
  arithmetic, not analytic theta modularity; `IharaZeta`/`GraphZetaGlobalRH` are finite
  spectral statements; `Teichmuller` is rank-two `SL(2,Z)`; `CakeModuli/ModuliDimension` is
  arithmetic dimension only; `TropicalModuliDimension` is cone counts, not intersection theory;
  `MirrorWeil*` is coefficient/root duality; `QuantumGravityTuraevViro` is finite TQFT
  combinatorics, not analytic Chern–Simons.

## 5. Honest note: generated/AI reports vs kernel-checked Lean

The Catalog mixes kernel-checked Lean artifacts with auto-generated/lightweight stubs. All 15
gems have concrete declarations and zero lexical `sorry`/`axiom` hits (one uses one
`native_decide`), but this scan did not rebuild the library (zero `.olean` present); status is
from headers/code/lexical checks only. Separately, `Papers/` and `Articles/` are
Aether/Aristotle-generated prose (Round-12 survey), and `EML/SPBExtended/SpectralReciprocity`
is auto-generated data; treat such claims as leads, never as proof. Even in real Lean files,
finite combinatorial statements often carry analytic-sounding names (`Maass`, `Selberg`,
`theta`, `mirror`, `zeta`, `Hecke`): read hypotheses before citing. All Round-20 work lives
under `~/newmath`; `/home/raver1975/lean` was not modified.
