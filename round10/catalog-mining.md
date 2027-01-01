# Catalog mining — round 10
**Scope:** `/home/raver1975/lean/Catalog/` (8,449 own `.lean` files, excluding `.lake`), Lean v4.28.0.
**Read first:** `round9/catalog-links.md`, `round9/witten-so5.md`, `round9/novelty-and-headline.md`,
`FINAL_REPORT.md`; round-9 listed paths were excluded from the candidate table.
**Method:** `grep -rliF` scans (excluding `.lake`) for all requested terms plus `Solomon`, `Nahm`, `Asai`,
`CF`, `Markoff`, `Weyl`, `Heegner`, `Hilbert class`, `Poisson`; headers/declaration lists read.
Every candidate file below was checked with `grep -c '\bsorry\b'` (all 0). No catalog file modified.
**Headline.** New relative to round 9: an analytic **oriented-double zeta** thread (`NumberTheory/SpectralZeta`,
`Zeta`, `OrientedZeta`), a formal **modular/q-series toolkit** (moonshine eta products, `τ`, `j`, Hecke
recurrences, `E₄²=E₈`, q-Pochhammer, Ramanujan `ρ(q)`), a **class-field/class-polynomial** thread that can
consume `D=−47, h=5`, the **D5 type-channel** matching `47.1.b.a`, new **CF/Pell/Markoff** engines, and
`PGL_d` height-zeta files. `Algebra/WittenZetaB2Instance.lean` appeared during this scan (mtime
2026-12-29 23:02, not in round-9 links; probably a concurrent worker); it already proves the B₂ leading
residue, so re-verify and avoid duplicating it.
---
## 1. Search summary
Raw file counts (excluding `.lake`) are noisy: `Hecke` 460 (mostly max-plus/finite averaging), `zeta` 343,
`partition` 485, `theta` 97, `Chebyshev` 81, `Pell` 93, `Solomon` 45, `Hilbert class` 29, `LFunction` 20,
`Witten` 4. Substantive counts/remarks:
| term(s) | files | note | term(s) | files | note |
|---|---:|---|---|---:|---|
| `Dirichlet series` | 30 | mostly our threads + census | `Euler product` / `EulerProduct` | 28 / 6 | mostly prose; real in `Zeta`, `SpectralZeta`, `EOSRamp` |
| `theta` / `theta series` | 97 / 14 | many `DiophantineLattice` shifted theta | `Eisenstein` | 17 | Eisenstein integers vs series both occur |
| `modular form` / `newform` | 18 / 5 | mostly NeuralCoding models | `Shimura` / `Eichler` / `Deligne` | 8 / 4 / 16 | `LanglandsGL2`, `EichlerShimura`, `DeligneBound` |
| `Bernoulli` | 162 | mostly randomness/combinatorics | `Ramanujan` / `mock` | 46 / 5 | `RamanujanRho*`, `MockThetaF*` |
| `q-binomial` | 4 | `Applications/QBinomial*` | `Maass` | 3 | prose only (Hecke–Maass; Maassen–Uffink) |
| `Selberg` / `Tauberian` | 32 / 3 | census only; no Selberg zeta | `explicit formula` / `zero-free` | 16 / 5 | new `ChebotarevGeodesic` useful |
| `class number` / `class group` | 33 / 50 | new Hilbert-class-field files | `binary quadratic` | 8 | still no arbitrary reduced-form enumerator |
| `Kronecker` / `Hurwitz` | 38 / 6 | mostly unrelated products/quaternions | `hypergeometric` / `elliptic integral` | 1 / 0 | only formal ₂F₁ ODE |
| `continued fraction` / `Pell` | 17 / 93 | `Shared/CFPeriodNull` substantive | `Stern` / `Calkin` | 16 / 0 | Stern mostly small/AutoResearch |
| `Markov` / `Markoff` | 92 / 7 | Markoff-transfer cluster | `Apollonian` | 3 | locator hits only |
| `Shintani`/`Tamagawa`/`Peyre` | 0 | absent | `prehomogeneous`/`multiple zeta`/`double zeta` | 0 | absent |
| `Lambert` | 0 | absent | `Narayana` | 3 | mostly false hits |
| `Witten`/`root system`/`Cartan` | 4 / 7 / 11 | includes new B₂ instance | `Coxeter`/`Dynkin` | 20 / 5 | mostly small/hyperbolic Coxeter |
| `Nahm` / `Asai` | 3 / 10 | new q-series/analytic clusters | `Heegner` / `Hilbert class` | 3 / 29 | new class-polynomial/class-field files |
**Recently added:** 141 own `.lean` files have mtime after 2026-09-25; only
`Algebra/WittenZetaB2Instance.lean` is newer than 2026-12-01. The other 140 match the round-9 audit.
**Negative:** no Shintani/Tamagawa/Peyre/prehomogeneous/multiple-zeta/Lambert/Calkin/elliptic-integral file;
`Algebra/QuadraticFormsNumberFields.lean` is only local-global isotropy infrastructure (no class forms);
`Applications/NahmSums` proves discriminant backbone only (modularity explicitly conjectural);
`Bridges/SpectralReciprocity` is auto-generated formal scaffolding (`partialEulerProduct`, `HeckeOperator`,
no analytic theorem); `Maass` is prose only.
---
## 2. Candidate table (dormant gems; verified declarations)
### Analytic zeta / L-functions / harmonic analysis
| # | file(s), verified names | statement | combination |
|---:|---|---|---|
| 1 | `NumberTheory/SpectralZeta.lean`: `Mobius.OInt.spectralZeta_eq`, `spectralZeta_eq_tsum`, `spectralZeta_two`, `periodPoint`, `one_sub_two_cpow_periodPoint`, `not_orientedRiemannHypothesis`, `orientedRH_strip_iff`, `spectralZetaC` | Oriented double `O=Z[τ]/(τ²−1)`: `ζ_O(s)=ζ(s)²(1−2^{−s})` (`1<re s`); extra zero at `periodPoint=2πi/log2`; RH inside strip unchanged | **Top 1**: express `Z_Δ` via `spectralZetaC(2s)/spectralZetaC(4s)`; quarter-period poles |
| 2 | `NumberTheory/Zeta.lean`: `Mobius.MInt.zetaTilde_eq_tsum`, `zetaTilde_eulerProduct`, `mobiusRH_iff_riemannHypothesis`; `NumberTheory/OrientedZeta.lean`: `Mobius.tsum_kFoldNorm`, `kFoldRiemannHypothesis_iff`, `exists_kFoldNorm` | Möbius zeta `ζ̃=2ζ`; any `k`-fold norm gives `kζ`, so oriented covers cannot move zeros | zero-preservation template for twists; contrast with ramified `1−2^{−s}` factor |
| 3 | `Shared/ChebotarevGeodesic.lean`: `HasErrorExponent`, `HasErrorExponent.add`, `exponent_of_inverse_transform`, `prime_geodesic_of_chebotarev`, `record_chain`; `NumberTheory/ChebotarevGeodesicDensity.lean`: `chebotarev_natural_density` | Error-exponent calculus `π=M+O(x^{θ+ε})`, finite-group character transfer, conditional Chebotarev→prime-geodesic | package our RH error as `HasErrorExponent P (c√·−c'·^{1/3}) (1/8)`; reuse `mono/perturb/const_mul` |
| 4 | `Novelty/AsaiLargeSieve.lean`: `largeSieve_of_quasiOrthogonal`, `largeSieve_twist`; `AsaiLargeSieveCharacters.lean`: `gram_dirichlet_offDiag`, `largeSieve_dirichlet`; `AsaiSecondMoment.lean`: `asai_second_moment_k_aspect`; `AsaiOverlapMultiplicity.lean`: `secondMoment_overlap_le`; `AsaiPeriodicOptimal.lean`: `isLeast_periodic_constant` | Abstract large-sieve/Gram framework; exact Dirichlet-character large sieve; second-moment bounds with overlap/periodic constants | apply `largeSieve_of_diagonal_gram` to class-group characters `Cl(K)^∨` |
| 5 | `Novelty/FunctionalEquationPrimitivity.lean`: `FEPrimitivity.rootNumber_reciprocity`, `rootNumber_sq_self_dual`, `completedLFunction_self_dual`; `...Deep.lean`: `FEPrimitivityDeep.gaussSum_mul_gaussSum_inv_stdAddChar`, `rootNumber_mul_rootNumber_inv`, `rootNumber_sq_self_dual` | completed Dirichlet `L` reflection; root-number reciprocity `W(χ)W(χ⁻¹)=1` for nontrivial `χ mod p` (prime modulus); real case `W²=1` | **Top 5**: completed Hecke `L_K(s,χ)` root-number reciprocity for `Cl(ℚ(√−47))` |
| 6 | `Novelty/JacobiGaussPhaseCollapse.lean`: `JacobiGaussPhase.tau_sq_squarefree`, `tau_mul_coprime`, `norm_tau_squarefree`, `tau_eq_of_gaussSign_squarefree`, `gaussSumPrime_sq` | Jacobi Gauss sum `τ(N)²=±N`, `|τ(N)|=√N`, multiplicativity, phase depending only on `N mod 4` | exact Gauss-sum arithmetic for quadratic twists/root-number checks |
| 7 | `Applications/LFunctionUniverse/{FiniteInvariantCensus,Synthesis,SelbergCensus}.lean`: `SelbergDatum.exists_equiv_nat`, `countable_of_faithful_finite_encoding`, `census_finite` | countable finite-invariant model/census of L-functions; **no analytic Selberg-class injection** | finite bookkeeping home for our coefficient packets; do not cite as analytic equivalence |
| 8 | `Algebra/PGLQuotient/HeightZetaRankTwo.lean`: `heightZeta_rank_two`, `vertexMass_rank_two`, `heightZeta_rank_two_unbounded`; `HeightZetaGeneral.lean`: `heightZeta_rational_general`, `heightZeta_unbounded_general` | height zeta `Z_d(s)=Σ_λ α(λ)^s/|Aut λ|` rational in `u=q^{s/d}`, pole at `s=d`; real positive moment only | compare with Witten/Solomon lattice zeta as prehomogeneous-style model; no complex continuation |
### Theta, modular forms, q-series, eta products
| # | file(s), verified names | statement | combination |
|---:|---|---|---|
| 9 | `Applications/EisensteinPowerCongruence.lean`: `sigma7_sub_sigma3_dvd`, `sigma_sub_dvd_of_pow`, `sigma7_modulus_isGreatest`, `E8_normalized_congruence`, `convolution_law_two` | arithmetic shadow of `E₄²=E₈`: `120∣σ₇(n)−σ₃(n)`, `24∣σ₅−σ₃`; sharp moduli + `E₈` normalization congruence | combine with `SiegelWeilE8Theta*` and CM `θ`; lattice theta congruence checks |
| 10 | `Shared/MoonshineTauHecke.lean`: `tau_hecke_prime_square`, `tau_hecke_mul`, `tau_hecke_eight`, `tau_ramanujan_congruence`, `tau_ne_zero_below_nine`; `NumberTheory/MoonshineNewtonRecursion.lean`: `newton_recursion`, `coeff_logDerivEta`; `NumberTheory/LanglandsRamanujanTau.lean`: `Langlands.hecke_unique`, `tau_four`, `tau_eight`, `tau_clebsch_gordan`; `LanglandsTensorTransfer.lean`: `symEuler_tensor_one`, `symL_tensor_one` | formal Q-expansions/`j`/first `τ`, Hecke recurrences; arbitrary eta-quotient coefficient recursion via log derivative; Satake Euler tensor transfer | **Top 4**: host exact q-expansions/Hecke recurrences of `4.5.b.a`, `3.7.b.a`; use `hecke_unique` |
| 11 | `Applications/NahmSums/Discriminant.lean`: `det_congr`, `disc_invariant`, `disc_directSum_mul`, `realizable`; `DiscriminantSet.lean`: `target_characterization`; `QPochhammer.lean`: `qPoch_natDegree` | rank-4 Nahm discriminant invariant, target `{8,12,16}`, q-Pochhammer degree; modularity remains conjectural | match a rank-4 Nahm q-series to CM `θ`/eta quotient; combine with q-binomial tools |
| 12 | `Novelty/RamanujanRhoMockTheta.lean`: `rho_head`, `sign_law_finite`, `positive_class_pos`, `negative_class_zeros`; `RamanujanRhoFactorization.lean`: `factor_cube_identity`, `denominator_factorization` | finite verification of Ramanujan `ρ(q)` sign law/zero set `{2,4,8,11,20}` for `n≤150`; telescoping denominator | finite q-series sign/zero-law template for CM theta coefficients |
| 13 | `Applications/QBinomialGaussProduct.lean`: `qBinom_mul_qPoch`, `qBinom_alternating_sum`, `qGalois_rec`; `QVandermondeQBinomial.lean`: `qBinom_rothe`, `qBinom_vandermonde`; `QBinomialQLucas.lean`: `qBinom_qLucas`; `QBinomialRogersSzego.lean`: `qRS_rec` | q-binomial product/Vandermonde/Rothe, q-Lucas at roots of unity, Rogers–Szegő ladder | reusable algebra for theta/Jacobi triple-product and q-series identities |
| 14 | `Algebra/NeuralCoding/Langlands.lean`: `thetaPartial`, `ThetaCubeData`, `ShimuraLiftData`, `chi_neg4`, `shimuraLift_3_2` | auto-generated scaffolding for `θ₃`, weight `3/2`, Shimura lift, `χ₋₄`; only trivial lemmas | natural filename home, not a theorem source; do not cite as theta/Shimura formalization |
| 15 | `Novelty/SiegelWeilE8Theta*.lean` + new `Applications/SiegelWeilE8ThetaContrarian.lean`: `sigma3_mod_six`, `sigma3_eq_lower_bound_iff_prime`, `rE8_not_multiplicative`, `hecke_recurrence_composite_fails` | `rE8(n)=240σ₃(n)` coefficient/Hecke model; counterexamples to naive multiplicativity/composite recurrence | arithmetic `θ_{E8}` template; not analytic theta series |
### Class groups, class fields, singular moduli, Heegner
| # | file(s), verified names | statement | combination |
|---:|---|---|---|
| 16 | `NumberTheory/HilbertClassFieldDescent.lean`: `eq_bot_or_eq_top_of_classNumber_prime`, `existsUnique_intermediateField`, `classFieldGL1Correspondence`; `HilbertClassFieldLanglands.lean`: `finrank_one_iff_ringOfIntegers_pid`, `galoisGroup_commutative`; `CyclicClassGroupDescent.lean`: `existsUnique_intermediateField_finrank`; `ClassFieldTransfer.lean`: `pow_finrank_eq_one_of_finrank_eq_classNumber`; `Applications/Langlands/IdeleClassGroup.lean`: `heckeCharEquiv` | conditional Hilbert class field arithmetic: intermediate fields ↔ subgroups of `Cl(O_K)`; prime `h` ⇒ no intermediate fields; cyclic `Cl` ⇒ unique field of each degree; Hecke chars = idèle class chars | **Top 2**: instantiate for `K=ℚ(√−47)`, `h=5`; `H/K` C5 no intermediates and `H/Q` D5 data |
| 17 | `Cryptography/SingularModuli/GcdCriterion.lean`: `evalGcd_nontrivialDivisor_iff`, `singularModuli_blind_of_no_roots`; `RootCount.lean`: `successCount_eq`, `rootCount_le_natDegree`, `successCount_le`; `SqrtBarrier.lean`: `successDensity_le_balanced`, `expected_trials_ge`, `multiDiscriminant_successDensity_le_balanced` | gcd/root-count arithmetic for arbitrary monic `H` and semiprime `N`; useful density `≤h(1/p+1/q)`, balanced `≤4h/√N`, expected trials `√N/(4h)` | combine with `H=H_{−47}` of degree `h=5`; exact successCount once `H_{−47}` is constructed |
| 18 | `MachineLearning/QuinticTypeChannel/DihedralD5.lean`: `TypeChannel.DihedralD5.cosetObs_mul`, `commutator_eq_rotations`, `typeObs_eq_one_iff_orderOf`, `typeObs_determines_cosetObs`, `table_eq` | D5 group model: rotations/reflections as `typeObs`, abelianization `cosetObs`, all rotations commutators, exact group table | **Top 2**: factor types of `H_{−47}` mod `p`: `[1^5]` identity, `[5]` rotation, `[1,2,2]` reflection |
| 19 | `Novelty/CyclotomicGL1Langlands.lean`: `CyclotomicGL1.frobeniusIso`, `dirichletToGalois_bijective`, `correspondence`; `CyclotomicGaloisDegree.lean`: `card_galois_eq_totient`, `isCyclic_galois_prime` | constructive Artin reciprocity/GL(1) character correspondence over cyclotomic fields; degrees/cyclicity | template for class-group characters/Hecke GL(1); compare abelian `C5` with nonabelian `D5` |
| 20 | `Novelty/Heegner163.lean`: `elementary_footprint_of_163`, `sharp_runs_43_67_163`, `all_three_cube_plus_744`, `max_of_heegner_list` | finite verifications for discriminants 43,67,163: prime runs, `640320³+744`, finite-list max; **not** Stark–Heegner | supporting class-number-one arithmetic footprint only |
| 21 | `Algebra/ClassGroupResidueDial*` and old class files | still no `h=5` class group/`Cl=C5` multiplication table; `ClassGroupDial*` cap at `h=2,3,4` | port D=−47 reduced forms/composition; then apply `eq_bot_or_eq_top_of_classNumber_prime` |
### Lie / Witten / Coxeter / lattice and Pell dynamics
| # | file(s), verified names | statement | combination |
|---:|---|---|---|
| 22 | `Algebra/WittenZetaB2Instance.lean` (**new, mtime 23:02**): `WittenZeta.b2`, `b2_universalLeadingResidue`, `b2_so5LeadingResidue_value`, `b2_countingConstant_six`, `b2_residue_transfer_six`, `b2_criticalExponent` | B₂ instance of `WittenZetaLeadingResidue`: `Res_{1/2}A_all=Γ(1/4)²/(8√(2π))`; `K=6` transfer giving `√3Γ(1/4)²/(8√π)` | realises round-9 top item; extend to `q₂=1/3`/`Z_Δ` residue; coordinate before duplicating |
| 23 | `NumberTheory/SolomonZeta/Index.lean`: `indexCount_prime`, `indexCount_int_eq_one`; `Applications.lean`: `card_index_p_sublattices_geom`, `quotIsoCount_int_zmod`; `Examples.lean`: `weighted_count_zmod_two_primes`, `totient_mul_quotIsoCount_zmod`; `AbelianPGroup.lean`: `autCard_mul_quotIsoCount_pGroup`; `PartitionType.lean`: `autCard_mul_quotIsoCount_partition` | Solomon lattice-zeta coefficients: `p`-coefficient of `Z^n` is `1+p+…+p^{n−1}`; rank 1 is ζ; local multiplicity; Hall formula for abelian `p`-groups | new lattice-zeta object; next target `ζ_{Z²}(s)=ζ(s)ζ(s−1)`; compare with Witten/B₂ |
| 24 | `Shared/CFPeriodNull.lean`: `pell_pm_one_of_d_eq_one`, `cfRun_pell`, `pell_unit_splits`, `negPell_odd_prime_factor_one_mod_four`, `cf_q_ge_fib`, `cf_partial_quotient_le_two_a0`; `Computation/BerggrenPellClassification.lean`: `pell_classification`, `dist_base_quantized`, `dist_pellOrbit`; `Cryptography/MarkoffTransfer/MarkoffCore.lean`: `markoff_reach`, `markoff_descent_le` | CF/Pell PQa machine, fundamental units, negative Pell congruence, Fibonacci growth; conics `m²−kmn−n²=1` classified with exact hyperbolic distances; Markoff tree theorem | **Top 3**: B2 Berggren spine pairs satisfy `m²−2mn−n²=±1`; extend finite `BerggrenPellComplete` |
| 25 | `Bridges/HyperbolicCoxeterCommensurability.lean`: `gram_offdiagonal_mem_Ioc`, `card_image_invariant_le`, `exponential_growth_in_volume`; `Geometry/SchubertCalculus/Mahonian.lean`: `sum_pow_invCount`, `invCount_liftPerm` | hyperbolic Coxeter Gram constraints/commensurability counting; Mahonian identity `Σ_w q^{inv w}=[N]_q!` | Coxeter/root-system sidecar; type-A enumerations near Witten |
| 26 | `Probability/LowerBoundsSharp.lean`: `ThreeCubes.repCount_ge_nineteen`, `repCount_rpow_ge`; `LowerBounds.lean`: `repCount_ge` | unconditional `repCount N ≫ N^{19/27}` (sharpening `N^{5/9}`) for sums of three cubes via injective cube parameters | adjacent analytic-NA gem; compare additive-count methods with theta/CM lattice counts |
---
## 3. Top five actionable combinations
### Top 1 — `Z_Δ` as a quotient of oriented-double spectral zeta; quarter-period poles
**Catalog:** `Mobius.OInt.spectralZeta_eq` (`spectralZeta s=ζ(s)²(1−2^{−s})`, `1<re s`), `periodPoint=2πi/log2`,
`one_sub_two_cpow_periodPoint`, `spectralZetaC` (continuation `ζ(s)²(1−2^{−s})`), `orientedRH_strip_iff`.
**New:** `Z_Δ(s)=A_all(s)/[(1+2^{−2s})ζ(4s)]`, `A_all=ξ_{B₂}`, denominator zeros at
`s=−(2m+1)periodPoint/4` (period 16 in `X`).
**Lean sketch (proposed):**
```lean
theorem areaZeta_eq_spectralZeta_quotient (s : ℂ) (hs : 1 < s.re) :
    A_all s / ((1 + (2:ℂ)^(-2*s)) * riemannZeta (4*s)) =
      A_all s * spectralZetaC (2*s) * riemannZeta (4*s) / (riemannZeta (2*s)^2 * spectralZetaC (4*s)) := by ...
theorem quarterPeriod_pole (m : ℤ) : let s : ℂ := -((2*m+1 : ℤ) : ℂ) * Mobius.OInt.periodPoint / 4
    (1 : ℂ) + (2:ℂ)^(-2*s) = 0 := by ...
```
**Why/test:** algebraic from `spectralZetaC(2s)/spectralZetaC(4s)`. `spectralZetaC(4s)` vanishes at every
quarter-period; in the quotient even multiples cancel against `spectralZetaC(2s)`, odd multiples are exactly
the `1+2^{−2s}` poles. Test `s=2` gives `Z_Δ(2)=1/34`; fit residual `P(X)−c√X−CX^{1/3}` in `u=ln X` at
frequency `π/(2ln2)` and compare with `A_all(iτ_m)/(2ln2·ζ(4iτ_m))`.
**Novelty judgment:** new explicit unification of Pythagorean area series with the catalog oriented-double zeta;
modest observation, not deep, but not found in prior literature.
### Top 2 — D=−47 Hilbert class field, D5, and factorization of `H_{−47}`
**Catalog:** `HilbertClassFieldDescent.eq_bot_or_eq_top_of_classNumber_prime`, `existsUnique_intermediateField`;
`CyclicClassGroupDescent.existsUnique_intermediateField_finrank`; `IdeleClassGroup.heckeCharEquiv`;
`DihedralD5.cosetObs_mul`, `commutator_eq_rotations`, `typeObs_eq_one_iff_orderOf`, `table_eq`;
`SingularModuli.evalGcd_nontrivialDivisor_iff`, `successCount_eq`, `successCount_le`.
**New:** `Cl(ℚ(√−47))≅C5`, five reduced forms, `47.1.b.a` (D5 Artin rep), `h=5`.
**Lean sketch (proposed):**
```lean
theorem D47_HCF_no_intermediate (K H : Type*) [Field K] [NumberField K] [Field H] [Algebra K H]
    [FiniteDimensional K H] [IsGalois K H] (e : (H ≃ₐ[K] H) ≃* ClassGroup (RingOfIntegers K))
    (h5 : classNumber K = 5) (L : IntermediateField K H) : L = ⊥ ∨ L = ⊤ :=
  HilbertClassFieldDescent.eq_bot_or_eq_top_of_classNumber_prime K H e L (by rw [h5]; norm_num)
```
**Why/test:** class-field files assume `e`; D=−47 makes the conditional hypotheses concrete. Also
`TypeChannel.DihedralD5.typeObs` should match factorization type of `H_{−47} mod p`: `[1^5]` principal split,
`[5]` nonprincipal split, `[1,2,2]` inert; combine with `SingularModuli` gcd count (`H.natDegree=5`).
Test: compute the five CM `j`-values/`H_{−47}`, factor mod first few hundred primes, compare with class of
prime ideal from reduced forms.
**Novelty judgment:** classically standard (class field theory/Deuring), but a new explicit Lean+computational
theorem for D=−47 and the D5 table; no new research theorem.
### Top 3 — B2 Berggren spine = alternating positive/negative Pell conic
**Catalog:** `Shared/CFPeriodNull.pell_pm_one_of_d_eq_one`, `cfRun_pell`, `pell_unit_splits`,
`negPell_odd_prime_factor_one_mod_four`, `cf_q_ge_fib`; `BerggrenHyperbolic.pell_classification`,
`dist_base_quantized`, `dist_pellOrbit`; `Algebra/BerggrenPellComplete.B2iter`/`B2hyp` (finite checks only);
`MarkoffCore.markoff_reach`.
**New:** B2-spine seed pairs `(2,1),(5,2),(12,5),(29,12),…` from the B₂ branch of `(3,4,5)`; recurrence
`h_{n+2}=6h_{n+1}−h_n`.
**Lean sketch (proposed):**
```lean
def b2Pair : ℕ → ℤ × ℤ := ...  -- (2,1),(5,2),(12,5),...
theorem B2_pair_conic (n : ℕ) : let p := b2Pair n; p.1^2 - 2*p.1*p.2 - p.2^2 = if n % 2 = 0 then -1 else 1 := by ...
theorem B2_hyp_recurrence (n : ℕ) : B2hyp (n+2) = 6*B2hyp (n+1) - B2hyp n := by ...
theorem B2_pell_complete (m n : ℤ) (hm : 0 < m) (hn : 0 ≤ n)
    (h : m^2 - 2*m*n - n^2 = 1 ∨ m^2 - 2*m*n - n^2 = -1) : ∃ k : ℕ, b2Pair k = (m,n) := by ...
```
**Why/test:** `pell_classification` classifies `=1` conic; odd spine steps are negative Pell `=−1`, and
`CFPeriodNull` supplies CF invariants. `BerggrenPellComplete` only checks `n<5` by `native_decide`; this
replaces them with all-`n` results. Test 10^5 pairs; verify sign alternation/coverage and hyperbolic `dist`
against `dist_pellOrbit` at even steps.
**Novelty judgment:** classical Pell fact, but a genuinely new all-`n` combined theorem/formalization; good
companion to round-9 Berggren dynamics.
### Top 4 — Machine-checked CM newform q-expansions in the moonshine/Hecke environment
**Catalog:** `MoonshineTauHecke.tau_hecke_prime_square`, `tau_hecke_mul`, `tau_ramanujan_congruence`;
`MoonshineNewtonRecursion.newton_recursion`, `coeff_logDerivEta`; `Langlands.hecke_unique`, `tau_four`,
`tau_clebsch_gordan`; `Bridges/NeuralCoding/LanglandsGL2.hecke_eigenvalue_p_squared` (round 9).
**New:** `Θ₄=4f_{4.5.b.a}` (`q−4q²+16q⁴−14q⁵−64q⁸+81q⁹+…`), `Θ₆=6f_{3.7.b.a}`
(`q−27q³+64q⁴−286q⁷+…`), tree-angle dictionary.
**Lean sketch (proposed):**
```lean
def A4 : ℕ → ℤ := harmonicTheta4Coeff   -- Σ_{z∈ℤ[i]} Re(z⁴) q^{N z}
def A6 : ℕ → ℤ := harmonicTheta6Coeff
theorem theta4_head : A4 1 = 1 ∧ A4 2 = -4 ∧ A4 4 = 16 ∧ A4 5 = -14 ∧ A4 8 = -64 ∧ A4 9 = 81 := by decide
theorem theta4_hecke_good_prime (p : ℕ) (hp : p.Prime) (hp2 : p ≠ 2) : A4 (p^2) = A4 p^2 - p^4 := by ...
```
analogous `A6 (p²)=A6 p²−p⁶` for `p≠3`; at ramified `p=2,3` use degree-one Euler factors
(`A4 4=A4 2²`, `A6 9=A6 3²`), not the good-prime recurrence.
**Why/test:** catalog has `τ`/Euler recurrences but no CM q-expansion; natural consumer of `hecke_unique`.
Test `A4,A6` to `N=5000` by exact lattice sums; compare with recursions and LMFDB; compare tree-angle series.
**Novelty judgment:** classical Hecke/CM math, new formal dictionary/artifact; not new research theorem itself.
### Top 5 — Completed class-group Hecke L-functions and root-number reciprocity for D=−47
**Catalog:** `FEPrimitivityDeep.rootNumber_mul_rootNumber_inv`, `rootNumber_sq_self_dual`,
`gaussSum_mul_gaussSum_inv_stdAddChar`, `completedLFunction_inv_eq`; `JacobiGaussPhase.tau_sq_squarefree`,
`norm_tau_squarefree`; `IdeleClassGroup.heckeCharEquiv`; round-9 `QuadraticHecke`.
**New:** `P_K=(w_K/(h_K ζ(2s)))Σ_χ L_K(s,χ)`, `Res P_K=12/(π√|D|)`; for `D=−47`, `Cl=C5` has conjugate
characters `χ₁,χ₁⁻¹` with values in `ℚ(√5)`.
**Lean sketch (proposed):**
```lean
noncomputable def completedLK (χ : ClK →* ℂˣ) (s : ℂ) : ℂ := ...
theorem LK_rootNumber_reciprocity (χ : ClK →* ℂˣ) (hχ : χ ≠ 1) : W χ * W χ⁻¹ = 1 := ...
theorem LK_completed_functional_equation (χ : ClK →* ℂˣ) (hχ : χ ≠ 1) (s : ℂ) :
    completedLK χ s = W χ * completedLK χ⁻¹ (1 - s) := ...
theorem D47_PK_decomposition (s : ℂ) : P_K s = (2 / (5 * riemannZeta (2*s))) * (LK 1 s + LK χ₁ s + LK χ₁⁻¹ s) := ...
```
**Why/test:** `P_K` is class-group orthogonality; functional equation/root numbers are the missing analytic
completion matching the `L(s,χ)` side. Catalog root-number reciprocity is only for Dirichlet chars mod prime
`p`; transporting to finite Hecke chars of `ℚ(√−47)` is a concrete gap. Test first 10^4 coefficients from
reduced forms; check `Res P_K=12/(π√47)` and `W(χ₁)W(χ₁⁻¹)=1` from a finite Hecke/Gauss sum.
**Novelty judgment:** standard class-field/analytic theory, new explicit formal bridge and D=−47 instance.
**Runner-up:** `Shared/ChebotarevGeodesic.HasErrorExponent` is the perfect predicate for our headline
`P(X)=cX^{1/2}−c'X^{1/3}+O(X^{1/8+ε})`; formalize `HasErrorExponent P (fun X=>c√X−c'X^{1/3}) (1/8)` using
`HasErrorExponent.add/const_mul/perturb`. Also `SolomonZeta.indexCount_prime` targets
`ζ_{Z²}(s)=ζ(s)ζ(s−1)` by multiplicative coefficient assembly.
---
## 4. Convention traps / do-not-overclaim notes
1. **`WittenZetaB2Instance.lean` is new during scan** (mtime 23:02, not in round-9 links); verify build and avoid duplicate work. It has B₂ residue/transfer but no `q₂=1/3`, `Z_Δ`, or continuation.
2. **`Mobius.SpectralZeta`/`Zeta` are nonclassical.** `spectralZeta` is an Euler product for `1<re s`; zeros at `periodPoint=2πi/log2` require `spectralZetaC=ζ(s)²(1−2^{−s})`. `MobiusRiemannHypothesis` and `OrientedRiemannHypothesis` are not Mathlib `RiemannHypothesis`; `orientedRH_strip_iff` only inside strip. Our log poles are at `−(2m+1)·periodPoint/4`, not `periodPoint`; even quarter-periods cancel in `Z_Δ`.
3. **`Zeta.lean` “class number one” is Möbius integers** (`Mobius.MInt`), not a number field; never cite it for imaginary quadratic class numbers.
4. **Moonshine/eta statements are truncated formal series** (`deltaPart m`, `m≥7`, coefficient bounds; `PowerSeries ℤ`), not analytic modular forms; `LanglandsRamanujanTau` is the `p=2` Satake specialization.
5. **No holomorphic level-3/4 theta series or Hecke `T_p` in catalog.** `SiegelWeilE8Theta*`, `EisensteinPowerCongruence`, `NahmSums`, `Algebra/NeuralCoding/Langlands` are coefficient/arithmetic skeletons. `NahmSums` modularity is conjectural; `thetaPartial`/`ThetaCubeData`/`ShimuraLiftData` are auto-generated definitions, not theta/Shimura theorems. `Bridges/LieEquivariantLearning` §8 mentions Weyl dimension but only proves trivial dimension arithmetic.
6. **`Eisenstein` overloaded:** `EisensteinRepresentation`/`CmEcmOrderEisenstein` = Eisenstein integers and `j=0` CM curves, not Eisenstein series; `EisensteinPowerCongruence` is arithmetic shadow only.
7. **CM-ECM files are weight-2 curve traces**, not weight-7 newform coefficients: `eisTrace_eq_zero_iff` says `a_p(y²=x³+1)=0 ↔ p≡2 mod 3`; `CmEcmOrderTwists` gives character-sum/twist formulas only.
8. **Class field files are conditional:** they assume `e : (H ≃ₐ[K] H) ≃* ClassGroup (RingOfIntegers K)`; they do not construct `H` or prove existence. `classNumber` is tied to `RingOfIntegers`; `Algebra/HilbertClassField*` and `NumberTheory/HilbertClassField*` are duplicate paths—check imports.
9. **`Heegner163` is a finite-list theorem** on an explicit `Finset`; not Stark–Heegner/class-number-one classification. It cannot justify Hilbert class field existence.
10. **`SingularModuli` uses arbitrary monic `H`:** `successCount_le`, `rootCount_le_natDegree`, `SqrtBarrier`
    bounds are in terms of `H.natDegree`; no Hilbert class polynomial is constructed. `evalGcd` is an integer
    gcd model, not an elliptic-curve/CM implementation.
11. **Functional-equation catalog is Dirichlet-char-only** (`DirichletCharacter ℂ N`); `FEPrimitivityDeep`
    genuine reciprocity is prime modulus and `χ≠1`. Transporting to Hecke/class-group chars needs new Gauss
    sums/completed `L_K`; `JacobiGaussPhase` covers squarefree odd Jacobi Gauss sums, with `tau_eq_of_gaussSign*`
    conditional on `GaussSignTheorem`.
12. **`LFunctionUniverse`/`SelbergCensus` are finite-invariant models**, explicitly disclaiming injection of the
    analytic Selberg class. `Applications/SelbergCensus` and `LFunctionUniverse/Dirichlet` are duplicate copies.
13. **Solomon zeta proves coefficients/local multiplicativity, not the full Dirichlet series/continuation**; no
    `ζ_{Z^n}(s)=∏ζ(s−j)` theorem, no analytic functional equation; `Shared/` and `NumberTheory/` duplicate.
14. **PGL height zeta is real-variable/positive-moment:** `heightZeta_rank_two`/`heightZeta_rational_general`
    concern real `Z_d(s)=Σ α(λ)^s/|Aut λ|`, `s<d`, `u=q^{s/d}`, finite-field `q`; not complex L-functions or
    Eisenstein series. `Mellin` in that file is prose/naming only.
15. **Pell/CF conventions:** `pell_pm_one_of_d_eq_one` gives `±1`; negative Pell needs separate hypotheses.
    `Algebra/BerggrenPellComplete` is auto-generated finite `native_decide` checks (`n<5`) on the B₂ branch, not
    the full tree. `BerggrenPellClassification` treats `m²−kmn−n²=1`; B2 spine alternates sign, so prove the
    step/sign correspondence before equating it with one conic orbit.
16. **`Asai` framework is pure finite-dimensional inequality theory** over arbitrary `λ : ι → ℕ → ℂ`; no Hilbert
    modular forms/Asai L-functions. Reusable for finite character orthogonality, not analytic second moments.
17. **Persistent name traps:** `Modular` in `Cryptography/BerggrenModular` = modulo; `Hecke` in
    `Bridges/BerggrenHeckeSpectral`/`MaxPlusHeckeAlgebra` = finite averaging/max-plus; `theta` in
    `DiophantineLattice*` = shifted lattice counts; `Perron` = Perron–Frobenius/tropical; `Riemann` in
    `BhattacharyyaRiemannConvergence` = Riemann sums. `Bridges/SpectralReciprocity` has formal
    `HeckeOperator`/`partialEulerProduct` with no analytic theorem; `Witten` hits in BPS/HodgeMirror are unrelated.
18. **`ChebotarevGeodesic` is a logical skeleton**, conditional on `HasErrorExponent` inputs; the `25/36` chain is
    an abstract exponent record, not a proof of the prime-geodesic theorem.
19. **`LowerBoundsSharp` is an elementary injection bound**, not a circle-method asymptotic formula for all
    three-cube representations; do not conflate with our theta/L-series asymptotics.
20. **Auto-generated/lightly checked files:** `Applications/NahmSums`, `Algebra/NeuralCoding/Langlands`,
    `Bridges/HyperbolicCoxeterCommensurability` model, `E8LatticeSurgery`/`MoonshineCodingTheory` contain many
    `def`s/trivial `rfl`/`native_decide` facts; verify imports/build before porting.
