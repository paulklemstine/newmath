# Round 20 — Catalog deep dive: mathematical audit and five theorem/identity candidates

> **Correction (Round 21, `round21/pgl-height-zeta.md`):** the PGL height-zeta poles are
> **not** only on `Re s=d`; the exact rational function has vertical pole lattices
> `s=dk+2πimd/log q` for `k=1,...,d-1`. The other candidate statements remain as noted.


**Date:** 2026-12-30. **Scope:** read-only inspection of `~/lean/Catalog` plus combination with Rounds 13–19; `~/lean` was not modified.
**Scripts:** `experiments/round20_deepdive_checks.py`, `experiments/round20_deepdive_formula.py`; **outputs:**
`experiments/output_round20_deepdive_checks.txt`, `experiments/output_round20_deepdive_formula.txt`. No `sorry`/`admit` in the inspected key
clusters; finite arithmetic files sometimes use `decide`/`native_decide`. Conditional interfaces (Hilbert class field, Asai, Selberg model) are
recorded as hypotheses below.

## 1. What each inspected cluster actually proves

**1.1 `Algebra/ReciprocalZeroHarmonics` (6 files).** `Core.lean`: `harmonicSum` on multisets; `harmonicSum_eq_neg_deriv_div` (**Vieta**: full
nonzero root multiset has `H(s)=−P'(0)/P(0)`); `conj_harmonicSum`, `windowSum_real` (symmetric windows real); `criticalZero_pair_inv`
(`(1/2±it)⁻¹` pair `=1/(1/4+t²)`); `harmonicSum_pairedOrdinates` and `..._pos` (positive real statistic). `Convergence.lean`:
`summable_renormalized_of_rvm`, `tendsto_pairedHarmonic` under RvM lower bound; `tail_bound_of_separated` (`≤1/(a²N)`); `not_summable_unpaired`
(unpaired divergence). Interpretation: conjugation pairing is genuine renormalisation. `Rationality.lean`: `harmonicSum_roots_rat` (full root
multiset of `P∈ℚ[X]`, `P(0)≠0`, has rational reciprocal sum `−P'(0)/P(0)`); `harmonicSum_sqrtTwo_singleton_irrational` (Galois-instability
boundary); `quadratic_pair_chord` (`s/p`); `localFactor_chord` (chord value of Ihara factor `1−λu+qu²` equals eigenvalue `λ`);
`localFactor_chord_rat_iff`. Consequence: full-root chords are always rational. `GraphOperations.lean`: `cartesianAdj_mulVec`,
`chord_cartesian_add` (chord spectra add under Cartesian products), `total_chord_eq_zero` (loopless trace zero; raw total uninformative).
`PrimeChords.lean`: `primeChord n=Σ_{p^k‖n}k/p`; `primeChord_mul` (complete additivity), `primeChord_prime_injective` but
`primeChord_not_injective` (`4↔27` both 1) — negative one-dimensional encoding result. `WindowDichotomy.lean`:
`windowSum_pairedOrdinates_eq_zero_iff` (`H(T)=0` iff critical-line window empty), `..._pos_of_mem` (explicit `1/(1/4+T²)` lower bound). Useful
finite-window detection tools, no new zeros.

**1.2 `Algebra/SublevelZeroEqDivisors` and shared copies.** `sublevel_zero_eq_divisors : sublevel_set N 0 = N.divisors`, `sublevel_monotone`;
shared versions add `sublevel_full`, `sublevel_zero_card_eq_tau`. Purely `N%x=0 ↔ x∣N`; no analytic content.

**1.3 `NumberTheory/Zeta`, `OrientedZeta`, `SpectralZeta`.** `Zeta`: `Mobius.MInt.zetaTilde := 2ζ(s)` (`zetaTilde_eq_tsum`),
`mobiusRH_iff_riemannHypothesis`, `zetaTilde_ne_zeta_sq` (doubling is additive, not a new Euler factor). `OrientedZeta`: `IsKFoldNorm`,
`tsum_kFoldNorm` (`Σ_{Nx≠0}N(x)^{-s}=kζ(s)`), `kFoldRiemannHypothesis_iff` (equivalent to classical RH), `exists_kFoldNorm` (sharp in `k`).
`SpectralZeta`: `sheets_prime` (2 over odd primes, 1 over 2), `spectralZeta_eq` proves `ζ_O(s)=ζ(s)²(1−2^{-s})`, `spectralZeta_eq_tsum`
coefficients `d(n)−d(n/2)`, `spectralZeta_two=π⁴/48`; `periodPoint=(2π/log2)i`, `one_sub_two_cpow_periodPoint` gives a genuine branch zero on `Re
s=0`, `not_orientedRiemannHypothesis`, `orientedRH_strip_iff` (inside the strip oriented RH ⇔ classical RH). Interpretation: **ramification
produces boundary zeros on `Re s=0`**, analogous to our local factors `1+2^{-2s}`, `1+3^{-3s}`; otherwise no new strip zeros.

**1.4 `Algebra/PGLQuotient` (Bruhat–Tits height zeta).** `VertexModel` models dominant coweights by gaps `Vertex d=Fin(d−1)→ℕ`, height
`α(g)=q^{heightExp g/d}`, mass `1/|Aut λ|`. Proved: `HeightThreshold.summable_weight_height_iff` (abscissa `s=d`);
`HeightZetaRankTwo.heightZeta_rank_two` (`Z_2(s)=1/(q(q−1)(q²−1))+q^{s/2}/((q−1)²q(q−q^{s/2}))`); `HeightZetaGeneral.heightZeta_rational_general`
(`∃P,Q` rational in `u=q^{s/d}` on `s<d`); `heightZeta_unbounded_general` (genuine pole at `s=d`); `twZMass_succ` (height-weighted row peeling);
`CuspTail.cuspTail_asymptotic` (two-sided `cT^{-d}≤mass{α>T}≤CT^{-d}`); `VertexVolumeGeneral.vertexVolume_general_rank` (vertex mass
`d/(P(d)P(d−1))`, `P(n)=∏_{k=1}^n(q^k−1)`); `OpenStratum.openStratum_mass`; `VolumeAlgebra` (`NumV/DenV` recursion). Missing: explicit residue at
`s=d`, exact tail constant, recognition that rationality in `q^{s/d}` causes vertical lattices of poles and log-periodic tails.

**1.5 `Novelty/FunctionalEquationPrimitivity*.lean`.** `FEPrimitivity`: `isPrimitive_inv`; `completedLFunction_central`; `rootNumber_reciprocity`
in identity form `W(χ)W(χ⁻¹)Λ(χ,s)=Λ(χ,s)`; `completedLFunction_self_dual`, `rootNumber_sq_self_dual`; Gauss-sum primitivity enforcement
(`isPrimitive_addChar_of_gaussSum_ne_zero`, `not_isPrimitive_of_gaussSum_ne_zero`, `conductor_le_of_gaussSum_ne_zero`).
`FunctionalEquationPrimitivityDeep` (prime modulus): `gaussSum_mul_gaussSum_inv_stdAddChar`, genuine `rootNumber_mul_rootNumber_inv :
W(χ)W(χ⁻¹)=1`, `rootNumber_inv_eq_inv`, `rootNumber_sq_self_dual`, `completedLFunction_inv_eq`. Scope: Dirichlet characters, prime modulus; no
nonvanishing upgrade of identity form, no global automorphic theory.

**1.6 `Applications/SelbergCensus`, `Applications/LFunctionUniverse`.** `SelbergCensus`: finite characters per modulus, countability/infinitude
of Dirichlet characters. `LFunctionUniverse`: finite-invariant `SelbergDatum` model, `instCountableSelbergDatum`, `exists_equiv_nat`, finite
census slices; `AnalyticCensus.lseries_inj` (analytic rigidity of convergent Dirichlet series), `zeta_rigidity`, countability. No Selberg
axioms/strong multiplicity one proved; formal/countable infrastructure only.

**1.7 Berggren clusters.** `Computation/BerggrenZeta*`: `BerggrenZetaSeeds` (`seed_complete`, `nodeEquiv`, Barning–Hall completeness,
`berggren_step_eq_barning`); `BerggrenZetaSilver` (`chyp_le_silver`, spine recurrence/closed form); `BerggrenZetaAbscissa` (`summable_zterm_iff :
Summable(zterm s)↔1<s`, `zetaAbscissa_eq_one`, refutation of silver abscissa); `BerggrenZetaCounting` (`N_theta : H/50≤N(H)≤2H` for `H≥512`,
`N_le`); `Tauberian` (`abscissa_ge_one_of_counting`); `Legs` both legs abscissa 1. `Novelty/BerggrenTree*`: same abscissa; `N(H)≥cH^{σ₀}`,
`N(H)=O(H)`; silver Ihara `Z_ε(s)=(1−3ε^{-2s})^{-1}` with all poles on `Re s=σ₀=log3/(2logε)` and spacing `π/logε` (`BerggrenTreeCriticalLine`),
simple uniform residue `1/(2logε)` and periodicity (`SilverResidues`); `PrimeHypotenuse.prime_hyp_iff : prime hyp ↔ p≡1 mod4`.
`Computation/BerggrenGeodesicCensus`, `LinePencil`, `RationalLines`: radial line classification `m²−kmn−n²=1`, rational conics, infinite seeds,
exact density/count and `λ_k^{4j}` hypotenuse growth. `Algebra/BerggrenPellComplete` small Pell data; `BerggrenPriceInterlock` Berggren–Price
interlock; no analytic L-value theorem.

**1.8 Class fields, ideles, Langlands, Eisenstein pole.** `HilbertClassFieldLanglands` conditional on `e : Gal(H/K)≃*Cl(𝒪_K)`:
`galoisGroup_commutative`, `classToGalois`/`galoisToClass`, `unramifiedGL1Correspondence`, PID equivalence. `HilbertClassFieldIntermediate`:
`intermediate_isGalois`, `intermediate_degree_factorization`, `intermediate_finrank_dvd_classNumber`. `HilbertClassFieldDescent`:
`galoisEquivQuotient : Gal(L/K)≃*Cl/(artinImage L)`, `finrank_eq_index`, `character_descent`. `ClassFieldTransfer`: transfer power map and
capitulation at top. `IdealClassGroupBridge`: class group trivial iff PID. Conditional/abstract; no construction of `H`, no Artin L-functions.
`Applications/Langlands/IdeleClassGroup`: `IdeleGroup`, `IdeleClassGroup`, `heckeCharEquiv` (Hecke chars = principal-trivial idèle-class chars);
formal GL(1) infrastructure. `Applications/Langlands/EisensteinPole`: `eisenstein_arithmetic_factor_residue` (`(s−1)ζ(2s−1)→1/2`),
`..._blows_up`; classical residue, no new pole. `NumberTheory/Langlands*`: local Satake/Euler identities (`symEuler_two_eq`/Gelbart–Jacquet,
symmetric powers, tensor transfer, `prod_grid_eq`/general Clebsch–Gordan); exact but classical/local.

**1.9 Other clusters.** `Novelty/Asai*`: generic finite-dimensional large sieve (`LargeSieve`, `QuasiOrthogonal`, Gram/Schur, overlap
multiplicity `C·r·J·B`, periodic optimal `D⌈N/q⌉`) and `schur_row_gap_unbounded` (Schur constant can exceed optimal large-sieve constant by
`≍√N`); arithmetic only enters via assumed eigenvalues/AFEs. `Novelty/ChebotarevDFT/Uncertainty/CauchyDavenport`: Chebotarev–Frenkel determinant,
Tao uncertainty, sparse recovery, Cauchy–Davenport; finite additive combinatorics. `JacobiGaussPhaseCollapse`: `tau_sq_squarefree`,
`norm_tau_squarefree`, `tau_eq_or_neg_squarefree`, `arg_tau_eq_of_mod_four`; phase depends only on `N mod4` up to a global sign (negative
factor-info theorem). `SiegelWeilE8ThetaContrarian` (duplicated in `PosetTheory`): `rE8 n=240σ3(n)`, `sigma3_mod_six`,
`sigma3_eq_lower_bound_iff_prime` (`σ3(n)=n³+1↔n prime` for `n≥2`), `rE8_not_multiplicative`, `hecke_recurrence_composite_fails`; open `E4²=E8`.
`ChebotarevGeodesic*`: abstract exponent/transfer/converse/density skeleton. `QuadraticFormsNumberFields`, `DiophantineLatticeSpectral`:
elementary isometry/scalar extension and theta bounds; no arithmetic L-values.

## 2. Top five theorem/identity candidates

### Candidate 1 — Tree zero-collapse and scaled-pole theorem for the Berggren hypotenuse zeta
**Catalog:** `BerggrenZeta.zetaAbscissa_eq_one` (`summable_zterm_iff`), `N_theta` (`H/50≤N(H)≤2H`), `prime_hyp_iff`, legs abscissa 1; silver
model `BerggrenTreeCriticalLine`. **Rounds 12–19:** closed form `Z(s)=Σ_seeds(m²+n²)^{-s}=½(ζ(s)L(s,χ4)/((1+2^{-s})ζ(2s))−1)`
(`results/berggren-zeta-closed-form.md`), rational-scale pole/residue principle, zero-sum and mean-square barriers. **Statements:** (i)
meromorphic continuation, simple pole at `s=1` with residue `1/(2π)`, hence `N(H)~H/(2π)` proving Catalog/corpus Conjecture 9.1; (ii)
**zero-collapse:** for every zero `ρ` of `ζ` or `L(s,χ4)` with `2ρ` not a pole/zero of `ζ(2s)` (automatic for nontrivial zeros under RH/GRH),
`Z(ρ)=−1/2`, i.e. `2Z(ρ)+1=0`, and `ord_ρ(Z+½)=ord_ρ ζ+ord_ρ L(·,χ4)`; (iii) under RH plus polynomial vertical growth, for `w∈C_c^∞(0,∞)`,
`Σ_seeds w(c/X) = (1/(2π))\tilde w(1)X + Σ_ρ [ζ(ρ/2)L(ρ/2,χ4)/(4(1+2^{-ρ/2})ζ'(ρ))]\tilde w(ρ/2)X^{ρ/2} + O_{w,ε}(X^{1/4+ε})`. Thus scaled zeros
lie on `Re s=1/4`; the smoothed error is `O(H^{1/4+ε})`, improving the corpus's `O(H^{1/2+ε})` conjecture. **Why Catalog helps:** supplies tree
bijection, abscissa, counting order and prime support; shows silver depth model is the wrong object. **Known/new:** Euler product/closed form is
classical (primitive odd Gaussian integers); tree reading and exact `−1/2` collapse are likely new. **Verify:**
`output_round20_deepdive_checks.txt` checks `Z(ρ_j)+½≈10^{-40}` at six ζ zeros and at beta zeros `6.0209489i`, `10.2437703i`. Formalize closed
form/Euler product first via results §6 targets.

### Candidate 2 — Exact residue, periodic poles and log-periodic cusp tail of the rank-`d` PGL height zeta
**Catalog:** `PGLQuotient.HeightZetaGeneral.heightZeta_rational_general`, `twZMass_succ`, `HeightZetaRankTwo.heightZeta_rank_two`,
`CuspTail.cuspTail_asymptotic`, `VertexVolumeGeneral.vertexVolume_general_rank`. **Our input:** rational-scale pole/residue bookkeeping, inverse
Mellin/Perron, periodic Fourier methods. **New theorem:** for `d≥2`, `P_n(q)=∏_{k=1}^n(q^k−1)`, `P_0=1`, `Res_{s=d}Z_d(s) = −d / [ log q ·
q^{d−1}(q−1) P_{d−2}(q)P_{d−1}(q) ]`. Consequently `Z_d(s+2π i d/logq)=Z_d(s)`, all rightmost poles are `s=d+2π i k d/logq`, and the cusp tail
`M_d(T)=Σ_{α>T}1/|Autλ|` is **log-periodic** with period `logq/d` (not asymptotically constant); its log-average is `−Res_{s=d}Z_d(s)/d =
1/[q^{d−1}(q−1)P_{d−2}(q)P_{d−1}(q)log q]`. Rank 2 exact (`X>1`): `M_2(X)=X^{-2}q^{\{2log_qX\}−1}/(q−1)^3`, `{·}` fractional part. **Why Catalog
helps:** rationality in `q^{s/d}` reduces analytic continuation/poles to a finite rational function; row peeling computes the residue without
nonconstructive `P,Q`; `CuspTail` gives only order and misses the periodic constant. **Known/new:** vertex volume is classical building theory;
residue formula and log-periodic tail are new relative to Catalog. **Verify:** `output_round20_deepdive_formula.txt` matches recursion for
`d=2..6`; `output_round20_deepdive_checks.txt` checks rank-2 formula/average directly.

### Candidate 3 — Hilbert class field Dedekind-zeta factorization from ideal-pair inverse (plus chord/Vieta dictionary)
**Catalog:** `HilbertClassFieldLanglands.unramifiedGL1Correspondence`, `HilbertClassFieldDescent.galoisEquivQuotient`/`character_descent`,
`ClassFieldTransfer`, `IdealClassGroupBridge`; `ReciprocalZeroHarmonics.Rationality.harmonicSum_roots_rat`, `localFactor_chord`. **Rounds
17–19:** ideal-pair theorem `L_K(s,χ)=\widehat Q(χ;s/4)/\widehat P(χ;s/4)`, `\widehat Q(χ;s)=h^{-1}Σ_ψ L_K(3s,ψ)L_K(s,χψ^{-1})`, 12-field
residuals, Artin blueprint. **New identity:** for Hilbert class field `H` of `K`, `Cl=Cl(𝒪_K)`, `ζ_H(4s)=∏_{χ∈Ĉl}L_K(4s,χ)=∏_χ \widehat
Q(χ;s)/\widehat P(χ;s)`. For intermediate `K≤L≤H` with subgroup `S_L≤Cl`, `ζ_L(4s)=∏_{χ trivial on S_L}\widehat Q(χ;s)/\widehat P(χ;s)`.
Function-field analogue: product of recovered `L_A(x^4,χ)` (with trivial `(1−x^4)` bookkeeping). **Chord corollary:** for a recovered finite
character L-polynomial `L_χ(x)=∏(1−β_jx)` with `L_χ(0)=1`, Vieta gives `Σβ_j^{-1}=−L_χ'(0)/L_χ(0)=−b_1(χ)`, the character DFT of class-indexed
degree-1 affine counts `A_1(k)`; quadratic case is `localFactor_chord`. **Why Catalog helps:** tells which character products are intermediate
zetas and how Artin images quotient `Cl`; Vieta turns coefficients into rational chord invariants. **Known/new:** Artin factorization classical;
substitution of exact ideal-pair ratio is a new explicit identity; chord dictionary elementary. **Verify:** `D=−20` genus completed reflection
ratio `1` to 30 digits (`output_round20_deepdive_formula.txt`); algebraic checks in Round 17/19. Caveat: `H`/Artin isomorphism is a Catalog
hypothesis (class field theory supplies it); identity first in common half-plane.

### Candidate 4 — Reflection law and root-number sign collapse for class-group ideal-pair quotients
**Catalog:** `FEPrimitivityDeep.rootNumber_mul_rootNumber_inv`, `rootNumber_sq_self_dual`, `completedLFunction_inv_eq`;
`FEPrimitivity.rootNumber_reciprocity`; `JacobiGaussPhaseCollapse.tau_sq_squarefree`, `tau_eq_or_neg_squarefree`, `arg_tau_eq_of_mod_four`.
**Rounds 17–19:** `F_χ(s):=\widehat Q(χ;s)/\widehat P(χ;s)=L_K(4s,χ)`, class characters on imaginary quadratic fields. **New equation:** for
imaginary quadratic `K`, `χ∈Ĉl(K)`, with completed `Λ(w,χ)=A_K(w,χ)L_K(w,χ)` and standard `A_K(w,χ)=(√|D_K|/(2π))^wΓ(w)·(conductor/gamma
factors)`, let `Λ(w,χ)=W(χ)Λ(1−w,\barχ)`. Then `F_{\barχ}(1/4−s)=W(χ)[A_K(4s,χ)/A_K(1−4s,\barχ)]F_χ(s)`, with `W(χ)W(\barχ)=1`, and `W(χ)^2=1`
for quadratic/genus `χ`. For quadratic squarefree conductors, Catalog phase collapse forces `W(χ)=±1` up to the single Gauss-sign bit from `N
mod4`; with Gauss sign known, reflection has sign `±1`. **Why Catalog helps:** root-number reciprocity/self-dual squaring and Gauss phase
collapse rule out extra factor-dependence; ideal-pair theorem rewrites reflection as a `Q/P` relation. **Known/new:** Hecke functional
equations/root numbers classical; explicit `\widehat Q/\widehat P` reflection formulation and quadratic sign-collapse likely new packaging.
**Verify:** `D=−20` (genus `χ=χ_{-4}χ_5`) completed ratio `1+O(10^{-31})` at three points (`output_round20_deepdive_formula.txt`); more in
Round-19 PARI data. Obstruction: `A_K`/Hecke FE not in Catalog; composite Gauss-sign theorem not formalized; order>2 characters have non-real
`W`.

### Candidate 5 — Primitive `E8` counts repair multiplicativity and characterize primes
**Catalog:** `SiegelWeilE8ThetaContrarian.rE8` (`rE8(n)=240σ3(n)`), `sigma3_eq_lower_bound_iff_prime`, `rE8_not_multiplicative`,
`hecke_recurrence_composite_fails`. **Round 15:** `r_prim(n)=Σ_{d²|n}μ(d)r_E8(n/d²)=240 n³∏_{p|n}(1+p^{-3})` for `n≥1`,
`Z_{E8}^{prim}(s)=240ζ(s)ζ(s−3)/ζ(2s)`. **New theorem:** for all `n≥2`, `r_prim(n)≥240(n³+1)`, with equality iff `n` is prime; equivalently
`r_prim(n)=240(n³+1) ⇔ n.Prime`. Moreover `n↦r_prim(n)/240` is multiplicative and `r_prim(mn)=r_prim(m)r_prim(n)/240` for coprime `m,n≥1`,
repairing Catalog nonmultiplicativity with the universal `240` factor. **Why Catalog helps:** isolates the `σ3` lower bound/prime criterion and
normalization defect; primitive Möbius inversion turns the `240` defect into the exact multiplicativity correction. **Known/new:** theta/Möbius
classical; primitive prime criterion a modest likely-new corollary. **Verify:** `output_round20_deepdive_checks.txt` formula matches direct sums
for `n<200`; prime criterion 0 mismatches for `2≤n<200`.

## 3. Potential counterexamples and obstructions

- **C1:** at trivial zeros `s=−2m`, `ζ(s)` and `ζ(2s)` both vanish; `Z=−½` needs nontrivial zeros or `2ρ` avoiding zeros of `ζ`; if `2ρ` hits a
  zero/pole, cancellations occur. Unweighted `O(H^{1/4+ε})` is blocked by vertical growth: on `Re s=1/4+ε`, RH gives `|ζ(s)L(s,χ4)|≪t^{1/2+ε}`,
  `1/ζ(2s)≪t^ε`, yielding only `O(H^{1/2+ε})` by naive Perron; smoothed `H^{1/4+ε}` survives (mirrors Round-19 local-shell barrier).
- **C2:** tail is log-periodic, so no literal `T^d M_d(T)→C` exists; only log-average equals the residue constant. Direct rank-2 sums show
  `X²M_2(X)` oscillates around the mean. Additional numerator/denominator roots could give other vertical pole lines; rightmost pole is simple at
  `w=q`. Formula is rational in real `q`; prime-power `q` is the building case.
- **C3:** product identities are formal/meromorphic; `\widehat P(χ;s)` can vanish where `L_K` is finite, and zeros of `L_A(x,χ)` cancel poles.
  Genus-1 untwisted inverse is blind to `C4` vs `C2×C2` (Round 17); chord values can vanish: C3 genus-2 output `L_A(x,χ)=1+0x+2x²−3x³` has Vieta
  chord `0` for nontrivial `χ`. Need higher Newton sums.
- **C4:** `FEPrimitivity` reciprocity is only identity-form without nonvanishing; `FEPrimitivityDeep` is prime modulus; composite squarefree
  Jacobi phase leaves a global Gauss sign; order>2 class characters have non-real root numbers (reciprocity `W(χ)W(\barχ)=1` only).
- **C5:** at `n=1`, `r_prim(1)=240≠240(1+1)`; equivalence requires `n≥2`. Catalog nonmultiplicativity is for `rE8` itself, repaired after
  primitive normalization. No counterexample `n<200`.

## 4. Dead-end map for our programme

- **`Applications/SelbergCensus`, `Applications/LFunctionUniverse`, `Novelty/LFunctions/SelbergClassCensus`:** finite-data countability/rigidity
  only; no continuation, Euler products, L-values or zeros; formal encoding only.
- **`Algebra/SublevelZeroEqDivisors` and shared copies:** elementary `N%x=0↔x∣N`; dead end.
- **`NumberTheory/Zeta`, `OrientedZeta`, `SpectralZeta`:** `2ζ`, `kζ`, `ζ²(1−2^{-s})`; covers cannot move zeros inside strip; only useful lesson
  is boundary ramification zeros on `Re s=0`, already in our local factors; otherwise dead end for new zeros/estimates.
- **Most of `ReciprocalZeroHarmonics`:** `GraphOperations` total chord always zero and Cartesian additivity; `PrimeChords` additive
  noninjectivity (`4↔27`) negative. Core/Rationality/Window/Vieta reusable; graph/prime-value parts dead ends for Pythagorean/class-group zetas.
- **`Novelty/ChebotarevDFT`, `ChebotarevUncertainty`, `ChebotarevCauchyDavenport`:** exact finite Fourier uncertainty/Cauchy–Davenport over
  `Z/p`; no bridge to weighted collision counts `Δ(p,q)` or L-values; dead end for mean-square/zeros.
- **`Novelty/JacobiGaussPhaseCollapse`:** phase reveals only `N mod4`, not factors; dead end for factoring/class-group reconstruction; useful
  only as root-number sign input.
- **`Novelty/Asai*`:** generic finite large-sieve/overlap inequalities; no arithmetic values/zeros; `AsaiSchurGap` proves absolute Schur/Gram
  methods can miss optimal constants by `√N`; negative calibration for our `T^{1+ε}` local-shell target.
- **`Applications/Langlands/EisensteinPole`, `IdeleClassGroup`:** residue `1/2` classical; idèle-class construction formal; no new Maass/newform
  zeros; dead ends analytically.
- **`Bridges/Berggren*` heuristic/Hecke/quantum files:** many finite toy reconstructions depending on assumed separation/finite quotients
  (`BerggrenHeckeSpectral`, `BerggrenFourierDuality`); `BerggrenLanglandsBridge` matrix identities; `BerggrenTransferSpectrum` nilpotent modulo
  constants; no arithmetic zeta theorem.
- **`HilbertClassField*`, `ClassFieldTransfer`, `IdealClassGroupBridge`:** conditional abstract class-field interface; no existence/analytic
  content; live only with our ideal-pair theorem (Candidates 3/4).
- **`LanglandsSymmetricPower/TensorTransfer/GeneralClebschGordan`:** exact classical local Satake identities; no global
  L-functions/moments/zeros; dead end for global theorems.
- **`E8Contrarian` beyond Candidate 5:** lower bounds/mod-6 congruence trivial; `E4²=E8` classical despite Catalog open flag; no new automorphic
  input.

## 5. Three concrete follow-up experiments/projects

1. **PGL height-zeta residue and exact periodic-tail theorem (high promise).** Prove the general-`d` residue formula and inverse-Mellin
log-periodic tail from Catalog `twZMass_succ`; test `cuspTail` against residue/Fourier series for `d=2,3`, `q=2,3,5`. Write
`~/newmath/round21/pgl-height.md`, add a section to `paper/rational-scale-principle-paper.md` (§2.4 or new §3.6), and formalize a
finite/algebraic residue module under `~/newmath/lean/rational-scale/` (not `~/lean`).

2. **Hypotenuse/Berggren scaled-zero theorem, direct
non-cancellation and unweighted barrier.** Evaluate residues/values at `ρ/2` for the 60-zero cache, verify `Z(ρ)=−½` and the smoothed theorem
against exact seed counts, and test whether a mean-square/`(L*)` input can sharpen unweighted `H^{1/2+ε}`. Write
`~/newmath/round21/berggren-hyp-scaled.md`, update `results/berggren-zeta-closed-form.md` and the rational-scale paper; formalize the
Euler-product/closed-form core from results §6.

3. **Hilbert class field, root numbers and chord tests across the 12-field database.** With
cypari2/PARI and Round-19 scripts, verify `ζ_H(4s)=∏_χ \widehat Q(χ;s)/\widehat P(χ;s)` and `F_{\barχ}(1/4−s)` reflection for all quadratic genus
characters, compute root numbers/signs including composite-squarefree cases, and test chord/Newton sums of recovered function-field
L-polynomials. Write `~/newmath/round21/classfield-zeta.md`, extend `paper/classgroup-inverse-paper.md §6` and `lean/round19-blueprint.md`'s
`ArtinTransport`; append the `E8` primitive prime-indicator check (`n<10^4`).
