# Round 33 Master Context & Execution Directive — paulklemstine/newmath

Mission: strict scientific method: falsifiable hypotheses, controlled numerical experiments with explicit null controls, brutal errata auditing (ERRATA.md), zero-sorry Lean 4 formalizations verified under standard axioms only across `lean/berggren-zeta/` and `lean/prove2me-bridge/`.

**Scope (STRICT):** pure mathematics, Lean 4 formal verification, continuous-variable quantum information, mathematical/condensed-matter wave physics. NO LLM/vector compression or physical/3D-printable acoustic fabrication.

## PART I: CUMULATIVE VERIFIED BASELINE (ROUNDS 1–32)
Inspect existing Round 29–32 scripts, JSON atlases, reports in experiments/, round31/, round32/, lean/berggren-zeta/, lean/prove2me-bridge/ before new code.

1. **2D Pythagorean tree/Gaussian lattice/Rational Scale Principle:**
   - M_A=[[2,-1],[1,0]]=I+N_A, M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]=I+N_C; det M_A=det M_C=+1, det M_B=-1, N_A²=N_C²=0.
   - Z_{Z[i]}(s)=4ζ(s)L(s,χ_{-4}), Res_{s=1}=π.
   - Z_T(s)= [1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)−1−2^{-s}); directive prints Z_T(2)=6G/π²−1/2≈0.05684015 (actual 0.056840309066...).
   - Perron leakage M(t;X)=Re(π X^{1/2+it}/(1/2+it))=O(X^{1/2}/(1+|t|)).
   - Rational Scale Principle: H→H^α maps Z_{H^α}(s)=Z_H(αs), s0→s0/α.

2. **Pole-cancellation hierarchy:**
   - `Prove2meBridge/NonAbelianTraceCancellation.lean` (R32): arbitrary finite group G, representation ρ:G→GL_n(C) with no nonzero invariant vector: P=Σρ(g)=0 and Σ tr(ρ(g))R=0; 2D irrep S3.
   - `FiniteAbelianPoleCancellation.lean` (R31): arbitrary finite abelian G; `GenericPoleCancellation.lean` (R30): cyclic.
   - Concrete discriminants D=5 (TwinForestD5), D=23 (CubicForestD23), D=31, D=47 (DihedralForestD47), D=71 (DihedralForestD71). Audit known caveats: D=5 class-labelled diff has local/ζ(2s) factors not entire; TwinForestD5 finite Z/2 only.

3. **Thin-group parabolic vs convex-cocompact dynamics:**
   - IFS g_C=x/(1+2x) ([0,1/3]), g_B=1/(2+x) ([1/3,1/2]), g_A=1/(2−x) ([1/2,1]). Directive says certified two-sided Lean bracket δ_AC≈0.703<1. [Audit: true δ_AC=0.8289509287±2e-9; Lean `ParabolicSubmonoid.lean` proves only Summable height^{-(19/20)} (upper bound ≤19/20), no lower bound/bracket.]
   - InducedJumpMap.lean: M_A^k=I+kN_A, M_C^k=I+kN_C, p-periodicity, derivative bounds 9/25 and 1/4.
   - Round32 phase Weyl atlas: W_AC, W_AB, W_no-run (forbidding A^3,C^3, 4-state SFT lim sup). True δ: AC=0.828950928653832, AB=0.719498024836644, no-run=0.398073004662983. H1A/H1B falsified: no-run β≈0.826 not δ; BGS gaps shrink. Round31 Weyl fits range-dependent; not established.
   - Selberg lengths: even-B det+1 2 arccosh(|tr|/2); odd-B det−1 2 arcsinh(|tr|/2) (require |tr|>2 for det+1).

4. **Higher-dimensional lattices, genus2 Siegel, GKP:**
   - QuaternionX011.lean → f11=η²η11²; QuaternionX014.lean → Θ(Q14_0)−Θ(Q14_1)=6 f14; level15 Python Θ(Q15_0)−Θ(Q15_1)=4 f15.
   - E8: Z_E8(s)=240ζ(s)ζ(s−3); (1/720)(Z_{E8^3}−Z_Λ24)=L(s,Δ); E8 harmonic tower: C8(t)=11520t^8−16128t^6+6720t^4−840t²+15; P8 root value 103680 (theta shell coefficient 24,883,200); Python S12,S16,S18,S22,S24 over Q(√144169), S28 over Q(√18209).
   - SymplecticHermiteLadder.lean: γ(Z²)=1<γ(A2)=2/√3<γ(D4)=√2<γ(E8)=2<γ(Λ24)=4.
   - Round32 soft-syndrome GKP+Steane: E8 low-loss gain but threshold shifts all negative; weight8 genus2 theta difference identically zero (S8=0); weight10 Θ_{E8²,P}=-80640χ10; weight12 15Θ_D24+−23Θ_E8³+8Θ_Λ24=529920χ12. Note baseline audit found χ12 Hecke T2=2784,T3=107352 in Round32 computation (reconcile with directive Track4 claim).
   - GKP Hermite invariants are ordinary Hermite invariants not "symplectic"; ordering does not determine error ordering.
   - Leech shell n=2 196560, n=3 16773120 (99.976% of 2^24, spherical 11-design).

5. **High-k 2D open-cavity scattering (Round32):**
   - Spectral BEM/DtN S-matrix solver, kL∈[50,300], unitarity max norm 2.396e-14 (<1e-10); pole stability only ~7.7e-5; H4A falsified (γ_min 0.00485–0.04886 3-ap, 0.00366–0.03036 single; no PR-gap convergence). 3-aperture widths 1/20,1/6,1/15 total17/60 vs matched single17/60.

6. **Lean inventory (31 modules):**
   - `lean/berggren-zeta/BerggrenZeta/` (20): Defs, Summability, FiniteProduct, EulerProduct, ClosedForm, OrientedArea, TreeZeta, BoundaryCorrection, PerronKernel, TwinForestD5, CubicForestD23, ParabolicSubmonoid, DihedralForestD47, DihedralForestD71, E8HarmonicDelta, InducedJumpMap, E8HarmonicTower, QuaternionX011, QuaternionX014, SymplecticHermiteLadder.
   - `lean/prove2me-bridge/Prove2meBridge/` (11): Basic, BinaryQuadraticForm, BinaryQuadraticFormCard_automorphs, BinaryQuadraticFormExistsUnique_reduced_and_finite, FractionalTorusHeatTrace, FractionalTorusHeatTraceShortest, RationalLargeSieve, GenericPoleCancellation, FiniteAbelianPoleCancellation, NonAbelianTraceCancellation, NewmathLinks.

## PART II: ROUND 33 EXECUTION TRACKS

### Track 1 (Priority 1 — Quantum Info & 8D Harmonics): Regularized Finite-Energy Quantum MacWilliams LP Bounds for E8 & Λ24 GKP Codes
Deliverables: `experiments/pythagorean_zeta_round33_macwilliams_gkp.py`, `experiments/output_round33_macwilliams_gkp.txt`.
Frontier: CV Quantum MacWilliams Identities (arXiv:2502.09514) proved ideal infinite-energy GKP optimality for E8 and Λ24 but left finite-energy bounds open.
- **H1A:** Expand damped finite-energy displacement kernel K_{Δ,σ}(r)=e^{−Δ_env² r²} e^{−r²/(2σ²)} in 8D radial-Gegenbauer/Laguerre basis (aligned with E8HarmonicTower.lean); produce convex LP (scipy.optimize.linprog/SDP) yielding rigorous finite-energy upper bound F_LP(Δ_env,σ) on logical fidelity for any 4-mode bosonic code of squeezing Δ_env.
- **H1B:** Compare empirical finite-energy E8-GKP fidelity (Rounds31–32) against F_LP across Δ_env∈{0.15,0.20,0.25,0.30} and σ∈[0.15,0.35]; measure optimality gap ε_gap=F_LP−F_E8; test whether E8 approaches bound tightly at low noise.
- **Falsification:** LP dual feasibility and primal-dual gap <1e-8; F_LP(Δ,σ) ≥ F_E8(Δ,σ) at every grid point (any violation flags normalization/symplectic-Fourier-transform bug).

### Track 2 (Priority 2 — Dual-Package Lean 4): QuaternionX015.lean, QuaternionNormBounds.lean, & SiegelGramInvariance.lean
Deliverables: `lean/berggren-zeta/BerggrenZeta/QuaternionX015.lean`, `BerggrenZeta/QuaternionNormBounds.lean`, `lean/prove2me-bridge/Prove2meBridge/SiegelGramInvariance.lean`. Update BerggrenZeta.lean, NewmathLinks.lean, both check_axioms.lean.
- **QuaternionX015.lean:** positive-definite 4D level-15 Eichler-order norm forms matching `pythagorean_zeta_round31_gkp_lossy.py`; shell counts n=1,2,3,4; normalized difference (1,−1,−1,−1) matching f15=η1η3η5η15∈S2(Γ0(15)); exact Eisenstein cancellation.
- **QuaternionNormBounds.lean:** building on SymplecticHermiteLadder/QuaternionX011/X014: explicit 4D integer norm-reduction inequalities, Cauchy–Schwarz inner-product bounds, overflow-safe reduced-basis bounds for positive-definite quaternary forms; relevance to post-quantum SQIsign quaternion arithmetic.
- **SiegelGramInvariance.lean:** define 2×2 Gram T(v1,v2)=[[v1·v1,v1·v2],[v1·v2,v2·v2]]; prove PSD (det≥0 via Cauchy–Schwarz), GL2(Z) unimodular invariance det(U^T T U)=det T, and even-lattice Gram matrices have even diagonal entries.
- Zero sorrys, standard axioms only.

### Track 3 (Priority 3 — Thin-Group Dynamics & Emergent Quantum Chaos): Affine SL2(Z)⋉Z² Super-Approximation & Faure Band Separation
Deliverables: `experiments/pythagorean_zeta_round33_affine_faure.py`, `experiments/output_round33_affine_faure.txt`, `experiments/round33_affine_faure.json`.
Context: Tang & Zhang (May 2026) affine super-approximation on SL2(Z)⋉Z²; Faure (ICM 2026) emergent unitary quantum bands from Pollicott–Ruelle spectral gaps.
- **H3A:** Lift {M_A,M_B,M_C} on W_no-run into SL2(Z)⋉Z² by non-degenerate integer translations t_A,t_B,t_C∈Z² (verify no common fixed point mod p). For nonzero ξ∈F_p²\{0}, p∈{5,7,11,13}, compute leading resonance σ1^aff(p,ξ) of affine-twisted transfer operator \tilde L_{s,ξ} weighted by e^{2πi(ξ·t_w)/p}; test affine gap Δ_p^aff=δ(W_no-run)−max_{ξ≠0}σ1^aff(p,ξ) stays strictly positive and bounded away from 0 as p grows.
- **H3B:** Analyze horizontal distribution Re(s) of stabilized complex resonances in `round32_phase_weyl.json` for W_no-run vs W_AC across Im(s)∈[0,100]; test whether W_no-run has cleaner vertical resonance band gap (Faure criterion) than W_AC.
- **Falsification:** cross-validate every affine resonance across Chebyshev N∈{24,32,40} (|Δs32→40|<1e-6); null control with coboundary translations t_g=(M_g−I)v0 MUST produce zero affine gap Δ_p^aff=0.

### Track 4 (Priority 4 — Rank-2 Langlands & Holographic Gravity): Genus-2 Extension of Jian Zhou's 2026 Narain CFT / Sphere-Packing Equivalence
Deliverables: `experiments/pythagorean_zeta_round33_genus2_narain.py`, `experiments/output_round33_genus2_narain.txt`.
- **H4A:** Compute genus-2 Fourier coefficients r_L^{(2)}(T) for small positive-definite T=[[a,b/2],[b/2,c]] across multiple 24D Niemeier lattices (E8^⊕3, D24+, D12^⊕2, Λ24); verify every pairwise difference of genus1-isospectral lattices is a scalar multiple of χ12; check exact Saito–Kurokawa Siegel Hecke eigenvalue relation λ_{χ12}(T(p))=τ(p)+p^{11}+p^{10} for p=2 (τ(2)=−24), p=3 (τ(3)=252). (Audit: Round32 found χ12 T2=2784,T3=107352; reconcile formula.)
- **H4B:** Verify Leech uniquely achieves maximal genus-2 minimal Gram determinant min_{T>0,r^(2)(T)>0} det(2T) among tested 24D Niemeier lattices (no root vectors → a,c≥2), formulating quantitative Genus-2 Narain Bootstrap bound.

### Track 5 (Priority 5 — Condensed-Matter / Cavity QED): Vacuum-Driven Multifractal Phase Switch in High-k 3-Aperture Berggren Cavity
Deliverables: `experiments/round33_cavity_qed_berggren.py`, `experiments/output_round33_cavity_qed_berggren.txt`.
- **H5A:** Build 1D tight-binding/Aubry–André electronic Hamiltonian (L_e=64,128) coupled via g_LM to top M=8 longest-lived EM modes (complex k_m=ω_m−iγ_m/2) from `round32_semiclassical_poles.json` for (i) 3-aperture Berggren cavity (1/20,1/6,1/15) vs (ii) matched-width single-aperture control (17/60). Compute IPR and generalized fractal dimension D2 across g_LM∈[0,1.5]; test whether Berggren Ruelle-gap mode spectrum shifts delocalized-to-multifractal crossover vs control.
- **Falsification:** include randomized/uniform cavity decay rates γ_m (same mean γ̄) null control. If 3-aperture produces <5% shift in IPR/D2 relative to both 17/60 control and randomized control, report negative honestly in ERRATA.md.

## PART III: MANDATORY AUDIT & REPOSITORY HYGIENE
1. Create/run `experiments/round33_audit.py` → `experiments/output_round33_audit.txt` independently verifying:
   - LP primal-dual gap <1e-8 and F_LP≥F_E8 at every point (Track1);
   - exact zero-gap coboundary null control (Δ_p^aff=0) and N=32→40 stability (Track3);
   - exact Saito–Kurokawa Hecke eigenvalues λ_{χ12}(T(2)), λ_{χ12}(T(3)) (Track4);
   - exact Hermiticity / trace-preserving Lindblad sanity checks and randomized-decay null control (Track5).
2. Dual Lean 4 build & axiom audit in both `lean/berggren-zeta/` (22 modules) and `lean/prove2me-bridge/` (12 modules; 34 total): 0 sorrys, 0 errors, standard axioms only (propext, Classical.choice, Quot.sound).
3. Brutal errata logging in `ERRATA.md`: every falsified hypothesis, optimality gap, affine coboundary edge case, Cavity QED null result.
4. Write `round33/SUMMARY.md` and update `README.md` with concise Round33 summary table linking all new scripts, outputs, JSON datasets, Lean modules.
