# Round 35 Master Context & Execution Directive — paulklemstine/newmath

Mission: strict scientific method: falsifiable hypotheses, controlled numerical experiments with explicit null controls, brutal errata auditing (ERRATA.md), zero-sorry Lean 4 formalizations verified under standard axioms only across `lean/berggren-zeta/` and `lean/prove2me-bridge/` (target 40-module milestone).

**Scope (STRICT):** pure mathematics, Lean 4, continuous-variable quantum information, mathematical/condensed-matter wave physics. NO LLM/vector compression or physical/3D-printable acoustic fabrication.

## PART I: CUMULATIVE VERIFIED BASELINE (ROUNDS 1–34)
Inspect Round 32–34 scripts, JSON atlases, reports in experiments/, round33/, round34/, lean projects before new code.

1. **Core 2D tree/Gaussian lattice/Rational Scale Principle:** M_A=[[2,-1],[1,0]]=I+N_A, M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]=I+N_C; det +1,+1,−1; N_A²=N_C²=0. Z_{Z[i]}(s)=4ζ(s)L(s,χ_{-4}), Res_{s=1}=π; Z_T(s)=[1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)−1−2^{-s}); Perron leakage O(X^{1/2}/(1+|t|)); Rational Scale Principle H→H^α maps Z_{H^α}(s)=Z_H(αs), s0→s0/α.
2. **Pole-cancellation hierarchy:** NonAbelianTraceCancellation.lean (arbitrary finite G, no invariant vector → average=0; S3 2D); FiniteAbelianPoleCancellation.lean; GenericPoleCancellation.lean; D=5,23,31,47,71.
3. **Dynamics/Weyl/BGS/affine/Faure:** IFS g_C=x/(1+2x) on [0,1/3], g_B=1/(2+x) on [1/3,1/2], g_A=1/(2−x) on [1/2,1]. Directive repeats "certified two-sided Lean bracket δ_AC≈0.703<1" — false: actual δ_AC=0.8289509287±2e-9, Lean proves only upper bound Summable height^{-(19/20)}. InducedJumpMap matrix powers/periodicity/derivatives 9/25,1/4. δ values AC=.828950928653832, AB=.719498024836644, no_run=.398073004662983. Round33 affine gaps Δ_p^aff p5..13 .105806..0.172105; Round34 p17/19 .183583/.157719, p5..19 min .105806 at p5, null control exact. Round34 Faure RMT: W_AC 137 heights <r>=.535991 CI [.496437,.576296] GOE-consistent; W_no_run 37 heights <r>=.558580 CI [.482143,.638130] can't separate GOE/GUE; extended Re≥.2 81 heights <r>=.595268 exploratory. Selberg lengths: det+1 2 arccosh(|tr|/2), det−1 2 arcsinh(|tr|/2).
4. **Higher-dimensional lattices:** Quaternion trilogy f11,f14,f15 (raw diffs 4f11,6f14,4f15) + QuaternionNormBounds; E8 tensor tower general-k; C8=11520t^8−16128t^6+6720t^4−840t²+15; P8 root value 103680 (theta shell coefficient 24,883,200); Python S12/S16/S18/S22/S24 over Q(√144169), S28 over Q(√18209); SymplecticHermiteLadder γ(Z²)=1<2/√3<√2<2<4; soft-syndrome GKP+Steane; genus2 E8²−D16+ unweighted theta equal; χ10/χ12 SK lifts of weight18 E6Δ/weight22 E4E6Δ (correct formula a_p+p^10+p^11=2784,107352 at p=2,3, NOT τ(p)). Leech shell3 16,773,120 (11-design).
   - Round33 8D MacWilliams LP: radial Laguerre L_k^(3), 20-point grid F_LP≥F_E8, min gap 1.0889256e-3.
   - Round34 24D Leech LP: radial Laguerre L_k^(11), 20-point grid F_LP^(24)≥F_Λ24, min margin 4.49513e-5; max primal-dual gap 9.895e-15 normalized; exact Fraction dual certificates at 2 points; mean relative gaps Λ24 .232689 vs E8 .102133.
5. **High-k scattering & cavity QED:** Round32 spectral BEM/DtN S-matrix kL∈[50,300], unitarity 2.396e-14, H4A falsified. Round33 1D cavity QED null/falsified. Round34 2D Cavity-QED/Kubo: H5A mixed; open-vs-closed σ_DC +12.265% at g=.25 (p=.0078), +13.695% at g=.50 (p=.0156), not Bonferroni; vs matched single all <5% (max σ 2.038%, IPR20 1.869%); spatial focusing vs flat null max|σ|=23.894%, pure pole-spectrum effect 0.005%; all Hermiticity/Lindblad/Kubo checks pass.
6. **Lean inventory (37 modules):**
   - `lean/berggren-zeta/BerggrenZeta/` (24): Defs, Summability, FiniteProduct, EulerProduct, ClosedForm, OrientedArea, TreeZeta, BoundaryCorrection, PerronKernel, TwinForestD5, CubicForestD23, ParabolicSubmonoid, DihedralForestD47, DihedralForestD71, E8HarmonicDelta, InducedJumpMap, E8HarmonicTower, QuaternionX011, QuaternionX014, SymplecticHermiteLadder, QuaternionX015, QuaternionNormBounds, BrandtHeckeCommutativity, Gegenbauer24DTower.
   - `lean/prove2me-bridge/Prove2meBridge/` (13): Basic, BinaryQuadraticForm, BinaryQuadraticFormCard_automorphs, BinaryQuadraticFormExistsUnique_reduced_and_finite, FractionalTorusHeatTrace, FractionalTorusHeatTraceShortest, RationalLargeSieve, GenericPoleCancellation, FiniteAbelianPoleCancellation, NonAbelianTraceCancellation, SiegelGramInvariance, AffineCoboundaryInvariance, NewmathLinks.

## PART II: ROUND 35 EXECUTION TRACKS

### Track 1 (Priority 1 — Dual-Package Lean 4, 37→40 modules milestone): MacWilliamsDualCertificate.lean, SchottkyGenus4Gram.lean, BrandtLevel14Commutativity.lean
Deliverables: `lean/prove2me-bridge/Prove2meBridge/MacWilliamsDualCertificate.lean`, `lean/berggren-zeta/BerggrenZeta/SchottkyGenus4Gram.lean`, `lean/berggren-zeta/BerggrenZeta/BrandtLevel14Commutativity.lean`. Update BerggrenZeta.lean, Prove2meBridge/NewmathLinks.lean, both scripts/check_axioms.lean.
- **MacWilliamsDualCertificate.lean:** Formally prove finite-dimensional LP weak duality/Farkas upper-bound theorem over ℚ or ℝ: for any A∈M_{m×n}(ℚ), b∈ℚ^m, c∈ℚ^n, if x≥0, Ax≤b, y≥0, A^T y≥c then c^T x ≤ b^T y. Instantiate with an audited exact rational dual witness (Fraction) exported from Round 33–34 finite-energy Quantum MacWilliams LP (`pythagorean_zeta_round34_leech_macwilliams.py`), producing first Lean-4-certified quantum-information fidelity bound.
- **SchottkyGenus4Gram.lean:** Extend SiegelGramInvariance.lean to 4×4 symmetric Gram matrices T4(v1,v2,v3,v4) on ℝ^d: prove GL4(Z) unimodular determinant invariance det(U^T T4 U)=det T4, prove even-lattice diagonal parity, and formally certify canonical D4 root-system Gram matrix T_D4 (explicit 4×4 integer matrix, exact det T_D4=4>0, positive definiteness via Sylvester principal minors 2,3,4,4).
- **BrandtLevel14Commutativity.lean:** Extend BrandtHeckeCommutativity.lean to composite level 14 (X0(14), matching QuaternionX014): define explicit commuting Brandt matrices B14(3), B14(5), prove B14(3)B14(5)=B14(5)B14(3), certify Eisenstein (p+1) and cusp (a_p(f14)) eigenvalues, certify Ramanujan–Petersson a_p²≤4p for p∈{3,5}.
- Zero sorrys, standard axioms only.

### Track 2 (Priority 2 — Rank-4 Langlands & Higher-Genus Holography): Multi-Gram Verification of Genus-4 Schottky J8 & 24D Genus-3 Miyawaki / 3-Loop Leech Gap
Deliverables: `experiments/pythagorean_zeta_round35_schottky_miyawaki.py`, `experiments/output_round35_schottky_miyawaki.txt`.
- **H2A:** Compute r_{E8^⊕2}^{(4)}(T4)−r_{D16+}^{(4)}(T4) across at least four unimodular-inequivalent 4×4 positive-definite Gram matrices (T_D4, T_A4, T_{A3⊕A1}, T_{A2⊕A2}), verifying exact GL4(Z)-invariance under random unimodular basis changes U∈GL4(Z) and consistency with Igusa's classical Schottky form J8∈S8(Sp8(Z)).
- **H2B:** Across 24D Niemeier lattices (E8^⊕3, D24+, D12^⊕2, Λ24), evaluate 3×3 Gram-matrix differences on small positive-definite T3 (A3, A2⊕A1, A1^⊕3), test alignment with 1D weight-12 genus-3 Miyawaki cusp space S12(Sp6(Z)), and compute 3-loop Leech spectral gap min_{T3>0,r_Λ24^{(3)}(T3)>0} det(2T3) (compare to root-bearing Niemeier lattices).
- Falsification: any GL4(Z) invariance failure or g≤3 vanishing discrepancy flags a bug.

### Track 3 (Priority 3 — Fault-Tolerant Quantum Information): Soft-Syndrome Concatenated 12-Mode Λ24-GKP + Steane Code vs Certified 24D MacWilliams Ceiling
Deliverables: `experiments/pythagorean_zeta_round35_leech_concat_qec.py`, `experiments/output_round35_leech_concat_qec.txt`.
- **H3A:** Concatenate inner 12-mode Leech Λ24-GKP (fast Leech Voronoi decoder + continuous 24D displacement residual e=x−v_hat as Bayesian soft LLRs) with outer [[7,1,3]] Steane, benchmarking against soft-syndrome E8-GKP+Steane and A2-GKP+Steane under finite-energy Δ_env∈{0.20,0.25}, pure-loss γ_loss∈[0.02,0.16], thermal-photon noise n̄_th∈{0.0,0.02} (50,000+ MC shots per point).
- **H3B (Ceiling Comparison):** Plot logical fidelity of single-block and Steane-concatenated A2, E8, Λ24 GKP against Round33–34 8D/24D finite-energy MacWilliams ceilings; quantify exact physical threshold gain Δγ_th of 12-mode Λ24 over 4-mode E8.
- Falsification: exact 95% binomial CIs every logical error rate; if squeezing overhead or thermal noise eliminates Λ24 advantage over E8 above a particular n̄_th or Δ_env, document exact crossover honestly.

### Track 4 (Priority 4 — Emergent Quantum Chaos & Spectral Rigidity): Long-Range SFF (Ramp & Plateau) in Faure Leading Band & Affine Gap at p=23
Deliverables: `experiments/pythagorean_zeta_round35_sff_affine.py`, `experiments/output_round35_sff_affine.txt`, `experiments/round35_sff_affine.json`.
- **H4A:** Using unfolded leading-band imaginary heights {γ̃_n} of W_no_run and W_AC from `round34_faure_rmt.json` (extend T if needed for ≥120 stabilized levels), compute SFF K(τ)=1/N |Σ_{n=1}^N e^{−iτγ̃_n}|² (with Gaussian time-window/ensemble smoothing) and number variance Σ²(L) (L∈[0.5,10]). Compare quantitatively against (i) shuffled-spacing Poisson null (K≈1), (ii) GOE, (iii) GUE to test for genuine linear ramp.
- **H4B:** Extend Round34 non-coboundary affine gap Δ_p^aff on W_no_run to p=23 (N∈{24,32,40}, |Δs32→40|<1e-6, coboundary null <1e-10).

### Track 5 (Priority 5 — Interacting & Topological 2D Cavity QED): Hofstadter–Chern Flux & Mean-Field Hubbard Interactions inside 3-Aperture Berggren Vacuum Switch
Deliverables: `experiments/round35_cavity_qed_topological.py`, `experiments/output_round35_cavity_qed_topological.txt`, `experiments/round35_cavity_qed_topological.json`.
- **H5A:** Place 2D Hofstadter/Haldane topological tight-binding lattice (flux Φ=1/4 or 1/3 per plaquette, 12×12 or 16×16 sites) inside spatially resolved 2D modes ψ_m(x,y) of 3-aperture Generation-N=2 Berggren cavity from Round34. Sweep g_LM∈[0,1.5], compute topological gap Δ_top, Bott index B∈Z (real-space Chern invariant), Kubo Hall conductance σ_xy; benchmark against matched-width 17/60 control, closed-cavity reference, spatially uniform-field null.
- **H5B:** Add self-consistent Hartree–Fock Hubbard U∈{0,2,4} to test whether 3-aperture vacuum enhances/suppresses interaction-driven localization.
- Falsification: verify integer Bott quantization |B−round(B)|<1e-6 inside gapped phases and exact Hermiticity/trace-preserving Lindblad checks; if toggling B apertures changes Δ_top by <5% relative to both 17/60 and uniform controls, report negative in ERRATA.

## PART III: MANDATORY AUDIT & REPOSITORY HYGIENE
1. Create/run `experiments/round35_audit.py` → `experiments/output_round35_audit.txt` independently verifying:
   - exact GL4(Z) invariance and g≤3 vanishing in Track2;
   - binomial 95% CIs and consistency with Round34 24D MacWilliams ceiling in Track3;
   - shuffled-Poisson null for SFF K(τ) and <1e-10 coboundary null at p=23 in Track4;
   - integer Bott-index quantization and uniform-field null-control parity in Track5.
2. Dual Lean build & axiom audit (40-module milestone): both `lean/berggren-zeta/` (26 modules) and `lean/prove2me-bridge/` (14 modules; 40 zero-sorry modules total). Confirm 0 sorrys, 0 errors, standard axioms only (propext, Classical.choice, Quot.sound).
3. Brutal errata logging in `ERRATA.md`: every falsified hypothesis, SFF finite-size noise caveat, thermal-GKP crossover, topological Cavity-QED null result.
4. Write `round35/SUMMARY.md` and update `README.md` with concise Round35 summary table linking all new scripts, outputs, JSON datasets, Lean modules.
