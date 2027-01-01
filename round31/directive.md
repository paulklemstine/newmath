# Round 31 Master Context & Execution Directive — paulklemstine/newmath

Mission: Execute Round 31 under strict scientific method: falsifiable hypotheses, controlled numerical experiments with explicit null controls, brutal errata auditing (ERRATA.md), zero-sorry Lean 4 formalizations verified under standard axioms only across both lean/berggren-zeta/ and lean/prove2me-bridge/.

**Scope boundary:** Round 31 is focused strictly on pure mathematics, Lean 4 formal verification, bosonic quantum error correction, and 2D open-cavity wave physics. Do NOT perform further work on LLM/vector compression or physical acoustic fabrication.

## PART I: COMPLETE VERIFIED BASELINE (ROUNDS 1–30)
Inspect existing Round 29–30 scripts/reports in experiments/, round29/, round30/, lean/berggren-zeta/, lean/prove2me-bridge/ before new code. Respect audited conventions.

1. **Core 2D Pythagorean tree, Gaussian lattice, Rational Scale Principle:** M_A=[[2,-1],[1,0]]=I+N_A, M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]=I+N_C; det M_A=det M_C=+1, det M_B=-1, N_A²=N_C²=0.
   - Z_{Z[i]}(s)=4ζ(s)L(s,χ_{-4}), Res_{s=1}=π.
   - Z_T(s)= [1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)−1−2^{-s}); directive prints Z_T(2)=6G/π²−1/2≈0.05684015 (actual 0.056840309066158...).
   - Perron leakage M(t;X)=Re(π X^{1/2+it}/(1/2+it))=O(X^{1/2}/(1+|t|)).
   - Rational Scale Principle: H→H^α gives Z_{H^α}(s)=Z_H(αs), s0→s0/α.
2. **Unified cyclic pole-free class-number forests D=5,23,31,47,71 (Rounds 25–30):**
   - `Prove2meBridge/GenericPoleCancellation.lean`: for finite cyclic C_n (n≥2), nontrivial characters Σ χ_j(k)R=0; odd n=2m+1: 1+2Σ cos(2πjr/n)=0.
   - D=5: Z_F1−Z_F2=2L(s,χ_{-4})L(s,χ_5) (directive says entire; audit: actual has local/ζ(2s) factors).
   - D=23: ½(Z_Q1−Z_Q2)=L(s,ηη23), S1(Γ0(23),χ_-23).
   - D=31: L(s,f31), S1(Γ0(31),χ_-31).
   - D=47: 1+(φ−1)−φ=0 -> f47^(1,2) in S1(Γ0(47),χ_-47).
   - D=71: Q1=x²+xy+18y², Q2±=2x²±xy+9y², Q3±=3x²±xy+6y², Q4±=4x²±3xy+5y²; 1+2cos(2π/7)+2cos(4π/7)+2cos(6π/7)=0 -> three conjugate weight-1 D7 newforms in S1(Γ0(71),χ_-71).
3. **Thin-group dynamics:** g_C=x/(1+2x) on [0,1/3], g_B=1/(2+x) on [1/3,1/2], g_A=1/(2−x) on [1/2,1]. Directive says two-sided Lean Hausdorff bracket δ_AC≈0.703; actual δ_AC=0.8289509287±2e-9, Lean only upper bound 19/20. InducedJumpMap: M_A^k=I+kN_A, M_C^k=I+kN_C, p-periodicity, derivative bounds 9/25 and 1/4. Round29 complex Ruelle atlas at N∈{24,32,40}, p=5,7,11,13. High-T Weyl and p=17,19,23 were deferred in Round30 and are Round31 Track 1. Selberg lengths: det+1 2 arccosh(|tr|/2), det−1 2 arcsinh(|tr|/2).
4. **Higher-dimensional lattices:** Hurwitz Z_H(s)=24(1−2^{1−s})ζ(s)ζ(s−1); P4→S11/2(Γ0(4)); Tunnell; E8 Z=240ζ(s)ζ(s−3); Leech isolation (1/720)(Z_E8^3−Z_Λ24)=L(s,Δ); E8 harmonics C_k^(3), C8=11520t^8−16128t^6+6720t^4−840t²+15, P8 shell sum 103680; tower k8,12,14,18,20 (S24 over Q(√144169)), k24 (S28 over Q(√18209)); Leech shell n2=196560, n3=16,773,120.
   - Round30 weight-2: quaternion algebra B_{11,∞} norm-form difference gives f11(τ)=η(τ)²η(11τ)²=q−2q²−q³+2q⁴+q⁵+2q⁶−2q⁷+....
   - GKP symplectic Hermite invariants: γ(Z²)=1 < γ(A2)=2/√3 < γ(D4)=√2 < γ(E8)=2 < γ(Λ24)=4.
5. **2D open-cavity baseline:** Round30 single-aperture w_B=1/6 sweep against Ruelle spectrum (`round30_cavity_ruelle_benchtop.py`, `round30_cavity_ruelle_sweep.json`).
6. **Lean inventory:** `lean/berggren-zeta/BerggrenZeta/`: 17 modules (Defs, Summability, FiniteProduct, EulerProduct, ClosedForm, OrientedArea, TreeZeta, BoundaryCorrection, PerronKernel, TwinForestD5, CubicForestD23, ParabolicSubmonoid, DihedralForestD47, DihedralForestD71, E8HarmonicDelta, InducedJumpMap, E8HarmonicTower).
   `lean/prove2me-bridge/Prove2meBridge/`: 9 modules (Basic, BinaryQuadraticForm, BinaryQuadraticFormCard_automorphs, BinaryQuadraticFormExistsUnique_reduced_and_finite, FractionalTorusHeatTrace, FractionalTorusHeatTraceShortest, RationalLargeSieve, GenericPoleCancellation, NewmathLinks).

## PART II: ROUND 31 EXECUTION TRACKS (PRIORITY ORDER)

### Track 1 (Priority 1 — Thin-Group Hyperbolic Dynamics, deferred from Round 30): Fractal Weyl Law (T≤100) & Large-p BGS Gap Scaling (p∈{17,19,23})
Deliverables: `experiments/pythagorean_zeta_round31_weyl_bgs.py`, `experiments/output_round31_weyl_bgs.txt`, `experiments/round31_weyl_resonances.json`.
- H1A: Extend trivial-representation complex resonance scan of det(I−\tilde L_{s,1})=0 from T=30 to T=100 in Re(s)∈[σ0,δ_AC], cross-validated across Chebyshev N∈{32,48,64} with stability |Δs_{48→64}|<1e-6. Fit N(T)~C T^β and test β≈δ_AC≈0.703 (directive; actual 0.82895) vs β≈1 parabolic cusp enhancement.
- H1B: Extend worst-case SL2(Fp) representation family to primes p∈{17,19,23}; test Δ_p=δ_AC−σ1(p)>Δ_∞>0.
- Falsification: explicitly log how many candidate roots fail N=48→64 stability at high T; never include unstabilized roots in Weyl regression. Report R², 95% CI on β, wall-clock runtime per prime p.

### Track 2 (Priority 2 — Lean 4): FiniteAbelianPoleCancellation.lean & QuaternionX011.lean
Deliverables: `lean/prove2me-bridge/Prove2meBridge/FiniteAbelianPoleCancellation.lean`, `lean/berggren-zeta/BerggrenZeta/QuaternionX011.lean`; update `BerggrenZeta.lean`, `Prove2meBridge/NewmathLinks.lean`, both `scripts/check_axioms.lean`.
- **FiniteAbelianPoleCancellation.lean:** Generalize Round30 `GenericPoleCancellation.lean` from C_n to arbitrary finite abelian G (`Fintype G`, `CommGroup G`): for any nontrivial multiplicative character χ:G→ℂ^× (`∃ g0, χ(g0)≠1`), prove `Σ_{g∈G} χ(g)=0`, hence `Σ χ(g)R=0` cancels common s=1 pole residue across ideal classes. Instantiate explicitly for G=C2×C2 (biquadratic genus group, e.g. Δ_K=-84 or -120) and cyclic C_n.
- **QuaternionX011.lean:** Formally define the two explicit 4D positive-definite integral quaternary norm forms Q1^(11),Q2^(11) representing the two ideal classes of a maximal order in B_{11,∞} (matching `pythagorean_zeta_round30_s28_gkp.py`), prove positive-definiteness via sum-of-squares completion, prove exact representation counts at n=1,2,3,4, and prove the normalized difference reproduces leading coefficients (1,−2,−1,2) of f11(τ)=η(τ)²η(11τ)² while canceling the shared Eisenstein pole residue.
- Zero sorrys, standard axioms only.

### Track 3 (Priority 3 — Quantum Info & Pure Math): Realistic Finite-Energy / Lossy GKP Bosonic Qubits & Level-14/15 Quaternion Newforms
Deliverables: `experiments/pythagorean_zeta_round31_gkp_lossy.py`, `experiments/output_round31_gkp_lossy.txt`.
- H3A: Extend Round30 pure-displacement GKP audit to finite-energy envelope damping (`Δ_env∈{0.20,0.30}`) + pure-loss bosonic channel (`γ_loss∈[0.01,0.10]`) across Z²,A2,D4,E8,Λ24 (200,000 Monte Carlo trajectories per point). Test whether 4-mode E8 and 12-mode Λ24 maintain order-of-magnitude advantage over 1-mode A2; locate exact physical loss threshold where finite-energy squeezing overhead erodes multi-mode gain.
- H3B: Construct explicit 4D quaternary norm-form differences (Eichler orders of levels 14 and 15 in definite quaternion algebras) canceling Eisenstein series and reproducing exact Fourier coefficients of f14(τ)=η(τ)η(2τ)η(7τ)η(14τ) and f15(τ)=η(τ)η(3τ)η(5τ)η(15τ) through q^30, verified by Hecke multiplicativity.

### Track 4 (Priority 4 — Mathematical Physics): 3-Aperture Generation-N=2 2D Open Helmholtz Cavity & Ruelle Spectrum Correspondence
Deliverables: `experiments/round31_cavity_3aperture_2d.py`, `experiments/output_round31_cavity_3aperture_2d.txt`.
- H4A: Replace single w_B=1/6 aperture with three simultaneous escape apertures matching Generation N=2 deleted B-gaps (1/20,1/6,1/15); test whether multi-scale fractal escape suppresses finite-size 2D diffraction artifacts and improves correlation between 2D Helmholtz cavity decay-rate gap and Pollicott–Ruelle spectrum in `round29_resonance_table.json` and `round31_weyl_resonances.json`.
- Falsification: compare 3-aperture N=2 cavity against matched-total-width single-aperture control (w_tot=1/20+1/6+1/15=17/60); report exact Pearson/Spearman correlation and decay-gap shift honestly.

## PART III: MANDATORY AUDIT & REPOSITORY HYGIENE
1. Create/run `experiments/round31_audit.py` → `experiments/output_round31_audit.txt` independently verifying:
   - stability (|Δs_{48→64}|<1e-6) of every reported Fractal Weyl resonance in `round31_weyl_resonances.json` and exact p∈{17,19,23} BGS gap table;
   - exact Hecke multiplicativity for f14,f15 and statistical confidence intervals on finite-energy GKP error rates;
   - scattering passivity/energy conservation and matched-width control parity in round31_cavity_3aperture_2d.py.
2. Dual Lean build & axiom audit in both `lean/berggren-zeta/` and `lean/prove2me-bridge/`: 0 sorrys, 0 errors, standard axioms only (propext, Classical.choice, Quot.sound).
3. Brutal errata logging in `ERRATA.md`: every falsified hypothesis, e.g. parabolic cusps pushing β→1, finite-energy overhead eroding GKP gains, 2D diffraction still dominating 3-aperture cavity.
4. Write `round31/SUMMARY.md` and update `README.md` with concise Round31 summary table linking all new scripts, outputs, JSON atlases, Lean modules.
