# Round 29 Master Context & Execution Directive — paulklemstine/newmath

Mission: Execute Round 29 under strict scientific-method protocols: falsifiable hypotheses, controlled numerical experiments with explicit null controls, brutal errata auditing (ERRATA.md), and zero-sorry Lean 4 formalizations verified under standard axioms only.

## PART I: COMPLETE VERIFIED BASELINE (ROUNDS 1–28)

Do not re-derive or re-implement already verified baseline theorems; build directly upon them.
Always respect audited conventions: exact norm exponent c^{-s}, audited Gegenbauer polynomial
C_8^{(3)}(t), and determinant-parity geodesic length rules.

### 1. Core 2D Pythagorean Tree & Gaussian Lattice Identities (Rounds 1–25)
- Berggren tree T from root (3,4,5) by A,B,C in O(2,1;Z). Euclid a=m²−n², b=2mn,
  c=m²+n² (m>n>0, gcd(m,n)=1, m≢n mod2); parameter matrices:
  M_A=[[2,-1],[1,0]]=I+N_A, M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]=I+N_C,
  det M_A=det M_C=+1, det M_B=-1, N_A²=N_C²=0.
- D4 boundary-ray identity (BoundaryCorrection.lean):
  Z_{Z[i]}(s)=Σ_{（m,n)≠(0,0)} (m²+n²)^{-s}=4ζ(s)L(s,χ_{-4}), Res_{s=1}=π.
  Z_T(s)=Σ_{(a,b,c)∈T} c^{-s}
  = [1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s) − 1 − 2^{-s});
  Z_T(2)=6G/π²−1/2≈0.05684015.
- Perron pole-leakage (PerronKernel.lean): M(t;X)=Re(π X^{1/2+it}/(1/2+it))
  = O(X^{1/2}/(1+|t|)).
- Rational Scale Principle: H→H^α maps Z_{H^α}(s)=Z_H(αs), zeros/poles s0→s0/α.

### 2. Pole-Free Class-Number Forests: Abelian (D=5) & Non-Abelian (D=23,31,47)
- D=5 (h=2, TwinForestD5.lean): Z_F1−Z_F2=2L(s,χ_{-4})L(s,χ_5) (claim "entire; genus character" — audit against Round25/28 findings: class-labelled difference has local factors/ζ(2s) and is NOT entire; TwinForestD5.lean is finite Z/2 model only).
- D=23 (h=3, S3, CubicForestD23.lean): Q1=x²+xy+6y², Q2±=2x²±xy+3y²;
  Z_{Q2+}=Z_{Q2-}, ½(Z_{Q1}−Z_{Q2+})=L(s,f23), f23=η(τ)η(23τ)∈S1(Γ0(23),χ_{-23}).
- D=31 (h=3, S3): Q1=x²+xy+8y², Q2±=2x²±xy+4y² => ½(Z_{Q1}−Z_{Q2+})=L(s,f31)∈S1(Γ0(31),χ_{-31}).
- D=47 (h=5, D5, DihedralForestD47.lean): Q1=x²+xy+12y², Q2±=2x²±xy+6y²,
  Q3±=3x²±xy+4y²; φ=(1+√5)/2:
  L(s,f47^{(1)})=½(Z_{Q1}+(φ−1)Z_{Q2}−φZ_{Q3}),
  L(s,f47^{(2)})=½(Z_{Q1}−φZ_{Q2}+(φ−1)Z_{Q3}); 1+(φ−1)−φ=0.

### 3. Thin-Group Parabolic Dynamics & Induced Congruence Ruelle Operator
- Möbius IFS x=n/m∈[0,1]: g_C=x/(1+2x) on [0,1/3], g_B=1/(2+x) on [1/3,1/2], g_A=1/(2−x) on [1/2,1].
- Λ_AC (ParabolicSubmonoid.lean): directive says "certified two-sided Lean 4 Hausdorff bracket σ_a({A,C}*)=δ_AC≈0.703<1" — audit: actual δ_AC=0.8289509287±2e-9; Lean proves only upper bound 19/20, no lower bound/sharp bracket.
- Round28 induced jump operator: M_A^k=[[k+1,-k],[k,1-k]], M_C^k=[[1,2k],[0,1]];
  g_A^k(x)=1−(1−x)/(1+k(1−x)), derivative (1+k(1−x))^{-2};
  g_C^k(x)=x/(1+2kx), derivative (1+2kx)^{-2};
  block-swapping hyperbolicity: I_C=[0,1/3]→I_A=[1/2,1] derivative ≤9/25; I_A→I_C derivative ≤1/4;
  p-periodicity mod p: M_A^p≡M_C^p≡I mod p.
- Selberg periodic geodesics: even-B det+1 words ℓ=2 arccosh(½|tr|); odd-B det−1 glide reflections ℓ=2 arcsinh(½|tr|).

### 4. Higher-Dimensional Lattices
- Hurwitz: Z_H(s)=24(1−2^{1−s})ζ(s)ζ(s−1); P4=a⁴+b⁴+c⁴−3(a²b²+b²c²+c²a²) => Θ_{P4}∈S_{11/2}(Γ0(4)); Tunnell A(n)=2B(n) odd / C(n)=2D(n) even verified for E_n:y²=x³−n²x.
- E8: Z_{E8}(s)=240ζ(s)ζ(s−3); 1/720(Z_{E8^{⊕3}}−Z_{Λ24})=L(s,Δ); E8 harmonics: corrected C_k^{(3)}(t)=Σ_m (−1)^m (k−m+2)!/[2 m!(k−2m)!](2t)^{k−2m}; C8(t)=11520t^8−16128t^6+6720t^4−840t^2+15, C8(1)=1287,C8(1/2)=18,C8(0)=15; P8 shell n=1 sum = 103680; Θ_{E8,P8}/c_P8(1)=Δ.
  Higher: k12→S16=C E4Δ; k14→S18=C E6Δ; k18→S22=C E4E6Δ; k20→S24=C f24+ ⊕ C f24− over Q(√144169).

### 5. Lean inventory (all zero sorry, standard axioms; subject to audit)
Defs.lean, Summability.lean, FiniteProduct.lean, EulerProduct.lean, ClosedForm.lean, OrientedArea.lean, TreeZeta.lean, BoundaryCorrection.lean, PerronKernel.lean, TwinForestD5.lean, CubicForestD23.lean, ParabolicSubmonoid.lean, DihedralForestD47.lean, E8HarmonicDelta.lean.

### 6. Applied engineering baseline (Round28)
- Application2 quantization scripts, inaccuracy: E8 shell 0..5=56881 + shell6 etc; Leech shell3=16,773,120=99.976% of 2^24, 11-design; need audit results.
- Application3 TMM scripts; exact N2 fractions 1/5,1/20,1/12,1/6,1/10,1/15,1/3; need audit results.

## PART II: ROUND 29 EXECUTION TRACKS (IN PRIORITY ORDER)

### Track 1 (Priority 1 — Lean 4): InducedJumpMap.lean & General-k E8HarmonicTower.lean
Deliverables: lean/berggren-zeta/BerggrenZeta/InducedJumpMap.lean, BerggrenZeta/E8HarmonicTower.lean; update BerggrenZeta.lean, scripts/check_axioms.lean, README.md.
- InducedJumpMap.lean: 2×2 integer matrices M_A,M_C,N_A,N_C; prove N_A²=0,N_C²=0 and by induction M_A^k=I+kN_A, M_C^k=I+kN_C for all k:ℕ. Prove p-periodicity mod p: for every p:ℕ, M_A^p≡I mod p, M_C^p≡I mod p entrywise. Define g_A^{(k)}(x)=1−(1−x)/(1+k(1−x)), g_C^{(k)}(x)=x/(1+2kx) on ℝ; prove derivatives (1+k(1−x))^{-2}, (1+2kx)^{-2} for k≥1,x∈[0,1]; prove uniform hyperbolicity: for x∈[0,1/3], k≥1: derivative ≤9/25 and g_A^{(k)}(x)∈[1/2,1]; for y∈[1/2,1], k≥1: derivative ≤1/4 and g_C^{(k)}(y)∈[0,1/3].
- E8HarmonicTower.lean: general-k theorem: for all k:ℕ and unit u∈ℝ^8 (Σ u_i²=1), Z_u^{(k)}(v)=Σ_{m=0}^{⌊k/2⌋} c_{k,m}(u·v)^{k−2m}‖v‖^{2m}, c_{k,m}=(−1)^m (k−m+2)!/[2m!(k−2m)!] 2^{k−2m}, satisfies ∇²Z_u^{(k)}≡0, using coefficient recurrence (k−2m)(k−2m−1)c_{k,m}+2(m+1)(2k−2m+4)c_{k,m+1}=0. Concrete witness k=12 (C12^{(3)}) and verify via norm_num P12(v)≠0 on E8 Shell n=1 with root multiplicities (2,112,126).
- Zero sorrys, standard axioms only.

### Track 2 (Priority 2 — Hyperbolic Dynamics): 2D Complex Pollicott–Ruelle Resonance Atlas & SL2(Fp) Representation Splitting
Deliverables: experiments/pythagorean_zeta_round29_complex_ruelle.py, output_round29_complex_ruelle.txt.
- H2A: Using Round28 induced operator \tilde L_{s,ρ} (converges exponentially in Chebyshev degree N), complex zeros of det(I−\tilde L_{s,1})=0 in Re s∈[0.25,δ_AC], Im s∈[0,30] stabilize <1e-8 across N∈{24,32,40} and reveal essential spectral gap Δ_ess>0 behind δ_AC.
- H2B: Decompose SL2(Fp), p∈{5,7,11,13}, into principal series (dim p+1), Steinberg (dim p), cuspidal/discrete (dim p−1); identify representation family achieving largest real resonance σ1(p) (smallest gap Δ_p=δ_AC−σ1(p)).
- Protocol/falsification: scan Re s∈[0.25,0.72], Im s∈[0,30] using argument principle/Müller root finding on det(I−\tilde L_{s,ρ})=0; cross-validate at N=24,32,40; discard & report eigenvalues with |Δs_{32→40}|>1e-6 as truncation artifacts; table σ1(p,ρ) by family; check Δ_p away from 0.

### Track 3 (Priority 3 — Pure Math): Splitting S24(SL2(Z)) in 8D (E8) & Escalating Forests to D=71 (h=7, D7)
Deliverables: experiments/pythagorean_zeta_round29_e8_s24_d71.py, output_round29_e8_s24_d71.txt.
- H3A: At k=20 on E8, average C20^{(3)} over Shell n=1 (240 roots, P20^{(1)}) and Shell n=2 (2160 norm-4 vectors, P20^{(2)}) yields two linearly independent harmonic theta series in S24 whose 2×2 coefficient matrix at (q1,q2) has nonzero determinant, isolating both eigenforms f24± with a2±=540±12√144169 in R^8.
- H3B: K=Q(√-71), h(−71)=7, D7 order14; 7 forms group into 4 norm-distinct classes (Q1, Q2±, Q3±, Q4±); three real combinations weighted by 2cos(2πjk/7), j=1,2,3 cancel s=1 pole (1+2cos(2π/7)+2cos(4π/7)+2cos(6π/7)=0) and isolate all three conjugate weight1 cusp forms spanning S1(Γ0(71),χ_-71).
- Falsification: if det[[c1(1),c1(2)],[c2(1),c2(2)]]=0 for Shell1 vs Shell2 P20, report collinearity and test Shell n=3 or non-zonal P8·P12. Verify Hecke multiplicativity a(mn)=a(m)a(n) gcd=1 and a(p²)=a(p)²−χ_-71(p) for all three D=71 cusp forms up to n=500; violation falsifies class-group multiplication table.

### Track 4 (Priority 4 — Applied AI/ML, Application2 Phase2): Bit-Exact uint24 Turyn Λ24 Codec, Hessian-Weighted Quantization & Hybrid Shell-2/3 Codebooks
Deliverables: experiments/round29_llm_turyn_hessian.py, output_round29_llm_turyn_hessian.txt.
- H4A: Leech shell3 (16,773,120 points) admits deterministic memory-light encode/decode bijection with 24-bit ints 0<=idx<16773120 using Turyn E8^3/Golay coset decomposition, verified 100% bit-exact round-trip over 50,000 random shell3 vectors.
- H4B: Add non-uniform channel Hessians H=diag(h1,...,hd) (heavy-tailed activation spectrum ∝ i^{−α} after RHT); compare pure shell3 (1.000 bpw) vs hybrid shell2+3 codebook (196,560+16,773,120=16,969,680 points, 1.0007 bpw or shared radial bit) quantify exact SQNR and proxy error ||WX−ŴX||_F²/||WX||_F² gain over 1-bit BitNet and 2-bit scalar/QuIP#-style E8.
- Falsification: measure exact proxy error and wall-clock decode latency (vectors/sec). If hybrid shell2+3 radial tier adds <0.1 dB over pure shell3 gain-shape quantization (because per-block FP16 scale absorbs radial variance), report cleanly and explain.

### Track 5 (Priority 5 — Applied Physics, Application3 Phase2): Lossy Thermoviscous Acoustics, 3D-Print Tolerance Monte Carlo, OpenSCAD Export & 2D Open-Cavity Probe
Deliverables: experiments/round29_acoustic_lossy_2d.py, output_round29_acoustic_lossy_2d.txt, experiments/berggren_n2_acoustic_tube.scad.
- H5A: Add air thermoviscous boundary-layer attenuation α_tv(ω,r) (Kirchhoff–Helmholtz model, r∈{8mm,16mm}) plus 200 Monte Carlo ±0.2mm length/diameter jitter for 30cm N=2 and N=3 Λ_AC tubes; test >85% of ideal lossless stop-band attenuation preserved (dB), high-Q needles damped.
- H5B: Discretize 2D FD/scattering open wave cavity with escape aperture matching deleted B-interval (1/3,1/2); test whether physical resonance decay-rate distribution shows measurable spectral gap correlating with Round28–29 Pollicott–Ruelle gap Δ_gap.
- Falsification: if ±0.2mm jitter shifts primary N=3 stop-band center frequencies >5% or destroys >30% stop-band depth, identify minimum viable generation (N2 vs N3) for desktop FDM.
- Export parametric OpenSCAD model of 30cm N=2 stepped tube.

## PART III: MANDATORY AUDIT & REPOSITORY HYGIENE
1. Automated numerical audit: experiments/round29_audit.py → output_round29_audit.txt, independently cross-checking: all complex Ruelle resonances across N=24,32,40; exact S24 Wronskian determinant & D=71 Hecke multiplicativity; 100% bit-exact uint24 Turyn codec; lossless limit energy conservation |R+T−1|<1e-12 and passive lossy bound R+T≤1 in acoustic TMM solver.
2. Lean build & axiom check inside lean/berggren-zeta/: 0 sorrys, 0 errors, standard axioms only (propext, Classical.choice, Quot.sound).
3. Brutal errata logging: ERRATA.md with every falsified hypothesis, collinearity/degeneracy, numerical caveat, bottleneck.
4. README update: concise Round29 summary table linking scripts, outputs, OpenSCAD, Lean modules.
