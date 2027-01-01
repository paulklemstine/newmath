# Round 28 Master Research Directive (provided by user)

Mission: Execute Round 28 with scientific method (falsifiable hypotheses, controlled experiments, errata audit, zero-sorry Lean 4).

## Claimed Round 27 baseline to audit/build on (check whether exact)
- Gaussian boundary D4 identity, Perron pole leakage, D=5 pole-free twin-forest genus cancellation, D=23/D=31 S3 cusp isolation, D=47 h=5 golden-ratio D5 cusp isolation using phi (1+(phi-1)-phi=0).
- {A,C}* Möbius IFS g_C=x/(1+2x) on [0,1/3], g_B=1/(2+x) on [1/3,1/2], g_A=1/(2-x) on [1/2,1]; Cantor limit set Lambda_AC; claimed "certified two-sided Lean Hausdorff bracket ParabolicSubmonoid.lean" (verify actual scope: Round27 proves only upper bound 19/20; no lower bound).
- O_h degree4 P4 and S_{11/2}; Tunnell A(n)=2B(n) congruent number.
- E8 Lattice: 24D Leech isolation 1/720(Z_E8^3 - Z_Leech)=L(s,Delta); P8 harmonic formula with Gegenbauer C8^(3)(t)=1/2(3003t^8-5460t^6+3150t^4-588t^2+21), sum over roots times ||v||^8.
- Selberg: even-B orientation-preserving det+1 length 2 arccosh(|tr|/2); odd-B det-1 glide lengths 2 arcsinh(|tr|/2).

## Track 1 (Priority 1): Induced (jump) congruence Ruelle operator
Deliverables: experiments/pythagorean_zeta_round28_induced_ruelle.py, output_round28_induced_ruelle.txt
Problem: raw Chebyshev collocation suffers parabolic pinch at x=0 (g_C'(0)=1) and x=1 (g_A'(1)=1).
Spec: Replace {g_A,g_C} with induced jump map accelerating arbitrarily long runs A^k, C^k (k>=1) into a single strictly hyperbolic step (Farey -> Gauss analogy). Express accelerated transfer operator \tilde L_{s,rho} using convergent Hurwitz-zeta/polygamma tails sum_{k>=1} rho(M_C)^k (1+2kx)^(-2s) and symmetric M_A; exploit finite order p of unipotent M_A,M_C mod p in SL2(Fp) so rho(M_C)^k is p-periodic in k.
Compute leading nontrivial resonance sigma_1(p) and congruence gap Delta_p=delta_AC - sigma_1(p) for primes p in {5,7,11,13,17,19,23,29,31}.
Falsification: compare eigenvalue convergence vs truncation N against Round27 raw collocation; verify if Delta_p stabilizes above uniform positive epsilon0 as p->31 or flag Delta_p->0.

## Track 2 (Priority 2): Lean 4 D=47 & 8D E8 harmonics
Deliverables: lean/berggren-zeta/BerggrenZeta/DihedralForestD47.lean, BerggrenZeta/E8HarmonicDelta.lean; update BerggrenZeta.lean and scripts/check_axioms.lean.
Specs:
- D=47, Delta=-47, h=5; reduced forms Q1=x^2+xy+12y^2, Q2^{±}=2x^2±xy+6y^2, Q3^{±}=3x^2±xy+4y^2. Prove norm-preserving bijections Z_{Q2+}=Z_{Q2-}, Z_{Q3+}=Z_{Q3-}; prove exact algebraic pole-residue cancellation 1+(phi-1)-phi=0 and Galois conjugate in R/Q(sqrt5).
- E8HarmonicDelta.lean: for d=8 and unit u (||u||^2=1), homogeneous degree8 zonal polynomial Z_u(v)=||v||^8 C_8^{(3)}(u·v/||v||) satisfies Laplacian=0; via norm_num/explicit inner-product multiplicities (126,56,56,1,1) prove P8(v) != 0 on 240-root shell n=1 of E8. (Zero sorrys, standard axioms only.)
- Audit actual baseline claims (ParabolicSubmonoid two-sided bracket? TwinForestD5 analytic? etc.)

## Track 3 (Priority 3): Higher-degree 8D E8 harmonic tower (P12,P14,P18,P20)
Deliverables: experiments/pythagorean_zeta_round28_e8_tower.py, output_round28_e8_tower.txt
Hypothesis: W(E8) invariant degrees {2,8,12,14,18,20,24,30}; zonal harmonics P_k(v)=sum_{r in Phi(E8)} ||v||^k C_k^{(3)}(r·v/(sqrt2||v||)) over shells n=||v||^2/2 generate level-1 cusp forms in 8D:
k=12 -> S16(SL2Z)=C E4 Δ
k=14 -> S18=C E6 Δ
k=18 -> S22=C E4 E6 Δ
k=20 -> S24 (dim2 with irrational Hecke eigenforms over Q(sqrt(144169))).
Protocol: compute c_{P_k}(n)/c_{P_k}(1) over E8 shells n=1..8; verify exact agreement with q-expansions E4Δ, E6Δ, E4E6Δ for k=12,14,18; for k=20 decompose into two irrational eigenforms f24± with a2=540±12 sqrt(144169).
Falsification: any nonzero discrepancy at shells n<=6 or unexpected c_{P_k}(1)=0.

## Track 4 (Priority 4): 8D E8 (2-bit) & 24D Leech Shell-3 (1-bit) LLM quantization benchmark
Deliverables: experiments/round28_llm_lattice_quant.py, output_round28_llm_lattice_quant.txt
Background: E8 shells spherical 7-design, Leech shells spherical 11-design; Leech shell n=3 size r_Leech(3)=16773120 filling 99.976% of 24-bit index (2^24=16777216); exact 1.0-bit-per-weight spherical 11-design codebook decodable via Turyn E8^3 coset ladder.
Protocol: generate 100,000 synthetic weight blocks w~N(0,I_d) processed by Randomized Hadamard Transform. Benchmark matched bit-budgets:
1.0 bpw: scalar 1-bit binary (sign/BitNet) vs 24D Leech Shell-3 gain-shape quantizer (Turyn E8^3/Golay coset nearest-neighbor decoder).
2.0 bpw: scalar 2-bit Lloyd-Max (Z^d) vs 4D Hurwitz D4 vs 8D E8 (Conway-Sloane decoder, shells n=0..5, naive shell6 truncation vs Weyl-orbit balanced truncation).
Measure SQNR(dB), mean cosine similarity, decode latency, spherical harmonic bias |E[P4(hatw)]| (3D/4D) and |E[P8(hatw)]| (8D E8).
Falsification: if Leech shell3 1.0bpw fails to beat 1-bit scalar by >=+1.5dB SQNR, or Weyl-balanced E8 truncation fails to reduce |E[P8]| relative naive lexicographic truncation, record exact failure.

## Track 5 (Priority 5): Transfer-matrix benchmark of Berggren fractal filter Lambda_AC
Deliverables: experiments/round28_photonic_tmm.py, output_round28_photonic_tmm.txt
Background: deleting B gives asymmetric Cantor partition Lambda_AC with parabolic fixed points producing thick outer layers/nonlinear impedance chirp.
Protocol: implement exact 2x2 TMM for 1D multilayers normal incidence n_H=3.48 Si / n_L=1.45 SiO2, and acoustic stepped-impedance air-tube ratios A_L/A_H=4.0. Compare Lambda_AC generations N=2..5 against matched-thickness, matched-layer-count controls: control A symmetric middle-third Cantor stack; control B periodic quarter-wave Bragg mirror.
Quantify (i) total stop-band coverage fraction T(omega)<0.01, (ii) passband ripple variance, (iii) max defect-mode Q-factor inside B-gaps, (iv) transmission contrast of Branch-B Switch toggling B-gap index between n_H and n_L.
Export exact millimeter dimensions and predicted audio resonance/stop-band frequencies (Hz, c0=343 m/s) for 30cm N=2 3D-printable acoustic tube with layer fractions {1/5,1/20,1/12,1/6,1/10,1/15,1/3}.
Falsification: if Lambda_AC shows worse passband ripple and narrower multi-octave stop-band coverage than symmetric middle-third Cantor control at equal L_tot,N, report honestly without cherry-picking.

## Mandatory Audit & Verification Checklist
- Create/run experiments/round28_audit.py -> output_round28_audit.txt verifying every numerical claim, ratio, SQNR gain, TMM energy conservation R+T=1 to <1e-12.
- Lean: run lake build and scripts/check_axioms.lean in lean/berggren-zeta/: 0 sorrys, 0 errors, only standard axioms.
- Update ERRATA.md with falsified hypotheses/edge cases/numerical caveats; update README.md with Round 28 summary table.
