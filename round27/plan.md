# Round 27+ Research Plan (provided by user, to be audited)

Four-stage loop: Observation, Falsifiable Hypothesis, Controlled Experiment (Python), Formal Certification (Lean 4).

Investigation 1: Non-Abelian Zero Statistics & Higher-Order Galois Forests (D=23,31,47).
- 1A: Mellin-cosine detector on a23(n)=1/2(r_Q1-r_Q2) without residue subtraction resolves first 15 zeros of L(s,f23) to |Δγ|<0.05 at X=1e5, higher SNR than Gaussian tree at same cutoff.
- 1B: K=Q(√-47), h(-47)=5, Galois D5 order10; two real linear combos of three norm-distinct forest classes Z_Q1,Z_Q2,Z_Q3 weighted cos(2π/5), cos(4π/5) cancel s=1 and isolate two conjugate nonabelian weight1 cusp forms in S1(Γ0(47),χ_-47).
- Protocol round27_nonabelian_zeros.py: Gaussian cutoff e^{-n/X}, X=1e4..1e6, compare LMFDB zeros levels23,31,47. Null control sign shuffles; 5σ peaks. Falsification if O(X^α) drift α>0.1 or fails separate consecutive zeros.
- Lean CubicForestD23.lean: prove Z_Q2=Z_Q3 and algebraic cancellation of s=1 pole in Z_Q1-Z_Q2.

Investigation 2: Thin-Group Super-Approximation & Congruence Spectral Gaps on {A,C}*.
- 2A: reducing M_A,M_C mod p≥5 gives congruence transfer operator L_{s,p} on [0,1]×SL2(Fp); BGS implies new resonances stay bounded away from δ_AC by uniform ε0>0 independent of p.
- 2B: forbidden-word submonoids ordering of δ/gap; parabolic-only {A,C}* largest relative gap-to-dimension ratio.
- Protocol round27_congruence_ruelle.py: Chebyshev collocation twisted L_{s,ρ} by irreducible reps SL2(Fp), p=5,7,11,13,17,19; track leading real resonance σ1(p); falsify if δ-σ1(p)->0.
- Lean: extend ParabolicSubmonoid to two-sided bracket 0.68<δ_AC<0.72 using interval arithmetic. (NOTE: likely wrong; true δ_AC≈0.82895 from Round26.)

Investigation 3: Tunnell's Theorem & BSD Rank Prediction via 3D Quadruple Harmonics.
- Hypothesis 3: quadratic character twists χ(a,b,c) and octant restrictions on 3D quadruple shells a²+b²+c²=d² (and forms 2x²+y²+8z² vs 2x²+y²+32z²) vanish iff congruent-number curve E_n: y²=x³−n²x has analytic rank≥1 (Tunnell/BSD).
- Protocol round27_bsd_quadruples.py: character-twisted degree k=1,2 spherical harmonic shell sums and Tunnell ternary form differences for square-free n≤2000; compare known ranks; falsify if mismatch (outside Sha square edge cases).

Investigation 4: Direct 8D Extraction of Ramanujan Δ via W(E8)-Invariant Harmonics.
- Hypothesis 4: W(E8) degrees {2,8,12,14,18,20,24,30}; lowest nonconstant W(E8)-invariant spherical harmonic P8 on R^8 degree k=8; sums over E8 shells half-norm n lie in S_{4+8}(SL2(Z))=S12=CΔ, directly giving τ(n) in 8D without Leech.
- Falsification: c_{P8}(n)/c_{P8}(1) for n=1..5 must match 1,-24,252,-1472,4830.

Investigation 5: Algorithmic Boundary — Rational Scale Principle on Maass Cusp Forms.
- Hypothesis 5: weight norm sum by angular harmonics e^{4ikθ} isolates holomorphic CM; correlating hyperbolic geodesic lengths along closed periodic Berggren words (B, AB, ABC) via Selberg trace formula produces peaks at exact Maass eigenvalues r1≈3.7033, r2≈5.1386 on Γ0(4)\H².
- Protocol round27_selberg_maass.py: enumerate primitive periodic words w in {A,B,C}* up to trace≤1e4; lengths l(w)=2 arccosh(1/2|tr M_w|); Selberg cosine transform Σ l0(w)/(2sinh(l/2)) cos(r l). Compare LMFDB Maass eigenvalues Γ0(4). Falsify if peaks only continuous-spectrum Eisenstein shifts / miss conjugacy classes.
