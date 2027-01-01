# Round-27 addendum: audit and Investigation 1–5 outcomes

**Date:** 2026-12-31. All files under `~/newmath`; `~/lean` untouched. Corrected paper:
`paper/pythagorean-trees-rational-scaling-audited-v26.tex` (503 lines).

## 1. Paper/plan corrections

- \(D=23\): \(\frac12(Z_{Q_1}-Z_{Q_2})=L(s,f_{23})\) is correct, but no forests; raw
  cosine sums give **dips** (not peaks); smoothed \(-L'/L\) gives peaks; primitive series
  `/ζ(2s)` has poles at \(\rho/2\).
- Harmonic quadruples: \(P_4=H_4/2\), \(\theta_{P_4}=6f_{11/2}\); no lower-weight cusp
  unlocking (\(S_{5/2}=S_{7/2}=0\)); Shimura weights \(2k+2\); no elliptic/Waldspurger/BSD
  link.
- Ruelle: \(\delta_{AC}=0.8289509287\pm2\times10^{-9}\), not 0.703; spectral gap is
  numerical only; \(\langle A,B,C\rangle\) orientation-preserving subgroup is
  \(\mathrm{PSL}_2(\mathbb Z)\), not \(\Gamma_0(4)\).
- E8/octonion wording: no associative maximal order/octonion zeta; Leech primitive
  quotient has \(1/\zeta(2s)\) poles, not entire.
- Lean scope corrected: `ParabolicSubmonoid` proves summability at `19/20` (Round27
  improved from 49/50), not sharp \(\delta\); `TwinForestD5` finite \(\mathbb Z/2\) algebra
  only; `BoundaryCorrection` coefficient-level; `PerronKernel` algebraic bound only;
  `GlnArtin` existential/conditional; `RootSystemHeightZeta` errata remain.
- Plan: wrong bracket `0.68<δ<0.72`; BGS misapplied; quadruple/Tunnell mismatch; Maass
  \(r_2\) wrong.

## 2. Investigation 1 — \(D=23,31,47\)

- \(a_{23}(n)=\frac12(r_{Q_1}-r_{Q_2})=\eta(\tau)\eta(23\tau)\) coefficients for all
  \(n\le10^6\); primitive counts match \(L(f_{23})/\zeta(2s)\). First 15 zeros via PARI;
  \(L(1/2)=0.174036326987934\). Raw Gaussian-smoothed cosine sums give **dips**; minima
  resolve all 15 zeros with max offset \(0.00410\) (X=1e4), \(0.00026\) (1e5),
  \(0.00002\) (1e6); sign-shuffle null 0/1000; Rayleigh p \(4.7e-9\)–\(2.94e-6\)
  (worst z=5.05). Proper \(-L'/L\) weighting gives peaks 15/15 at X=1e4/1e5, but offsets
  \(0.302,0.145,0.0535\) fail strict `<0.05` at 1e5 and fixed-frequency heights are
  z≈0.35–1.04, not 5σ. Pole-free raw advantage real (D=23 raw tends `0.174`; Gaussian grows
  \(X^{1/2}\), tree \(X^{3/4}\)), but no automatic peaks.
- \(D=47\), \(h=5\), \(\mathrm{Cl}=C_5\): five forms collapse to 3 norm-distinct
  \(A_0,A_1,A_2\); exact
  \[
  L_1=A_0/2+\cos(2\pi/5)A_1+\cos(4\pi/5)A_2,\quad
  L_2=A_0/2+\cos(4\pi/5)A_1+\cos(2\pi/5)A_2,
  \]
  with primitive `/ζ(2s)`; s=1 residues cancel; coefficients match LMFDB orbit
  `47.1.b.a` all 2000 terms max error 0 (one 2D orbit over \(\mathbb Q(\sqrt5)\), two
  embeddings). First 15 zeros computed; central values
  \(L_1(1/2)=0.247742642522895\), \(L_2(1/2)=0.359728385187674\). Primitive
  \(a^2+47b^2=c^2\) solutions c≤500 (45: 22 odd,23 even) are two principal square
  parametrizations; no h=5 forest.
- \(D=31\), \(h=3\), \(\mathrm{Cl}=C_3\): \(\frac12(\theta_{Q_0}-\theta_{Q_1})\) matches
  newform `31.1.b.a` for n≤2000 (0 mismatches), \(L(1/2)=0.217749473689204\); first 15
  zeros computed. \(\eta(\tau)\eta(31\tau)\) is not the level-31 form because
  \(1+31=32\) not divisible by 24.

## 3. Investigation 2 — congruence/Ruelle

- \(\Gamma_\theta=\langle A,C\rangle\) is an index-3 lattice containing \(\Gamma(2)\),
  not thin; mod odd p reductions generate SL2(Fp) (checked p=3..19). BGS thin-group
  super-approximation misapplied; no reduction of u; only skew-product cocycle operator.
- Phase diagram: \(\delta_{AB}=\delta_{BC}=0.7194980248\);
  \(\delta(\text{no }AA/CC)=0.6717113045\); \(\delta(\text{no }BB)=0.6695182303\);
  max A-run R=1..8 monotone \(0.6717113\to0.7857583\); no-AC exact abscissa 1/2; full
  binary no-\(B^2\) \(\delta=0.9784356645\). Proper constrained submonoids δ<1.
- Twisted experiments Steinberg+principal chars p=5..19 (cuspidal/Weil not constructed):
  \(\rho_\rho(\delta_{AC})\approx0.217–0.265\), thresholds \(0.596–0.658\), complex zero
  Re≈0.60–0.65, gaps \(0.17–0.23\); no trend to δ; not a proof.
- Lean bracket false; actual δ≈0.82895, Lean upper bound 19/20.

## 4. Investigation 3 — Tunnell/BSD

- Tunnell theorem verified: odd \(2A_n=B_n\), even \(2C_n=D_n\); weight-3/2 cusp combos.
  All 1215 squarefree \(n\le2000\): Tunnell matches analytic rank≥1 with 0 mismatches;
  rank dist 496/612/106/1; algebraic `ellrank` checked n≤600 no rank≥1 mismatch (8
  rank0 2-descent gaps). Waldspurger/Tunnell normalization \(4.4e-16\); Shimura lift odd
  Tunnell form = \(-2\) times level-32 newform \(E_1:y^2=x^3-x\).
- Quadruple-shell BSD claim falsified: 55 harmonic/character/octant sums d≤200; 37 vanish,
  all 18 nonzero candidates ≥64 mismatches of 122 squarefree d. Counterexample: full
  \(\chi_8(x)\) twist 0 at rank0 n=2, \(-10\) at rank1 n=5, \(82\) at rank2 n=41.
- No relation Tunnell theta vs \(\theta_{\mathbb Z^3}\)/dilations (rank7/7).

## 5. Investigation 4 — 8D \(E_8\) harmonic

Explicit \(W(E_8)\)-invariant degree-8 harmonic
\[
P_8(v)=\sum_{r\in R}(r\cdot v)^8-30(v\cdot v)^4
=\tfrac{45}{2}p_2^4-210p_2^2p_4+210p_4^2+336p_2p_6-360p_8+20160e_8,
\]
\(\nabla^2P_8=0\), unique up to scale, \(P_8(r)=144\) on roots. Exact shell sums
\[
c_{P_8}(n)=\sum_{(v,v)=2n}P_8(v)=34560\,\tau(n),\qquad
\theta_{E_8,P_8}=34560\,\Delta
\]
verified exactly n≤60, direct coordinate enumeration n≤15 (3,721,680 vectors) agrees,
matching Round26 \(c_{P_8}(n)=48(\theta_{E_8^3}(n)-\theta_{\Lambda_{24}}(n))\).
Classical prior art (Venkov–de la Harpe–Pache, Pache, Bannai–Miezaki); explicit
root-power-sum formula/normalization new packaging.

## 6. Investigation 5 — Selberg/Maass

- \(r_1\approx3.7033\) correct Γ0(4) odd; \(r_2\approx5.1386\) wrong; next listed
  `5.4173348`, first even newform `5.8793541`.
- \(\langle A,C\rangle=\Gamma_\theta\) index3 conjugate Γ0(2), not Γ0(4);
  \(\langle A,B,C\rangle=\Gamma_\theta\rtimes\langle B\rangle\) in PGL2; Γ0(4)≅Γ(2) only
  index2 in orientation-preserving part.
- Correct length for det−1 words is \(2\mathrm{asinh}(|\mathrm{tr}|/2)\), not
  arccosh; B gives 0/0 under plan formula. Monoid multiplicities don't match conjugacy
  classes; enumerated cosine transform 648,224 primitive words length≤15 trace≤1e4 has
  no peaks at true Γ0(4) eigenvalues. PSL2Z trace formula reproduced to 1e-10; Γ0(4)
  scattering functional equation verified; raw sum misses k≥1, area, constant,
  scattering/continuous/parity sectors.

## 7. Lean Round 27

- `CubicForestD23.lean` (322 lines): Q1,Q2,Q3; `Q2(x,y)=Q3(x,-y)`;
  `repCount Q2=repCount Q3` and primitive; formal zeta equality; signed coefficient equals
  twice L coefficient/twice class character; C3 character orthogonality; analytic gap
  documented.
- `ParabolicSubmonoid.lean` improved 49/50 → 19/20 via 51-block certificate over
  1..1023, cutoff1024, dyadic tails (`parabolic_height_summable`); old theorem kept.
  False `0.68<δ<0.72` not formalized; no sharp lower bound.
- Build exit 0 (8039 jobs); standard axioms; no sorry/admit/native_decide/new axioms.
