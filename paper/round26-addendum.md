# Round-26 addendum to the audited synthesis paper

**Date:** 2026-12-31. Results from `round26/*.md`; all files under `~/newmath`, `~/lean`
untouched. Corrected paper: `paper/pythagorean-trees-rational-scaling-audited-v25.tex`.

## 1. Latest-paper audit corrections

- Corollary 3.2 missing \(\zeta(2s)\): correct
  \[
  \zeta(s)=\frac{(1+2^{-s})(\zeta(2s)+2\zeta_{\mathcal T,\mathrm{quad}}(s))}
  {L(s,\chi_{-4})}.
  \]
- Spectral section: zeros of \(\mathcal Z_{\mathbb Z[i]}\) (and of \(k\)-scaled tree
  series) are zeros, not poles; raw full-lattice/scaled cosine transforms cannot produce
  \(\log X\) peaks at zeros. The corrected primitive-tree detector is finite-window only.
- Triangle areas give the parity-filtered \(B_2/C_2\) Witten quotient
  \(\xi_{B_2}(s)/[(1+2^{-2s})\zeta(4s)]\), not \(\mathfrak{su}(3)\); unscaled abscissa
  \(1/2\).
- \(D=5\): no two forests; one connected primitive solution graph. Class-labelled
  difference is
  \[
  \frac{2L(s,\chi_{-4})L(s,\chi_5)}
       {(1-2^{-s})(1+5^{-s})\zeta(2s)},
  \]
  finite at \(s=1\) but not entire (poles at zeros of \(\zeta(2s)\) and local poles on
  \(\mathrm{Re}s=0\)); \(\chi_g\) is the unramified genus/class Hecke character.
- \(\delta_{AC}\approx0.703\) unsupported; correct \(\delta_{AC}=0.8289509287\pm2e-9\)
  (see §3).
- Hurwitz/quadruple Waldspurger/BSD claims removed (see §2, §4).
- Complexity statement corrected to class-restricted collision-enumerator \(\sqrt N\)
  barrier; no factoring attack.

## 2. Frontier 1–4 new results

### Frontier 1: \(D=-23,\ h=3\) and the weight-one cusp form
With \(Q_1=x^2+xy+6y^2\), \(Q_2=2x^2+xy+3y^2\), \(Q_3=2x^2-xy+3y^2\):
\[
Z_{Q_1}-\tfrac12(Z_{Q_2}+Z_{Q_3})=2L(s,f_{23}),\qquad
Z_{Q_1}^{\mathrm{prim}}-\tfrac12(Z_{Q_2}^{\mathrm{prim}}+Z_{Q_3}^{\mathrm{prim}})
=\frac{2L(s,f_{23})}{\zeta(2s)},
\]
where \(f_{23}(\tau)=\eta(\tau)\eta(23\tau)\); also
\(Z_{Q_1}+Z_{Q_2}+Z_{Q_3}=2\zeta_K\). Verified with 0 mismatches through \(n=100000\);
the first primitive difference is at \(a(4)=0\) vs \(b(4)=-1\), exactly \(1/\zeta(2s)\).
No three forests/trees (automorphism graphs cycles/multi-parent nodes; ramified \(23|c\)
exception). Root number \(+1\), \(L(1/2)=0.174036326988\ne0\); first ten positive zeros
begin \(5.1156833288,7.1592622905,8.8813965737,\dots,18.0806617434\); completed
\(\Lambda(s)=\Lambda(1-s)\). Poles of \(2L/\zeta(2s)\) at half-scaled \(\zeta\) zeros
\(s=\rho/2\) (\(\mathrm{Re}=1/4\) under RH). Smoothed \(-F'/F\) peaks match all ten zeros
within 0.25; false \(t=0\) peak removed using \(-L'/L\).

### Frontier 2: harmonic \(3\)D quadruples and modular forms
For harmonic polynomials on \(\mathbb Z^3\), weight is \(k+3/2\) on \(\Gamma_0(4)\); \(k=2,3\)
vanish on full shells. The unique \(O_h\)-invariant harmonic \(H_4\) gives
\[
\theta_{H_4}=12f_{11/2},\qquad
C_{H_4}(s)=\frac{12L(g,s)}{L(s-4,\chi_{-4})},\qquad
C_{H_4}^{\mathrm{prim}}(s)=\frac{C_{H_4}(s)}{\zeta(s-4)},
\]
with \(f_{11/2}\) spanning the 1-dimensional \(S_{11/2}(\Gamma_0(4))\) and \(g\) the unique
weight-10 level-2 newform. Shimura lift weight \(2k+2\), never 2 for \(k>0\); no weight-2
newform/elliptic/BSD link. Only \(k=0\) gives weight-2 \(\theta_3^3\), which is Eisenstein.

### Frontier 3: Ruelle resonances and submonoid phase diagram
Exact \(\delta_{AC}=0.8289509287\pm2\times10^{-9}\) (refutes 0.703). Maps
\(F_A=1/(2-u)\), \(F_B=1/(2+u)\), \(F_C=u/(1+2u)\);
\(c(w)=4(1+u_w^2)/|F_w'(1/2)|\) verified on 8190 words length ≤12 (residual
\(8.9e-16\)). Phase diagram:
\(\delta(AB)=\delta(BC)=0.7194980248\);
\(\delta(AC,\text{no }CC)=\delta(AC,\text{no }AA)=0.6717113045\);
\(\delta(AB,\text{no }BB)=0.6695182302\);
\(\delta(AC,\max A\text{-run }1/2/3)=0.6717113/0.7207287/0.7447905\);
full ABC \(\delta=1\). All proper constrained submonoids have \(\delta<1\), hence no pole
at \(s=1\). Resonances incl. \(\{A,C\}\) roots \(0.31530170+13.98775649i\), real
secondary \(0.37229157\), tentative \(0.4676+25.0023i\); \(\{A,B\}/\{B,C\}\) agree,
rightmost secondary in \(\mathrm{Im}\le30\) \(0.43856391+24.02424395i\), finite-window gap
\(0.28093411\). Full ABC pole \(s=1\) exact; collocation pollution/unresolved ABC
secondary documented.

### Frontier 4: E8, Leech, Ramanujan Δ, octonions
Verified \(\theta_{E_8}=E_4\), \(Z_{E_8}=240\zeta(s)\zeta(s-3)\),
\(Z_{E_8}^{\mathrm{prim}}=240\zeta(s)\zeta(s-3)/\zeta(2s)\),
\(r_{\mathrm{prim}}(n)=240n^3\prod_{p\mid n}(1+p^{-3})\) through \(n\le300\).
Classical \(\theta_{\Lambda_{24}}=E_4^3-720\Delta\); \(\tau(n)\) recovered through
\(n\le300\), first \(1,-24,252,-1472,\dots\); Deligne bounds checked. Primitive
difference
\[
Q(s)=Z_{\Lambda}^{\mathrm{prim}}-Z_{E_8^3}^{\mathrm{prim}}
=-720\,\frac{L(\Delta,s)}{\zeta(2s)}
\]
coefficient-checked through \(n\le300\); no main pole; scaled ζ poles at \(\mathrm{Re}=1/4\);
Δ zeros at \(\mathrm{Re}=6\) unnormalized. Octonion ladder corrected: Hurwitz \(\to D_4\);
\(E_8\) via \(\mathcal H^2\) congruence/integral octonions; no associative maximal order or
separate octonion zeta. Identities classical; primitive-difference packaging new.

## 3. Frontier 5: Lean parabolic submonoid theorem
- New `lean/berggren-zeta/BerggrenZeta/ParabolicSubmonoid.lean` (2134 lines) defines
  `A=[[2,-1],[1,0]]`, `C=[[1,2],[0,1]]`, word state `(m_w,n_w)=M_w(2,1)`, height
  `c(w)=m_w^2+n_w^2`, and proves
  ```lean
  theorem BerggrenZeta.Parabolic.parabolic_height_summable :
    Summable (fun w : List Bool => (height w) ^ (-(49/50 : ℝ)))
  ```
  via run-length decomposition, rational run-height bounds, a 28-block `norm_num` table,
  dyadic Cauchy-condensation tails, and a summable run-pair majorant. No
  `sorry`/`admit`/`native_decide`/new axioms.
- `TwinForestD5.lean` (112 lines) formalizes the finite `ZMod 2` Fourier identity and a
  split local-coefficient identity; it does not assert the false two-forest analytic
  theorem.
- `berggren-zeta` build exit 0 (8038 jobs), standard axioms only. `BoundaryCorrection`
  is coefficient-level only; `PerronKernel` is algebraic bound only (no analytic Perron,
  residue π, zero resonances, or Mellin decay); `GlnArtin` existential/conditional.
