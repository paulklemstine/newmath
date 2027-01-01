# Round 22 — General Bruhat–Tits/flag-variety height zetas, exact cusp tails, primitive non-cancellation

**Date:** 2026-12-30. **Scope:** read-only `~/lean/Catalog` and `/tmp/opencode/formal-papers`; all new work under `~/newmath`. **Script:** `experiments/pythagorean_zeta_round22_pgl_general.py`; **output:** `experiments/output_round22_pgl_general.txt` (exit 0). **Paper:** `paper/pgl-height-zeta-rational-scale.md`. No file under `~/lean` was touched.

## 0. Verdict box

1. **Exact general setting identified.** Round-21 `F_d(w)` is the type-\(A_{d-1}\) case of the adjoint Bruhat–Tits/bundle mass generating function
   \[
   Z_{G,\omega}(s)=\sum_{\lambda\in X_*^+}\frac{q^{s\langle\omega,\lambda\rangle}}{|\mathrm{Aut}(E_\lambda)|},
   \qquad \lambda=\sum_{i=1}^r g_i\varpi_i^\vee,\ g_i\ge0,
   \]
   for a split reductive adjoint group \(G\), strictly dominant weight \(\omega\), and \(E_\lambda\) the split \(G\)-bundle on \(\mathbb P^1\) (standard quotient of the Bruhat–Tits building of \(G(\mathbb F_q((t^{-1})))\)). Round-21 F_d is the GL-normalised mass; the adjoint/PGL-normalised function is \((q-1)F_d\).
2. **New root-system face theorem.** With \(N=|\Phi^+|\), \(H_i=\langle2\rho,\varpi_i^\vee\rangle=\sum_{\alpha>0}m_i(\alpha)\), \(c_i=\langle\omega,\varpi_i^\vee\rangle\), \(I(\lambda)=\{i:g_i=0\}\), \(N_I=|\Phi_I^+|\), and \(L_I\) the Levi subgroup,
   \[
   \frac1{|\mathrm{Aut}(E_\lambda)|}=\frac{q^{-N-B(\lambda)+N_I}}{|L_I(\mathbb F_q)|},\qquad B(\lambda)=\sum_i H_ig_i,
   \]
   \[
   Z_{G,\omega}(s)=\sum_{I\subseteq\{1,\ldots,r\}}\frac{q^{-N+N_I}}{|L_I(\mathbb F_q)|}
   \prod_{i\notin I}\frac{q^{sc_i-H_i}}{1-q^{sc_i-H_i}}.
   \]
   This is a finite rational function of \(w=q^{s/D}\) (D clears denominators of c_i), converges exactly for \(\Re s<\sigma=\min_i H_i/c_i\), and was verified against direct coweight enumeration for \(A_2,A_3,G_2,C_2,B_2\).
3. **All-rank A recovery and new explicit formulas.** For \(A_{d-1}\) with \(\omega_1\) or its dual, the face sum collapses to \(F_d(w)\) (symbolically checked \(d\le6\)); the non-minuscule \(A_3,\omega_2\) produces a repeated factor \((q^3-w)^2\) and quadratic numerator. New explicit rational formulas were computed for \(C_2\) (\(\omega_1,\omega_2\)), \(B_2\) (swapped), \(D_4\) (all three triality-equivalent minuscule weights equal), \(B_3,\omega_3\), \(C_3,\omega_1\), and \(G_2\) (\(\omega_1,\omega_2\)). Abscissa depends on weight in \(G_2\): \(\sigma=3\) for \(\omega_1\), \(\sigma=2\) for \(\omega_2\); in type A all fundamental weights have \(\sigma=h=d\), but non-minuscule weights change pole multiplicity/period. Rank \(r\) controls \(2^r\) Levi strata; parabolic weight controls numerator, multiplicities, period, and possibly \(\sigma\).
4. **Exact general cusp-tail identity.** If \(F(w)=\sum_\alpha\sum_{j=1}^{m_\alpha}C_{\alpha,j}(1-w/\alpha)^{-j}\) is the partial-fraction decomposition and \(N(T)=\lfloor D\log_q T\rfloor\), then
   \[
   M_{G,\omega}(T)=\sum_{n>N(T)}[w^n]F=\sum_{\alpha,j}C_{\alpha,j}\alpha^{-N(T)}R_j(N(T),\alpha),
   \]
   with \(R_1=(\alpha-1)^{-1}\) and \(R_j\) an explicit polynomial in \(N\). This is finite quasi-periodic in \(\log_q T\). For a simple positive real rightmost pole \(\alpha_0=q^{\sigma/D}\),
   \[
   \liminf T^\sigma M=A,\quad \limsup T^\sigma M=Aq^{\sigma/D},\quad
   \langle T^\sigma M\rangle=-\frac{\mathrm{Res}_{s=\sigma}Z}{\sigma},
   \]
   extending Round-21 Theorem 2; multiple/rightmost complex roots (e.g. \(C_2,\omega_1\), \(G_2,\omega_2\)) give explicit finite trigonometric/quasi-periodic leading factors.
5. **Primitive scaled zeros and non-cancellation.** For \(Z^{\mathrm{prim}}=Z_{G,\omega}/\zeta(\sigma s)\), every nontrivial zeta zero \(\rho\) with \(Z_{G,\omega}(\rho/\sigma)\neq0\) gives a pole at \(\rho/\sigma\) with residue \(Z_{G,\omega}(\rho/\sigma)/(\sigma\zeta'(\rho))\). For \(A_{d-1}\) with \(\omega_1\) or \(\omega_{d-1}\) the proof is structural: numerator zeros lie on \(|w|=1\) and denominator poles at \(|w|\ge q\), while \(w=q^{\rho/d^2}\) has \(1<|w|<q^{1/d^2}\). For other minuscule weights (including the non-simple \(A_3,\omega_2\), where the numerator roots are negative with moduli \(0.469,8.53\)) the same modulus/root check verifies \(C_2,B_2,D_4,B_3,C_3\) and \(A_3,\omega_2\). **Honest \(G_2\) caveat:** numerator roots enter the annulus \(1<|w|<q^{1/(D\sigma)}\) (moduli 1.016 at q=2 for \(\omega_1\); 1.00035 and 1.0315 for \(\omega_2\)); values at tested scaled zeros are nonzero numerically, but no structural proof is available.
6. **ReciprocalZeroHarmonics and Selberg comparison.** Scaled pair identity \(1/((1/2+it)/\sigma)+1/((1/2-it)/\sigma)=\sigma/(1/4+t^2)\) holds for arbitrary rational \(\sigma\) (checked \(3/2,4/3,3,4,6\)); Catalog `criticalZero_pair_inv`, `windowSum_pairedOrdinates_eq_zero_iff`, Vieta chords, and the vertical-lattice \(\coth\) identity extend. `formal-papers` compact-surface Selberg zeta is entire (no cusps, no cusp tail); noncompact `PSL(2,Z)` scattering/Mayer poles are irregular \(1/2\pm ir_j/d\), giving almost-periodic tails and cancellation of \(\zeta\) zeros by \(\zeta(2ds)\), unlike the exact periodic/quasi-periodic rational PGL/root-system tails.

## 1. Detailed results and checks

### 1.1 General face theorem derivation
For \(\lambda=\sum g_i\varpi_i^\vee\), \(\mathrm{Ad}(E_\lambda)\) decomposes into Cartan \(\mathcal O^{\oplus r}\) and root line bundles \(\mathcal O(\langle\alpha,\lambda\rangle)\). Hence
\[
h^0(\mathrm{ad}\,E_\lambda)=r+N+B(\lambda)+N_I,\qquad \dim L_I=r+2N_I,
\]
so the unipotent dimension is \(N+B-N_I\). The reductive quotient of \(\mathrm{Aut}(E_\lambda)\) is \(Z_G(\lambda)=L_I\), with split order \((q-1)^{r-|I|}q^{N_I}\prod_j(q^{d_j(I)}-1)\). Lang's theorem gives (2.3). Decomposing \(\mathbb Z_{\ge0}^r\) by exact zero sets \(I\) and summing geometric series gives (2.4). This proof uses only split root data and standard building/bundle facts; it is not formalized in Lean.

The A-case collapse to \(F_d\) is a telescoping over faces; it matches `Catalog.Algebra.PGLQuotient.twZMass_succ` (used in Round 21) and was checked symbolically for \(d=2,\ldots,6\). The normalization identity is \(Z_{A_{d-1},\omega_1}^{\mathrm{ad}}=(q-1)F_d^{\mathrm{GL}}\) (verified at \(q=3\): PGL mass doubles).

### 1.2 Examples (q=2 unless noted)
* \(C_2,\omega_1\): \(D=2,\sigma=3\); denominator \((q-1)^2(q+1)^2(q^2+1)(q^3-w^2)(q^4-w)\); real poles \(s=3\) (Res \(-0.049418668\), log-average \(-\mathrm{Res}/3=0.0164728894\)) and \(s=8\); conjugate lattice at \(s=3+2\pi i m/\log q\).
* \(C_2,\omega_2\): \(D=1,\sigma=3\); denominator \((q-1)^2(q+1)^2(q^2+1)(q^3-w)(q^4-w)\); numerator \(w^2+(q^3+2q^2+2q+1)w+q^3\); Res\(_3=-0.120224587\), Res\(_4=0.150280733\), log-average \(0.0400748622\). Exact tail vs direct rank-two enumeration matched to \(10^{-25}\).
* \(G_2,\omega_1\): \(D=1,\sigma=3\); poles \(w=\pm q^3,q^{10}\) (i.e. \(s=3+\pi ik/\log q\) and \(10+2\pi im/\log q\)); Res\(_3=-0.003845767\), \(\mathrm{Res}_{3+\pi i/\log2}=-0.003669646\).
* \(G_2,\omega_2\): \(D=1,\sigma=2\); rightmost line \(w=q^2\mu_3\) (three poles on Re\(s=2\), spacing \(2\pi/(3\log q)\)); Res\(_2=-0.002623949\), plus complex residues at \(s=2\pm2.445i\) (q=2), average from real pole only \(-\mathrm{Res}_2/2=0.001311975\).
* \(D_4,\omega_1,\omega_3,\omega_4\): \(D=2,\sigma=6\); denominator factors gives simple poles at \(s=6,10\) and double pole at \(s=12\); numerator factors \((q^3+w)(w+1)(w^2+(q^5+2q^4+2q^3+2q^2+2q+1)w+q^5)\), all roots negative with moduli \(1,q^3,<1,>q^5\).
* \(B_3,\omega_3\): \(D=2,\sigma=4\); rightmost \(w\in q^2\mu_3\) (three poles Re\(s=4\)), Res\(_4=-0.000143125\). \(C_3,\omega_1\): \(D=2,\sigma=5\); rightmost \(w=\pm q^{5/2}\) (poles at \(s=5+2\pi im/\log q\)), Res\(_5=-0.000211787\).

### 1.3 GL/SL and parabolic quotients
For \(\mathrm{GL}_d\), central translations leave mass/height invariant, so infinite central sums diverge; fixing determinant degree \(m\) selects the congruence class \(\sum_{k}(k+1)g_k\equiv m\pmod d\), and the SL sublattice selects \(d\mid\sum_k(k+1)g_k\). Both are finite root-of-unity filters of a two-variable rational face series, remain rational, and retain abscissa \(d\). For \(d=3,q=2\), heightExp\(\le8\) vertex counts across the three mod-3 classes are \(7,10,8\), with masses \(0.0156875,0.0158265,0.0157801\). Parabolic weights (e.g. \(A_3,\omega_2\)) are covered directly by the face theorem and exhibit repeated pole factors and different periods while keeping the same type-A abscissa.

### 1.4 Numerical checks summary
* Face formula vs closed \(F_d\) for \(A_{d-1}\), \(d\le6\): exact symbolic equality; dual weight equality.
* Face formula vs direct coweight sum at \(q=2,w=0.5\): \(A_2\) diff \(3.4\times10^{-9}\) (truncation), \(A_3\omega_2\) \(5.9\times10^{-13}\), \(C_2\omega_1\) \(4.3\times10^{-14}\), \(B_2\omega_1\) \(5.7\times10^{-12}\), \(G_2\omega_1\) \(2.8\times10^{-22}\).
* PGL coefficient formula \(A_d(N)\) vs direct vertex enumeration for \(d=2,3,4\) and \(N\le5\): exact to rounding; \(A_d(0)=1/|\mathrm{GL}_d(q)|\); vertex mass matches Catalog `vertexVolume_general_rank`; PGL/GL factor \(q-1\) checked at \(q=3\).
* PGL exact cusp tail vs coefficient tail for \(d=2,3,4\), \(q=2,3\): max error \(<10^{-51}\); constants agree with \(-{\rm Res}/d\) and liminf/limsup.
* C2 partial-fraction tail exact formula vs direct enumeration: errors \(<10^{-25}\) (q=2) and \(<10^{-40}\) (q=3).
* Primitive values \(Z(\rho_j/\sigma)\) nonzero for first three zeta zeros in all PGL \(d=2,3,4\), \(q=2,3\) and all listed root systems; root-annulus check flags \(G_2\) as the only tested case with numerator roots inside the annulus.
* ReciprocalZeroHarmonics pair identity errors \(<10^{-52}\); Selberg/Maass constants \(Z_S'(1)=4.258578701325428\), \(R_1=0.3862636297730653\), \(\mathrm{Res}_{1/2}Z_S=-1.88760427334141\).

## 2. Provenance and honest status

* **Catalog provenance:** `Algebra/PGLQuotient/{VertexModel,TwistedWeight,HeightZetaRankTwo,HeightZetaGeneral,CuspTail,HeightThreshold,VertexVolumeGeneral}.lean`; `Algebra/ReciprocalZeroHarmonics/{Core,Rationality,Convergence,WindowDichotomy}.lean`; `Algebra/SublevelZeroEqDivisors.lean` (only trivial divisor identity, not used); `Applications/SelbergCensus/*` (finite countability only, not analytic Selberg theory). Statements were extracted from source; no Lean file was built or modified.
* **formal-papers provenance:** `PaperLib/NumberTheory/LSeries/SelbergZeta/AnalyticContinuation.lean` (`selbergZeta_entire_continuation_and_functionalEquation`), `OrbitCounting.lean` (`summable_primitiveGeodesic_norm_rpow_neg_of_isCocompactTorsionFree`), `LanglandsTrace/SelbergScattering.lean` (`IsCofiniteOneCuspGroup`, `IsEisensteinScatteringDet`, `scatteringZeroCount`) — read-only.
* **Proved/derived algebraically (paper, not Lean-formalized):** face theorem (2.3)–(2.5), convergence abscissa, all explicit rational formulas, partial-fraction tail identity (3.5), residue/log-average identities, A-case closed form and structural non-cancellation for A-minuscule, C2 quadratic root bound.
* **Verified finite/numerically but not proved uniformly:** root-annulus exclusion and non-cancellation for \(C_2,\omega_1\), \(B_3,\omega_3\), \(C_3,\omega_1\), \(D_4\); all \(G_2\) non-cancellation (only numerical, roots obstruct modulus proof); GL/SL filter explicit closed form; residue series numerical checks.
* **Conditional:** smoothed/unweighted primitive explicit formula requires vertical-growth/residue-convergence and RH/zero-density inputs; no zero-free region, simplicity or zero location is claimed. Selberg/Maass comparison uses standard Selberg divisor/Mayer values from Rounds 14–19 (not reproved here).
* **Prior art:** Hong–Kwon arXiv:2607.28433 (PGL_d vertex volume, threshold, tail, rational cone formula, explicit d=3,4,5; explicitly leaves periodic refinement open); Braverman–Kazhdan arXiv:2312.07138 (bundles on P^1/Hecke); Peyre and Franke–Manin–Tschinkel (flag-variety Manin height zeta, different counting object); Deitmar–Kang and Kang–Li (building geometric zeta); Bass (tree-lattice Ihara). Our generality beyond A, exact finite face formula, exact cusp-tail quasi-periodicity, and primitive non-cancellation classification appear new relative to these.

## 3. Extended formulas and numerical tables

### 3.1 General face theorem in explicit coordinates
For \(\Phi=A_{d-1}\) with \(\omega=\omega_1\): \(r=d-1\), \(N=d(d-1)/2\), \(H_k=(k+1)(d-1-k)\), \(c_k=(d-1-k)/d\), so \(D=d\), \(p_k=d-1-k\), and \(\sigma=\min_k d(k+1)=d\). The face sum over subsets \(I\subset\{0,\ldots,d-2\}\) has Levi orders
\[
|L_I(\mathbb F_q)|=(q-1)^{r-|I|}q^{N_I}\prod_{\text{components }A_m\subset I}\prod_{j=1}^m(q^{j+1}-1),
\]
and collapses to \(F_d^{\mathrm{ad}}(w)=(q-1)F_d^{\mathrm{GL}}(w)\) with
\[
F_d^{\mathrm{GL}}(w)=\frac{1+w+\cdots+w^{d-1}}{\prod_{j=1}^d(q^j-1)\prod_{j=1}^{d-1}(q^j-w)}.
\]
For \(C_2\) (\(r=2,N=4,H=(3,4)\)), the four faces \(I=\varnothing,\{1\},\{2\},\{1,2\}\) have \(N_I=0,1,1,4\) and Levi orders \((q-1)^2, q(q-1)(q+1), q(q-1)(q+1), q^4(q^2-1)(q^4-1)\); summing them at \(q=2\) reproduces the two formulas in the paper. For \(G_2\) (\(r=2,N=6,H=(6,10)\), Weyl degrees \(2,6\)), the four faces similarly give (2.10) of the paper. This explicit face structure is the root-system replacement for the row-peeling recursion of `PGLQuotient/TwistedWeight.lean`.

### 3.2 Exact cusp-tail identities in closed form
Writing \(F(w)=\sum_\alpha\sum_{j=1}^{m_\alpha}C_{\alpha,j}(1-w/\alpha)^{-j}\), the coefficients are
\[
a_n=\sum_{\alpha,j}C_{\alpha,j}\binom{n+j-1}{j-1}\alpha^{-n}\quad(n>\deg Q),
\]
and the tail \(M(T)=\sum_{n>N(T)}a_n\) has
\[
R_1(N,\alpha)=\frac{1}{\alpha-1},\qquad
R_2(N,\alpha)=\frac{(N+2)\alpha-(N+1)}{(\alpha-1)^2},
\]
with \(R_j\) generally a degree-\((j-1)\) polynomial in \(N\) times \((\alpha-1)^{-j}\). For \(A_{d-1}\), all poles are simple at \(\alpha=q^k\) and
\[
M_d(T)=\sum_{k=1}^{d-1}\frac{c_k}{q^k(q^k-1)}T^{-kd}q^{k\{d\log_q T\}}.
\]
For \(C_2,\omega_2\) (\(q=2\)) the partial-fraction coefficients give the exact two-pole identity
\[
M_{C_2,\omega_2}(T)=\frac{C_8\,8^{-N}}{7}+\frac{C_{16}\,16^{-N}}{15},\qquad N=\lfloor\log_2 T\rfloor,
\]
with \(C_8/(8-1)=0.0119047619\) and \(C_{16}/(16-1)=-0.0069444444\). Its leading \(T^{-3}\) term is \(0.0119047619\,q^{3\{\log_q T\}}\cdot T^{-3}\) (since \(D=1\)), so liminf \(=0.0119047619\), limsup \(=8\times\) that, and log-average \(=(q^3-1)/(3\log q)\times0.0119047619=0.0400748622=-\mathrm{Res}_3/3\), matching the script. For \(C_2,\omega_1\), the leading poles \(\alpha=\pm q^{3/2}\) give an alternating \((-1)^N\) factor in addition to the fractional part \(\{2\log_q T\}\); the log-average still uses only the real pole \(s=3\).

### 3.3 Primitive non-cancellation table
At the first three nontrivial zeta zeros \(\rho_j=1/2+i\gamma_j\), \(q=2\):
* PGL/A: \(|Z_{\mathrm{adj}}(\rho_1/d)|\) for \(d=2,3,4\) are \(0.0814406,0.0147878,0.0003396\); all \(Z(\rho_j/d)\neq0\) by the proved modulus argument.
* \(C_2,\omega_1\): \(|Z(\rho_j/3)|=0.0013521,0.0018445,0.0027015\); numerator roots moduli \(0.769,13.53\), annulus upper \(2^{1/6}=1.1225\), no roots inside.
* \(C_2,\omega_2\): \(|Z(\rho_j/3)|=0.0020524,0.0045588,0.006691\); roots \(0.388,20.61\), annulus upper \(2^{1/3}=1.2599\).
* \(D_4,\omega_1\): \(|Z(\rho_j/6)|=5.01\cdot10^{-8},3.71\cdot10^{-8},2.97\cdot10^{-8}\); numerator roots \(-0.345,-1,-8,-92.65\), annulus upper \(2^{1/12}=1.0595\).
* \(B_3,\omega_3\): roots moduli \(0.635,0.870,23.07\), annulus upper \(2^{1/8}=1.0905\); \(|Z(\rho_j/4)|\sim 6.6\cdot10^{-7}\) to \(1.9\cdot10^{-6}\).
* \(C_3,\omega_1\): roots moduli \(0.564,6.73,567\), annulus upper \(2^{1/10}=1.0718\); \(|Z(\rho_j/5)|\sim 1.5\cdot10^{-6}\) to \(2.3\cdot10^{-6}\).
* \(G_2,\omega_1\): roots moduli \(1.0160,1.0160,991.9\) inside annulus up to \(1.2599\); values at zeros \(1.8\cdot10^{-4},3.6\cdot10^{-5},1.7\cdot10^{-4}\) (nonzero numerically only).
* \(G_2,\omega_2\): roots moduli \(1.00035,1.00035,1.0315,31.50,31.50\) inside annulus up to \(1.4142\); values \(1.1\cdot10^{-4},5.7\cdot10^{-5},2.0\cdot10^{-4}\) (numerical only).

### 3.4 Rank-two residue check at q=2
Rightmost residues computed from \(C=\lim_{w\to\alpha}(1-w/\alpha)F(w)\) and \(\mathrm{Res}_s=-CD/\log q\):
\[
\begin{array}{c|c|c|c}
G,\omega & \alpha & s_0 & \mathrm{Res}_{s_0}\\ \hline
C_2,\omega_1 & q^{3/2}=2.82843 & 3 & -0.049418668\\
C_2,\omega_2 & q^3=8 & 3 & -0.120224587\\
G_2,\omega_1 & q^3=8 & 3 & -0.003845767\\
G_2,\omega_2 & q^2=4 & 2 & -0.002623949
\end{array}
\]
The second \(C_2,\omega_2\) real pole \(w=q^4=16\) has \(s=4\) and residue \(+0.150280733\); its subleading tail contribution is \(T^{-4}\)-type and much smaller for large \(T\). For \(G_2,\omega_2\), the two non-real poles on Re\(s=2\) have residues \(-0.00244509\mp0.00010009i\), so the leading oscillatory factor is genuinely complex and the pointwise liminf/limsup is not obtained from a single positive residue.

### 3.5 Relation to the other Round-22 files
This report is self-contained for the general height-zeta task; sibling Round-22 files `round22/pgl-numeric.md`, `round22/mzv-*.md` and their scripts are from other tasks and were not used or modified. No new files were written outside `~/newmath/{round22,paper,experiments}`.

## 4. Reproducibility
```
cd ~/newmath/experiments
python3 pythagorean_zeta_round22_pgl_general.py > output_round22_pgl_general.txt
```
Runtime < 1 min (sympy/mpmath). Output summary in `output_round22_pgl_general.txt`; paper draft in `paper/pgl-height-zeta-rational-scale.md`. `~/lean` untouched.
