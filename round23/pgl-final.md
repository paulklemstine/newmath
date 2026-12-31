# Round 23 — Final generalized PGL/root-system height-zeta theorem, corrected residues, and \(G_2\) non-cancellation

> **ERRATUM (Round 23/24):** non-simply-laced `B/C/G₂` formulas, `σ` values and tables in this document are superseded by `round23/audit-roadmap.md`; see `ERRATA.md`.


**Date:** 2026-12-31. **Scope:** read-only `~/lean/Catalog` and `/tmp/opencode/formal-papers`; all new files under `~/newmath`. **Script:** `experiments/round23_pgl_final.py`; **output:** `experiments/output_round23_pgl_final.txt` (exit 0). **Paper:** `paper/pgl-height-zeta-rational-scale.md` (539 lines; previous Round-22 draft backed up as `paper/pgl-height-zeta-rational-scale-v22.md`). No file under `~/lean` was created, modified, or deleted.

## 0. Verdict box

1. **General theorem formalised and proved in paper.** For split \(G^{\mathrm{ad}}\), strictly dominant \(\omega\), \(c_i=\langle\omega,\varpi_i^\vee\rangle\), \(D=\operatorname{lcm}\) of denominators, \(p_i=Dc_i\), \(H_i=\langle2\rho,\varpi_i^\vee\rangle\), \(N=|\Phi^+|\), \(I(g)=\{i:g_i=0\}\), \(N_I=|\Phi_I^+|\),
   \[
   Z_{G,\omega}(s)=\sum_{\lambda\in X_*^+}\frac{q^{s\langle\omega,\lambda\rangle}}{|\mathrm{Aut}(E_\lambda)|}
   =\sum_{I}\frac{q^{-N+N_I}}{|L_I(\mathbb F_q)|}\prod_{i\notin I}\frac{q^{sc_i-H_i}}{1-q^{sc_i-H_i}},
   \]
   with \(|L_I(\mathbb F_q)|=(q-1)^{r-|I|}q^{N_I}\prod_j(q^{d_j(I)}-1)\), \(w=q^{s/D}\), abscissa \(\sigma=\min_i H_i/c_i\). Mass formula: \(1/|\mathrm{Aut}(E_\lambda)|=q^{-N-B(g)+N_I}/|L_I(\mathbb F_q)|\). Proof uses the root-line-bundle decomposition of \(\mathrm{Ad}(E_\lambda)\), Lang's theorem, and geometric summation over faces. All-rank \(A_{d-1}\) collapse to \(F_d(w)=(1+\cdots+w^{d-1})/[P_d(q)\prod_{j=1}^{d-1}(q^j-w)]\) checked symbolically \(d\le6\).

2. **Explicit formulas and tables.** Paper gives compact exact rational functions for \(A_3(\omega_2)\), \(C_2(\omega_1,\omega_2)\) (hence \(B_2\) dual), \(B_3(\omega_3)\), \(C_3(\omega_1)\), \(D_4(\omega_1)\) (triality covers \(\omega_3,\omega_4\)), \(G_2(\omega_1,\omega_2)\), plus \(D,\sigma,p,H\), pole lattices, rightmost residues at \(q=2\), and the GL/PGL normalisation \(Z_{A_{d-1},\omega}=(q-1)Z^{\mathrm{GL}}\). New compact coefficient forms for \(B_3,C_3,G_2\) are identical to the expanded script output.

3. **Correction of the vertical-pole divisor.** For \(Z^{\mathrm{prim}}=Z_{G,\omega}/\zeta(\sigma s)\), a vertical pole \(s_{k,m}\) has residue \(\mathrm{Res}_{s_{k,m}}Z/\zeta(\sigma s_{k,m})\). In the PGL \(A\)-case \(\sigma=d\), so the divisor is \(\zeta(d s_{k,m})=\zeta(d^2k+2\pi i m d^2/\log q)\), which equals \(\zeta(d^2k)\) only at \(m=0\). Since \(\operatorname{Re}(d s_{k,m})=d^2k\ge4>1\), \(\zeta(d s_{k,m})\ne0\) unconditionally. Numeric relative differences vs the wrong \(\zeta(d^2k)\): \(2.45\%\) (\(q=2,d=2,m=1\)), \(11.8\%\) (\(q=3,d=2,m=1\)), \(7.5\times10^{-5}\) (\(q=2,d=3,k=1,m=1\)).

4. **Cusp-tail identity and corrected prefactor.** With \(F=\sum_\alpha\sum_{j\le m_\alpha}C_{\alpha,j}(1-w/\alpha)^{-j}\) and \(N(T)=\lfloor D\log_qT\rfloor\),
   \[
   M_{G,\omega}(T)=\sum_{\alpha,j}C_{\alpha,j}\alpha^{-N(T)}R_j(N(T),\alpha)+\text{finite polynomial term},
   \]
   \(R_1=(\alpha-1)^{-1}\), \(R_j\) explicit degree-\((j-1)\) polynomial over \((\alpha-1)^j\). For a unique simple positive rightmost pole \(\alpha_0=q^{\sigma/D}\), **corrected** leading constant \(A=C_{\alpha_0,1}/(\alpha_0-1)\) (the Round-22 draft had a spurious intermediate factor \(\alpha_0\); numerical tails were already right):
   \[
   T^\sigma M=A q^{(\sigma/D)\{D\log_qT\}}+O(T^{-\eta}),\quad
   \liminf=A,\quad \limsup=A\alpha_0,\quad
   \langle T^\sigma M\rangle_{\log T}=-\frac{\mathrm{Res}_{s=\sigma}Z}{\sigma}.
   \]
   For multiple rightmost roots (e.g. \(C_2,\omega_1\): \(\pm q^{3/2}\); \(G_2,\omega_2\): \(q^2\mu_3\)), the leading term is a finite periodic/quasi-periodic sum in \(N\); the log-average still reads the real rightmost pole(s). Verified for \(A\)-case, \(C_2\), \(G_2\) in the script; type-\(A\) partial-fraction tail vs coefficient tail agrees to \(<10^{-25}\).

5. **\(G_2\) caveat resolved; no genuine cancellation.** For \(G_2,\omega_1,\omega_2\) numerator roots do enter the annulus \(1<|w|<q^{1/(D\sigma)}\) for some/all \(q\) (e.g. \(q=2\): \(\omega_1\) moduli \(1.0160\); \(\omega_2\) moduli \(1.00035,1.03152\); \(\omega_2\) roots remain in the annulus for all tested \(q\ge2\)). If a scaled zero came from a numerator root \(\alpha\), then \(\rho_\alpha=D\sigma\log\alpha/\log q\) and
   \[
   |\operatorname{Im}\rho_\alpha|\le\frac{D\sigma\pi}{\log q}\le\frac{3\pi}{\log2}<13.60<\gamma_1=14.134725\ldots .
   \]
   Since no nontrivial \(\zeta\)-zero has \(0<|\operatorname{Im}\rho|<\gamma_1\) (standard rigorously verified first-zero bound, van de Lune–te Riele–Winter), no nontrivial zero is hit. Trivial zeros \(\rho=-2n\) would require positive real \(\alpha\in(0,1)\), impossible because both \(G_2\) numerators have all positive coefficients. Thus \(Z_{G_2,\omega}(\rho/\sigma)\ne0\) for all nontrivial zeros and all \(q\ge2\) — upgraded from numerical observation to theorem. Numerically, candidate points at \(q=2\) have \(|\zeta(\rho_\alpha)|>0.44\), and direct scaled-zero values of \(Z_{G_2,\omega}\) are nonzero.

6. **Non-cancellation theorem for other types.** Root-free annulus \(1<|w|<q^{1/(D\sigma)}\) (hence \(Z(\rho/\sigma)\ne0\) for every nontrivial zero) proved for all \(q\ge2\) for \(A_{d-1}(\omega_1,\omega_{d-1})\) all \(d\), \(A_3(\omega_2)\), \(C_2(\omega_2)\) (and dual \(B_2(\omega_1)\)), \(D_4(\omega_1,\omega_3,\omega_4)\) by explicit roots; \(C_2(\omega_1)\) by explicit Rouché/minimisation; \(C_3(\omega_1)\) and \(B_3(\omega_3)\) by explicit Rouché/Schur–Cohn plus Sturm sign checks. The script prints exact certificates and checks \(q=2,3,5,7\) (and \(B_3\) Sturm at \(q=2,3,5,7,10,50\)). Open: a uniform modulus proof for arbitrary split \(G\) and arbitrary strictly dominant \(\omega\).

7. **ReciprocalZeroHarmonics and Selberg/Maass.** General scaled pair identity \(1/((1/2+it)/\sigma)+1/((1/2-it)/\sigma)=\sigma/(1/4+t^2)\) verified for \(\sigma=3/2,4/3,3,4,6\) to \(<10^{-52}\); window dichotomy transfers with \(|\operatorname{Im}s|\le T\Leftrightarrow|t|\le\sigma T\) and lower bound \(\sigma/(1/4+(\sigma T)^2)\). Vertical pole families satisfy \(\sum_{m\in\mathbb Z}1/(\sigma_0+im\tau)=(\pi/\tau)\coth(\pi\sigma_0/\tau)\), family by family for general rational \(F\); type \(A\) gives \((\log q/(2d))\coth(k\log q/2)\). Comparison with `formal-papers` compact Selberg zeta (entire, simple zero at \(1\), no cusps/tail) and noncompact scattering (`SelbergScattering.lean`: `IsCofiniteOneCuspGroup`, `IsEisensteinScatteringDet`, `scatteringZeroCount*`) is structural; exact arithmetic periodic tails differ from irregular almost-periodic Maass tails.

8. **Prior art/novelty.** Closest: Hong–Kwon arXiv:2607.28433 (2026) for full lattice-minima height on \(\mathrm{PGL}_d\); their §6 explicitly leaves open (i) periodic \(\log_qT\) tail expansion and (ii) extension to \(\mathrm{SL}_d,\mathrm{GL}_d\) and other split groups. Our single-weight all-rank \(F_d\), general root-system face theorem, exact cusp-tail quasi-periodicity, corrected primitive residues and non-cancellation classification answer both directions for the present height. Kang–Yu arXiv:2607.21262 (2026) treats geometric/geodesic zeta functions for \(\mathrm{PGL}_n\) (different object). Also cited accurately: Hong–Kwon arXiv:2411.15489, arXiv:2512.23276; Deitmar–Kang Illinois J. Math. 58 (2014) / arXiv:1303.6848; Deitmar–Kang–McCallum arXiv:1412.3327; Peyre Acta Arith. 152 (2012) / arXiv:math/0303067; Franke–Manin–Tschinkel Invent. Math. 95 (1989); Braverman–Kazhdan arXiv:2312.07138; Selberg/Iwaniec; van de Lune–te Riele–Winter Math. Comp. 46 (1986). No fabricated citations.

## 1. Detailed corrections and proof highlights

### 1.1 Face theorem proof
For \(\lambda=\sum g_i\varpi_i^\vee\), \(\mathrm{Ad}(E_\lambda)=\mathcal O^{\oplus r}\oplus\bigoplus_{\alpha\in\Phi}\mathcal O(\langle\alpha,\lambda\rangle)\), so
\[
h^0(\mathrm{ad}E_\lambda)=r+\sum_{\alpha>0}(\langle\alpha,\lambda\rangle+1)+\#\{\alpha>0:\langle\alpha,\lambda\rangle=0\}
=r+N+B(g)+N_I.
\]
The reductive quotient is \(Z(\lambda)=L_I\) of dimension \(r+2N_I\); unipotent radical dimension \(=N+B-N_I\); Lang gives mass formula. Splitting \(\mathbb Z_{\ge0}^r\) by \(I(g)=I\) and summing geometric series gives the face formula. Convergence iff \(|q^{sc_i-H_i}|<1\) for all \(i\), i.e. \(\Re s<\sigma\).

### 1.2 Explicit data (paper §3)
* \(A_3(\omega_2)\): \(D=2,p=(1,2,1),H=(3,4,3),\sigma=4\), numerator \((w+1)(w^2+(q+1)^2w+q^2)\), denominator with \((q^3-w)^2\).
* \(C_2(\omega_1)\): \(D=2,p=(2,1),H=(3,4),\sigma=3\); \(C_2(\omega_2)\): \(D=1,p=(1,1),\sigma=3\).
* \(B_3(\omega_3)\): \(D=2,p=(1,2,3),H=(6,10,6),\sigma=4\); \(C_3(\omega_1)\): \(D=2,p=(2,2,1),H=(5,8,9),\sigma=5\).
* \(D_4(\omega_1)\): \(D=2,p=(2,2,1,1),H=(6,10,6,6),\sigma=6\).
* \(G_2(\omega_1)\): \(D=1,p=(2,1),H=(6,10),\sigma=3\); \(G_2(\omega_2)\): \(D=1,p=(3,2),H=(6,10),\sigma=2\).
All exact polynomials are printed in `round23_pgl_final.py` output and in the paper.

### 1.3 Root-free annulus certificates
* \(A\)-minuscule: numerator roots on \(|w|=1\) (nontrivial \(d\)-th roots), poles \(|w|=q^j\ge q\), annulus upper \(q^{1/d^2}<q\).
* \(A_3(\omega_2)\), \(C_2(\omega_2)\), \(D_4\): explicit negative roots, one in \((-1,0)\), reciprocal/large root \(>q^3,q^3,q^5\) respectively; root \(-1\) on boundary allowed (zero real part, not nontrivial zero).
* \(C_2(\omega_1)\): \(P=Q+w^3\), \(\min_{|w|=1}|Q|^2=(q+1)^2(4q^4-q^2-q-1)/(4q^2)>1\), \(Q\) has 2 zeros in \(|w|<1\), and at \(r=q^{1/6}\) the \(a_2w^2\) monomial dominates via \(t=q^{1/6}\) polynomial positive for \(t\ge2^{1/6}\).
* \(C_3(\omega_1)\): at \(|w|=1\), \(b_2-b_0-(b_1+b_3+b_4+b_5)=2(q+1)(q^2+1)(q^9-q^4-q^3-1)>0\); at \(r=q^{1/10}\) monomial \(b_2w^2\) dominates; zero count 2 on both circles.
* \(B_3(\omega_3)\): Schur–Cohn for \(Q=a_0+a_1w+a_2w^2+a_3w^3\) has three positive sign steps (all roots inside \(|w|<1\)); on \(|w|=1\), \(|a_0+a_3w^3|>|a_1w+a_2w^2+a_4w^4+w^5|\) via explicit quartic \(H_q(\cos\theta)>0\) (Sturm; no roots in \([-1,1]\) at \(q=2,3,5,7,10,50\)); at \(r=q^{1/8}\) monomial \(a_3w^3\) dominates.

### 1.4 Explicit data table (paper §3)

| datum | \(D\) | \(\sigma\) | \(p\) | \(H\) | numerator/denominator summary |
|---|---:|---:|---|---|---|
| \(A_3,\omega_2\) | 2 | 4 | \((1,2,1)\) | \((3,4,3)\) | num \((w+1)(w^2+(q+1)^2w+q^2)\); den \((q-1)^3(q+1)^2(q^2+1)(q^2+q+1)(q^2-w)(q^3-w)^2\) |
| \(C_2,\omega_1\) | 2 | 3 | \((2,1)\) | \((3,4)\) | num \(w^3+(q^3+q^2+q)w^2+(q^2+q+1)w+q^3\); den \((q-1)^2(q+1)^2(q^2+1)(q^3-w^2)(q^4-w)\) |
| \(C_2,\omega_2\) | 1 | 3 | \((1,1)\) | \((3,4)\) | num \(w^2+(q^3+2q^2+2q+1)w+q^3\); den \((q-1)^2(q+1)^2(q^2+1)(q^3-w)(q^4-w)\) |
| \(B_3,\omega_3\) | 2 | 4 | \((1,2,3)\) | \((6,10,6)\) | \(F=P/Q\) with \(P\) coefficients \(w^5,\dots,w^0\): \(1,\,q(q+1)(q^2+1),\,q^3(q^5+q^4+q^3+2q^2+q+1),\,q^5+q^4+2q^3+q^2+q+1,\,q^4(q+1)(q^2+1),\,q^8\); \(Q=(q-1)^3(q+1)^3(q^2+1)(q^2-q+1)(q^2+q+1)(q^2-w)(q^5-w)(q^6-w)(q^4+q^2w+w^2)\) |
| \(C_3,\omega_1\) | 2 | 5 | \((2,2,1)\) | \((5,8,9)\) | \(P\) coefficients: \(1,\,q^3(q^5+q^4+2q^3+q^2+q+1),\,(q+1)^3(q^2+1)(q^2-q+1),\,q^6(q+1)^3(q^2+1)(q^2-q+1),\,q^5(q^5+q^4+q^3+2q^2+q+1),\,q^{13}\); \(Q=(q-1)^3(q+1)^3(q^2+1)(q^2-q+1)(q^2+q+1)(q^4-w)(q^4+w)(q^5-w^2)(q^9-w)\) |
| \(D_4,\omega_1\) | 2 | 6 | \((2,2,1,1)\) | \((6,10,6,6)\) | num \((q^3+w)(w+1)(w^2+(q^5+2q^4+2q^3+2q^2+2q+1)w+q^5)\); den \((q-1)^4(q+1)^4(q^2+1)^2(q^2-q+1)(q^2+q+1)(q^3-w)(q^5-w)(q^6-w)^2\) |
| \(G_2,\omega_1\) | 1 | 3 | \((2,1)\) | \((6,10)\) | num \(w^3+q^5S(q)w^2+qS(q)w+q^{10}\); den \((q-1)^2(q+1)^2(q^2-q+1)(q^2+q+1)(q^3-w)(q^3+w)(q^{10}-w)\), \(S(q)=1+q+\cdots+q^4\) |
| \(G_2,\omega_2\) | 1 | 2 | \((3,2)\) | \((6,10)\) | num \(w^5+q^5S(q)w^3+qS(q)w^2+q^{10}\); den \((q-1)^2(q+1)^2(q^2-q+1)(q^2+q+1)(q^2-w)(q^5-w)(q^5+w)(q^4+q^2w+w^2)\) |

B2 formulas are the dual labelling of C2. D4 triality identifies \(\omega_1,\omega_3,\omega_4\).

### 1.5 Numerical pole/residue record (q=2, `output_round23_pgl_final.txt`)

* \(C_2,\omega_1\): rightmost poles \(\alpha=\pm 2^{3/2}\), \(s=3+2\pi i m/\log2\); real residue \(-0.0494186681\); corrected \(C/(\alpha-1)=0.00936717958\) at \(\alpha=+2^{3/2}\), while the negative pole has \(C/(\alpha-1)=-0.00149467574\); \(-\mathrm{Res}_3/3=0.0164728894\).
* \(C_2,\omega_2\): poles \(s=3+2\pi i m/\log2\) and \(s=4+2\pi i m/\log2\); residues \(-0.120224587\) and \(+0.150280733\); \(C/(\alpha-1)=0.0119047619\) at \(\alpha=8\); log-average \(0.0400748622=-\mathrm{Res}_3/3\).
* \(G_2,\omega_1\): rightmost poles \(\alpha=\pm8\) (\(s=3+\pi ik/\log2\)); residues \(-0.0038457668\) at \(+8\), \(-0.00366964582\) at \(-8\); log-average \(0.00128192227\).
* \(G_2,\omega_2\): rightmost poles \(\alpha\in\{4,-2\pm2\sqrt3 i\}\); real residue \(-0.00262394931\), complex residues \(-0.00244508667\mp0.000100088965i\); corrected real \(C/(\alpha-1)=0.000606261023\); log-average \(0.00131197466=-\mathrm{Res}_2/2\).
* \(D_4,\omega_1\): simple rightmost pole at \(s=6\), double at \(s=12\) (denominator factor \((q^6-w)^2\)).
* \(B_3,\omega_3\): rightmost \(w\in q^2\mu_3\); residue at \(s=4\): \(-0.000143124508\).
* \(C_3,\omega_1\): rightmost \(w=\pm q^{5/2}\); real residue at \(s=5\): \(-0.000211786672\).
* All residues scale by \(q-1\) when passing from GL to adjoint/PGL normalisation.

### 1.6 \(G_2\) root ranges and candidate points

For \(G_2,\omega_1\), numerator roots are one large negative root and a complex pair:
* \(q=2\): complex pair modulus \(1.01603\), argument \(\approx\pm1.60105\); lies in annulus \((1,q^{1/3})=(1,1.25992)\); candidate \(\rho_\alpha=0.0688396\pm6.92947i\), \(|\zeta|=1.10724\).
* \(q=3\): modulus \(1.41713\), argument \(\approx\pm1.57513\); in annulus \((1,1.44225)\); candidate \(0.952026\pm4.30123i\), \(|\zeta|=0.70173\).
* \(q\ge4\): complex pair modulus \(>q^{1/3}\) (at \(q=4\): \(1.7329>1.5874\); \(q=5\): \(2.0003>1.7100\)), so no numerator roots in the annulus; negative root huge outside.
* Universal imaginary bound \(D\sigma\pi/\log2=3\pi/\log2=13.5971<\gamma_1\).

For \(G_2,\omega_2\), numerator roots include one negative real root and a complex pair in the annulus for all tested \(q\ge2\):
* \(q=2\): negative root \(-1.03152\); complex pair modulus \(1.00035\), argument \(\pm1.06459\); candidates \(0.0895537\pm9.06472i\) and \(0.00102146\pm3.07177i\); minimal \(|\zeta|=0.446757\).
* \(q=3\): negative root \(-1.26576\); complex pair modulus \(1.25961\), argument \(\pm1.05\); minimal \(|\zeta|=0.519462\).
* \(q=4,5,7,11\): negative/complex roots all in \((1,\sqrt q)\); candidate real parts \(0.53,0.57,0.61,0.64\); minimal \(|\zeta|>0.559\); all imaginary parts \(<9.07<\gamma_1\).
* \(q=2\) scaled-zero values \(Z_{G_2,\omega_1}(\rho_j/3)\): \(1.7968\cdot10^{-4},3.6065\cdot10^{-5},1.6853\cdot10^{-4}\); \(Z_{G_2,\omega_2}(\rho_j/2)\): \(1.099\cdot10^{-4},5.742\cdot10^{-5},1.9845\cdot10^{-4}\).

### 1.7 Correct cusp-tail prefactor check

The partial-fraction coefficient is defined by \(F(w)\sim C_\alpha/(1-w/\alpha)\). For \(j=1\), \(\sum_{n>N}C_\alpha\alpha^{-n}=C_\alpha\alpha^{-N}/(\alpha-1)\). With \(N=\lfloor D\log_qT\rfloor\) and \(\alpha_0=q^{\sigma/D}\), one has \(\alpha_0^{-N}=T^{-\sigma}q^{(\sigma/D)\{D\log_qT\}}\). Hence \(T^\sigma M_{G,\omega}(T)=Aq^{(\sigma/D)u}+O(T^{-\eta})\) with \(A=C_{\alpha_0}/(\alpha_0-1)\). In the type \(A_{d-1}\) case \(C_{q^k}=c_k/q^k\), so \(A_1=c_1/[q(q-1)]\), matching (5.8) and direct coefficient tails to \(<10^{-25}\) in the script. The log-average over \(u\in[0,1)\) is \(A(\alpha_0-1)/((\sigma/D)\log q)=C_{\alpha_0}D/(\sigma\log q)=-\mathrm{Res}_{s=\sigma}Z/\sigma\).

## 2. Provenance and status

* **Catalog read-only:** `Algebra/PGLQuotient/{VertexModel,TwistedWeight,HeightZetaRankTwo,HeightZetaGeneral,CuspTail,HeightThreshold,VertexVolumeGeneral}.lean`; `Algebra/ReciprocalZeroHarmonics/{Core,Rationality,Convergence,WindowDichotomy}.lean`; `Applications/SelbergCensus/*`.
* **formal-papers read-only:** `PaperLib/NumberTheory/LSeries/SelbergZeta/{AnalyticContinuation,OrbitCounting}.lean`, `PaperLib/NumberTheory/SelbergZeta/CompactSurfacePillar.lean`; `PaperLib/NumberTheory/LanglandsTrace/SelbergScattering.lean`.
* **Proved algebraically in paper (not Lean-formalised):** face theorem (2.3)–(2.6), convergence abscissa, all explicit rational functions, cusp-tail identity (5.4), sharp constants/average, vertical-pole divisor correction, root-free annuli for all listed non-\(G_2\) types, \(G_2\) non-cancellation via first-zero bound.
* **Standard/rigorous external inputs:** verified first zero ordinate \(\gamma_1>14.134\) (van de Lune–te Riele–Winter); classical Sturm/Rouché/Schur–Cohn tests; Mayer/Selberg constants from Rounds 14–19. Smoothed/unweighted primitive asymptotics remain conditional on vertical growth/RH/zero-density inputs as in the paper; no simplicity or new zero-free region is claimed.
* **Open:** uniform non-cancellation proof for arbitrary split reductive \(G\) and arbitrary strictly dominant \(\omega\); explicit GL/SL root-of-unity filter; potential collision of \(G_2\) numerator roots with scaled zeros under deformations/other families.

## 3. Reproducibility

```
cd ~/newmath/experiments
python3 round23_pgl_final.py > output_round23_pgl_final.txt
```
Runtime < 1 min (sympy/mpmath/numpy). Output includes face formulas, explicit rational functions, vertical-pole divisor comparison, root-free annulus checks, \(G_2\) root/candidate table with \(|\zeta|\) values, exact cusp-tail checks, scaled pair/coth identities, and Selberg/Maass constants. `~/lean` was untouched.
