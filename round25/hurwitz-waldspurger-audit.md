# Round 25 — Track 1 audit: Hurwitz quaternions, boundary rays, Shimura/Waldspurger/BSD

**Date:** 2026-12-31 (round 25, Track 1 audit).
**Script:** `../experiments/pythagorean_zeta_round25_hurwitz.py`
**Output:** `../experiments/output_round25_hurwitz.txt` (exit 0).
**Scope:** exploratory algebra/numerics; `~/lean` was never touched. Everything new is under `~/newmath`.
**Read first:** `roadmap.md` Track 1, `../round24/pythagorean-quads.md`, `revised-paper.tex` §5.4,
`../round15/theta-lattices.md`, `../round21/pgl-height-zeta.md`.

## 0. Verdict in one box

1. **Hurwitz order and theta/zeta (exact, no new L-function).**
   With \(\mathcal H=\{q=(A+Bi+Cj+Dk)/2:A,B,C,D\in\mathbb Z,\ A\equiv B\equiv C\equiv D\pmod2\}=D_4^*\)
   and \(N(q)=q\bar q=(A^2+B^2+C^2+D^2)/4\),
   \[
   r_{\mathcal H}(n)=24\sigma_1^{\mathrm{odd}}(n)=24\sum_{d\mid n,\ d\text{ odd}}d,
   \qquad
   \theta_{\mathcal H}(q)=1+24\sum_{n\ge1}\sigma_1^{\mathrm{odd}}(n)q^n
   =2E_2(2z)-E_2(z)\in M_2(\Gamma_0(2)).
   \]
   Thus \(\theta_{\mathrm H}=\theta_{D_4}\) (the round-15 D4 theta; \(\mathcal H=D_4^*\) is
   isospectral to \(D_4\), not \(E_8\)). The exact zeta is
   \[
   Z_{\mathrm H}(s):=\sum_{q\in\mathcal H\setminus0}N(q)^{-s}
   =24(1-2^{1-s})\zeta(s)\zeta(s-1),\qquad
   Z_{\mathrm H}^{\mathrm{prim}}(s)=\frac{Z_{\mathrm H}(s)}{\zeta(2s)}.
   \]
   Residues: \(\operatorname{Res}_{s=2}Z_{\mathrm H}=2\pi^2\),
   \(\operatorname{Res}_{s=2}Z_{\mathrm H}^{\mathrm{prim}}=180/\pi^2\).
   Primitive counts are exactly the round-15 \(D_4\) primitive counts:
   \[
   r_{\mathrm H}^{\mathrm{prim}}(n)=0\ (4\mid n),\qquad
   r_{\mathrm H}^{\mathrm{prim}}(2^\epsilon m)=24\,m\prod_{p\mid m}(1+p^{-1})
   =24\prod_{p^a\parallel m}p^{a-1}(p+1)\quad(\epsilon\in\{0,1\},\ m\text{ odd}).
   \]
2. **Boundary rays / cosets (genuine refinement, elementary).** The additive quotient
   \(\mathcal H/D_4\simeq(\mathbb Z/2)^2\) has four cosets. Coset \(0=D_4\) carries all even
   norms and theta \(\theta_{D_4}(q^2)\); each of the three nonzero cosets has theta
   \(8\sum_{n\ \mathrm{odd}}\sigma_1(n)q^n\), with 8 units in each (24 units total).
   Hence \(\theta_{\mathcal H}(q)=\theta_{D_4}(q^2)+24\sum_{n\ \mathrm{odd}}\sigma_1(n)q^n=\theta_{D_4}(q)\).
   Primitive boundary shells are \(24\) units (norm 1) plus \(24\) norm-2 \(D_4\) roots:
   \[
   Z_{\mathrm H}^{\mathrm{prim}}(s)=24(1+2^{-s})+\text{interior}
   =(24+24\cdot2^{-s})+\sum_{\substack{n\ge3\ \mathrm{odd}}}24n\prod_{p\mid n}(1+p^{-1})\,n^{-s}
   +2^{-s}\!\!\sum_{\substack{n\ge3\ \mathrm{odd}}}\!24n\prod_{p\mid n}(1+p^{-1})\,n^{-s}.
   \]
   This is the exact analogue of the Gaussian boundary correction \(4+4\cdot2^{-s}\), but
   here there is **no independent tree interior**: the interior is already given by the
   multiplicative class-number/D4 formula. No new primitive-count law beyond round 15 arises.
3. **Comparison with the round-24 quadruple zeta (distinct objects).**
   Round 24: \(F_{\mathrm{quad}}(s)=\sum_{d\ge1}r_3(d^2)d^{-s}=6\zeta(s-1)\zeta(s)(1-2^{1-s})/\beta(s)\),
   \(Z_{\mathrm{quad}}(s)=6\zeta(s-1)(1-2^{1-s})/\beta(s)\), where
   \(\beta(s)=L(s,\chi_{-4})\). Exact relation:
   \[
   Z_{\mathrm{quad}}(s)=Z_{\mathrm H}^{\mathrm{prim}}(s)\,
   \frac{\zeta(2s)}{4\,\zeta(s)\beta(s)}.
   \]
   The Euler products are genuinely different: \(\mathrm H\) has
   \(\zeta(s)\zeta(s-1)/\zeta(2s)\) (weight-2 Eisenstein \(D_4/\mathrm H\) theta), while the
   quadruple series has \(\zeta(s-1)/\beta(s)\) (odd Dirichlet \(L\)-function in the denominator).
   Neither is a cusp/elliptic \(L\)-function.
4. **\(\theta_3^3\) is pure Eisenstein; Shimura lift is Hurwitz theta.** PARI dimension audit:
   \(\dim M_{3/2}(\Gamma_0(4))=1\), \(\dim S_{3/2}(\Gamma_0(4))=0\),
   \(\dim E_{3/2}(\Gamma_0(4))=1\); the unique basis form has coefficients
   \(r_3(n)\) (checked to \(n=16\)). Its Shimura lift (normalized \(t=1\)) is the weight-2
   Eisenstein series
   \[
   S_1(\theta_3^3)(z)=\sum_{n\ge1}A_1(n)q^n,\qquad
   A_1(n)=\sum_{d\mid n}\chi_{-4}(d)\,r_3(n^2/d^2)=6\sigma_1^{\mathrm{odd}}(n),
   \]
   with constant term \(1/4\), so
   \[
   S_1(\theta_3^3)=\frac14\theta_{\mathcal H}=\frac14\bigl(2E_2(2z)-E_2(z)\bigr)
   =\frac14+\sum_{n\ge1}6\sigma_1^{\mathrm{odd}}(n)q^n.
   \]
   Its positive-coefficient Dirichlet series is \(\frac14Z_{\mathrm H}(s)
   =6(1-2^{1-s})\zeta(s)\zeta(s-1)\), not a cusp \(L\)-function. PARI `mfshimura`
   for squarefree \(D\le31\) gives only scalar multiples of \(\theta_{\mathrm H}\) (zero
   for \(D\equiv7\pmod8\)), confirming the Eisenstein nature for all tested \(D\).
5. **Waldspurger/BSD: honest negative.** \(\theta_3^3\) has no cusp component; the square-index
   series \(F_{\mathrm{quad}}(s)\) violates the weight-2 Ramanujan/Deligne bound at every
   tested \(p\) (local coefficient \(p\) for \(p\equiv1(4)\), \(p+2\) for \(p\equiv3(4)\)),
   has a pole at \(s=2\), and poles at zeros of \(\beta(s)\). Its coefficients are
   nonfundamental Hurwitz class numbers, not elliptic central \(L\)-values. Concrete twists
   of \(E:y^2=x^3-x\) show no proportionality to \(r_3(D^2)^2\) and have zeros
   (\(D=5,6,7,13\)) where \(r_3(D^2)>0\). The level also mismatches: conductor 32 curve
   corresponds to half-integral level \(4\cdot32=128\), not level 4. **No BSD link.**
6. **Hurwitz unit action / tree (corrected).** The 24 units form the binary tetrahedral group
   \(2T\) (orders \(1,2,3,4,6\) in counts \(1,1,8,6,8\)); right multiplication is free on
   primitive quaternions (orbits size 24). For norm \(\le18\), 3120 primitive elements give
   130 orbits, matching \(r_{\mathrm H}^{\mathrm{prim}}(n)/24\). The 8 Lipschitz units preserve
   the Lipschitz order \(L\) as a set; among 130 orbits, 99 meet \(L\) in 8 elements and 31
   lie wholly in \(L\). The full 24-unit group does not act on the \(Z^4\) parameter lattice
   of Pythagorean quadruples. The round-24 \(SL_2(\mathbb Z[i])\) Lorentz graph on \(d\le15\)
   (414 vertices) has 1 component, 9227 unique edges, and cycle rank \(8814\) (shear-only:
   3 components, cycle rank 767). Thus no free Berggren-type tree exists; there are cycles
   even from signed coordinate permutations, e.g. \((1,0,0,1)\to(0,1,0,1)\to(0,0,1,1)\to(1,0,0,1)\).
   Correction: \(SO_0(3,1)\) has real rank one, not "higher rank"; cycles come from lattice
   stabilizers/relations and the non-freeness of the quotient, not from higher rank.

## 1. Hurwitz definitions, enumeration, and theta identity

Script `pythagorean_zeta_round25_hurwitz.py` represents \(q\in\mathcal H\) by four integers
\((A,B,C,D)\) of equal parity, \(q=(A+Bi+Cj+Dk)/2\), norm \(N(q)=(A^2+B^2+C^2+D^2)/4\).
Multiplication uses integral quaternion arithmetic divided by 2. Enumeration to norm 30
found 24 units and confirmed \(r_{\mathrm H}(n)=24\sigma_1^{\mathrm{odd}}(n)\) for every
\(n\le30\); direct primitivity testing (no \(k\ge2\) with \(q/k\in\mathcal H\)) matched
\(r_{\mathrm H}^{\mathrm{prim}}(n)\) for all \(n\le30\), including the 2-adic vanishing
\(r^{\mathrm{prim}}(4m)=0\) and \(r^{\mathrm{prim}}(2m)=r^{\mathrm{prim}}(m)\) for odd \(m\).
Partial sums to \(n\le30000\): \(Z_{\mathrm H}(4)\) and \(Z_{\mathrm H}^{\mathrm{prim}}(4)\)
matched the exact formulas to \(1.1\times10^{-8}\) and \(1.0\times10^{-8}\) (tail \(N^{-1}\)).
The q-series identity \(\theta_{\mathrm H}=2E_2(2z)-E_2(z)\) is the standard weight-2
Eisenstein series on \(\Gamma_0(2)\); PARI `mfdim([2,2])` gives \(\dim M=1\), and its
normalized basis coefficients are exactly \(r_{\mathrm H}(n)/24\).

**Coset theta formula and parity.** Direct enumeration of the four cosets of \(D_4\) in
\(\mathcal H\) to norm 30 verified: coset 0 has \(r_{\mathrm H}(2m)\) at even norms and zero
at odd norms; each nonzero coset has exactly \(8\sigma_1(n)\) elements of every odd norm
\(n\), zero at even norms, and 8 units. Thus each nonzero coset is boundary-ray symmetric,
and the exact primitive odd split is \(8n\prod_{p\mid n}(1+1/p)\) per coset. This is the clean
Hurwitz analogue of the Gaussian \(4+4\cdot2^{-s}\) boundary decomposition; the three nonzero
cosets are additive only (\(\mathcal H/D_4\) is not a ring quotient). Even norms in
\(\mathcal H\) are exactly the integer-coordinate quaternions with even coordinate sum,
i.e. the \(D_4\) root lattice inside \(D_4^*\), so
\(\theta_{\mathcal H}(q)=\theta_{D_4}(q^2)+3\cdot8\sum_{n\ \mathrm{odd}}\sigma_1(n)q^n\),
which equals the round-15 D4 theta \(\theta_{D_4}(q)=1+24\sum\sigma_1^{\mathrm{odd}}(n)q^n\)
(classical isospectrality of \(D_4\) and \(D_4^*\)). \(E_8\) is rank eight and is not the
Hurwitz order; it appears only in the usual \(E_8=\mathcal H\oplus\mathcal H\) construction
with congruence, not in the norm zeta above.

## 2. Modular audit of \(\theta_3^3\) and the Shimura lift

- \(\theta_3^3(z)=\theta_{Z^3}(z)=\sum_{n\ge0}r_3(n)q^n\) is weight \(3/2\) on \(\Gamma_0(4)\)
  with trivial Dirichlet character in PARI's half-integral normalization. The dimension check
  is exact: \(\dim M_{3/2}(\Gamma_0(4))=1\), \(\dim S_{3/2}(\Gamma_0(4))=0\),
  \(\dim E_{3/2}(\Gamma_0(4))=1\). The unique basis coefficient vector is
  \((1,6,12,8,6,24,24,0,12,30,24,24,8,\ldots)\), exactly \(r_3(n)\). There is no cusp
  component and therefore no projection to a weight-2 cusp form at this level.
- The Shimura \(t=1\) correspondence uses
  \(A_1(n)=\sum_{d\mid n}\chi_{-4}(d)r_3(n^2/d^2)\). Direct check to \(n=31\) gives
  \(A_1(n)=6\sigma_1^{\mathrm{odd}}(n)\) exactly; e.g. \(A_1(3)=r_3(9)-r_3(1)=30-6=24\),
  \(A_1(5)=r_3(25)+r_3(1)=30+6=36\). In q-series,
  \[
  S_1(\theta_3^3)=\frac14\theta_{\mathrm H}
  =\frac14+\sum_{n\ge1}6\sigma_1^{\mathrm{odd}}(n)q^n.
  \]
  PARI `mfshimura` for \(D=1,2,3,5,6,7,10,11,13,17,19,23,29,31\) returned only scalar
  multiples of \(\theta_{\mathrm H}\): constants \(1/4,-1/2,1/3,1,-1,0,-1,1,1,2,1,0,3,0\).
  All lifts are weight-2 Eisenstein (weight-2 level 2 or old level 4), never cusp.
- The square-index series \(F_{\mathrm{quad}}(s)=\sum_{d\ge1}r_3(d^2)d^{-s}\) is not the
  \(L\)-series of \(\theta_3^3\) itself; it selects square coefficients of the unique
  Eisenstein form. Its local coefficients are \(p\) (\(p\equiv1(4)\)) and \(p+2\)
  (\(p\equiv3(4)\)), exceeding \(2\sqrt p\) for every \(p\ge3\) tested (3,5,7,13,17).
  A normalized weight-2 cusp form would have Euler factor \(1-a_p p^{-s}+p^{1-2s}\) with
  \(|a_p|\le2\sqrt p\) and entire continuation; \(F_{\mathrm{quad}}\) has a pole at \(s=2\)
  and poles at zeros of \(\beta(s)\). Hence no weight-2 cusp or elliptic \(L\)-function
  can match it.
- The exact identity \(A_1(n)=6\sigma_1^{\mathrm{odd}}(n)\) is the clean Shimura bridge:
  the \(t=1\) lift of \(\theta_3^3\) is precisely the Hurwitz/D4 theta, and its positive
  coefficients have Dirichlet series \(\frac14 Z_{\mathrm H}(s)\), tying Tasks 1 and 2 together.
  The claim in Track 1 that this produces a weight-3/2 cusp/Waldspurger bridge is corrected:
  the form is Eisenstein and its Shimura lift is the weight-2 Eisenstein Hurwitz theta.

## 3. Class numbers, Waldspurger, and concrete BSD test

**Classical formulas verified.** Using PARI `qfbclassno` and
\(H(N)=\sum_{d^2\mid N}h(-N/d^2)/w(-N/d^2)\) with weights \(w(-3)=3,w(-4)=2,1\) otherwise:
- \(H(3)=1/3,H(4)=1/2,H(7)=1,H(8)=1,H(11)=1,H(12)=4/3,H(15)=2,H(16)=3/2,H(20)=2,
  H(36)=5/2,H(100)=5/2,H(196)=9/2,H(324)=17/2\).
- The Gauss/Hurwitz three-square formulas \(r_3(n)=12H(4n)\) for \(n\equiv1,2\pmod4\),
  \(r_3(n)=24H(n)\) for \(n\equiv3\pmod8\), \(r_3(n)=0\) for \(n\equiv7\pmod8\), and
  \(r_3(4n)=r_3(n)\) were verified with zero mismatches for \(n\le80\).
- For odd \(d\le59\), \(H(4d^2)=f(d)/2\) exactly, equivalently \(r_3(d^2)=6f(d)=12H(4d^2)\).
  Samples: \(H(4)=1/2,H(36)=5/2,H(100)=5/2,H(196)=9/2,H(324)=17/2,H(4\cdot45^2)=85/2\).
- For even \(d\), \(r_3(d^2)=r_3(m^2)\) with \(m\) the odd part of \(d\); \(H(4d^2)\) is
  not \(f(d)/2\) (e.g. \(H(16)=3/2\) versus \(f(2)/2=1/2\)). Hence the odd restriction is
  essential, and one exact class-number expression is
  \[
  F_{\mathrm{quad}}(s)=\frac{12}{1-2^{-s}}\sum_{\substack{m\ge1\\m\ \mathrm{odd}}}H(4m^2)m^{-s}.
  \]
  This is a nonfundamental class-number identity (conductor \(m\) in \(\mathbb Q(i)\));
  no fundamental-discriminant cusp form enters.

**Concrete elliptic test (honest negative).** For \(E:y^2=x^3-x\) (conductor 32, CM by \(i\)),
PARI gives \(L(E,1)=0.655514388573030\ldots=\Gamma(1/4)^2/(8\sqrt{2\pi})\), a CM period
unrelated to \(Z_{\mathrm H}\) or \(Z_{\mathrm{quad}}\). For twists \(E^D:y^2=x^3-D^2x\),
\(D=1,2,3,5,6,7,10,11,13,17,19\), ratios \(L(E^D,1)/r_3(D^2)^2\) vary over orders of
magnitude and \(L(E^D,1)=0\) for \(D=5,6,7,13\) while \(r_3(D^2)>0\) always. A Waldspurger
pair needs \(c(D)=0\) at sign \(-1\) and \(c(D)^2\propto\sqrt D\,L(E^D,1)\); no fit exists.
Moreover level-4 weight-3/2 cusp forms would correspond to weight-2 level \(1\) (\(S_2=0\)),
not conductor 32 (half-integral level \(4\cdot32=128\)). The round-24 CM period is a period
formula, not a value of the quadruple zeta.

## 4. Unit orbits, Lorentz graph, and the tree question

The Hurwitz unit group has 24 elements (binary tetrahedral \(2T\cong SL_2(\mathbb F_3)\)),
order counts \(1:1,2:1,3:8,4:6,6:8\). Right multiplication preserves norm and primitivity,
acts freely, and partitions norm shells into 24-element orbits. For norm \(\le18\), 3120
primitive quaternions give 130 orbits matching \(r_{\mathrm H}^{\mathrm{prim}}(n)/24\)
(\(1,1,4,0,6,4,8,0,12,6,12,0\) for \(n=1,\dots,12\)). Each orbit is a finite copy of the
regular representation, already containing cycles; it is a finite symmetry, not a generative
tree. Exactly 8 Lipschitz units preserve \(L\); 99 orbits meet \(L\) in 8 elements and 31 lie
wholly in \(L\). Thus the full 24-unit group does not act on the integer parameter lattice of
primitive Pythagorean quadruples.

For the round-24 Lorentz action (Gaussian shears and all 48 signed permutations of \(a,b,c\))
on primitive quadruples with \(d\le15\): 414 vertices, 9227 unique undirected edges, 592
self-loop incidences, 1 connected component, cycle rank \(E-V+1=8814\), maximum
distinct-neighbour degree 55. The 16-shear subgraph gives 1178 edges, 3 components, and
cycle rank 767. Cycles already occur among coordinate permutations:
\((1,0,0,1)\to(0,1,0,1)\to(0,0,1,1)\to(1,0,0,1)\). Hence no Berggren-type free monoid
tree exists; a spanning tree requires deleting edges arbitrarily. \(SL_2(\mathbb Z[i])\) is a
lattice in the real-rank-one group \(SL_2(\mathbb C)\) (Bianchi group), with relations/cusps;
the cycles come from the arithmetic lattice/stabilizers and noncommutative units, not
"higher rank".

## 5. Corrections to Track 1, novelty, and caveats

**Corrected Track 1 claims.**
- Replace "Hurwitz boundary-ray correction yields new exact primitive counts" by: the boundary
  shells are \(24\) norm-1 units and \(24\) norm-2 \(D_4\) roots; the primitive zeta is
  \(Z_{\mathrm H}/\zeta(2s)\), identical to round-15 \(D_4\) primitive counts, the only
  refinement being the equal 3-coset (8 units each) theta decomposition.
- Replace "Shimura/Waldspurger bridge to \(L(E_D,1)\)/BSD via \(\theta_3^3\)" by:
  \(\theta_3^3\) is pure Eisenstein and \(S_1(\theta_3^3)=\frac14\theta_{\mathrm H}\) is
  weight-2 Eisenstein; all \(D\)-lifts tested are scalar multiples of \(\theta_{\mathrm H}\).
  There is no cusp component and no elliptic central \(L\)-value. Round 24's negative BSD
  verdict stands; the content is class-number/Dirichlet-\(L\) theory plus this weight-2 identity.

**Genuine exact identities produced here (elementary/standard ingredients, explicit packaging).**
(1) \(\theta_{\mathcal H}=2E_2(2z)-E_2(z)=\theta_{D_4}\), with
\(\theta_{\mathcal H}=\theta_{D_4}(q^2)+24\sum_{n\ \mathrm{odd}}\sigma_1(n)q^n\) and equal
8-unit theta on the three nonzero cosets. (2) \(Z_{\mathrm H}(s)=24(1-2^{1-s})\zeta(s)\zeta(s-1)\)
and \(Z_{\mathrm H}^{\mathrm{prim}}=(1+2^{-s})Z_{\mathrm H,odd}^{\mathrm{prim}}\), with
\(r_{\mathrm H}^{\mathrm{prim}}\) local formulas and boundary \(24+24\cdot2^{-s}\).
(3) \(Z_{\mathrm{quad}}(s)=Z_{\mathrm H}^{\mathrm{prim}}(s)\zeta(2s)/[4\zeta(s)\beta(s)]\).
(4) \(\sum_{d\mid n}\chi_{-4}(d)r_3(n^2/d^2)=6\sigma_1^{\mathrm{odd}}(n)\) and
\(S_1(\theta_3^3)=\frac14\theta_{\mathrm H}\). (5) \(F_{\mathrm{quad}}(s)=
\frac{12}{1-2^{-s}}\sum_{m\ \mathrm{odd}}H(4m^2)m^{-s}\) (nonfundamental discriminants only).
No new \(L\)-function, no new BSD/rank theorem, and no proof of any GRH/RH-type statement is
claimed. All identities are proved algebraically (Euler products/tagged theta decomposition) and
verified finitely; the PARI class-number/modular-form audits cover the stated ranges.

**Reproduce.**
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round25_hurwitz.py > experiments/output_round25_hurwitz.txt
```
Runtime is short (<10 s here); `~/lean` was read-only and untouched.
