# Round 25 — audit of `round25/revised-paper.tex`

**Auditor:** subagent (Round 25). **Date:** 2026-12-31.  
**Target:** `~/newmath/round25/revised-paper.tex` (165 lines).  
**Verification:** `experiments/round25_audit.py` → `experiments/output_round25_audit.txt`.  
**Corrected paper:** `~/newmath/paper/pythagorean-trees-rational-scaling-audited.tex`.

## 0. Verdict

The revision fixes the Round-24 variable-scaling error in the core algebra: the norm-indexed Gaussian lattice, primitivity sieve, D4 boundary-ray identity, and unscaled tree closed form in Section 3 are correct as displayed. It is **not submission-ready**: Corollary 3.2 still omits a \(\zeta(2s)\) factor; Section 4 misdefines the tested detector and confuses zeros with poles; Section 5.1 identifies area with \(\mathfrak{su}(3)\) and gives a wrong abscissa; Section 5.2 has wrong asymptotics and a Maass/Selberg overclaim; Section 5.3 asserts a false \(h(-D)\)-forest; Section 5.4 claims an Eisenstein/BSD link that does not exist; Section 5.5 overclaims 3SUM/VP–VNP; the table and Lean paragraph are overstated. The corrected paper preserves true results and retracts/repairs these.

## 1. Fatal errors

### F1. Corollary 3.2 misses \(\zeta(2s)\) (lines 98–103)

The printed numerator is \(1+2^{-s}+2(1+2^{-s})\zeta_{\mathcal T,\mathrm{quad}}(s)\). Since
\[
Z_{\mathbb Z[i]}=\zeta(2s)Z_{\mathrm{prim}},\quad
Z_{\mathrm{prim}}=4(1+2^{-s})+8(1+2^{-s})\zeta_{\mathcal T},\quad
\zeta_{\mathcal T,\mathrm{quad}}=\zeta(2s)\zeta_{\mathcal T},
\]
one has \(Z_{\mathbb Z[i]}=4(1+2^{-s})(\zeta(2s)+2\zeta_{\mathcal T,\mathrm{quad}})\). The correct quotient is
\[
\zeta(s)=\frac{(1+2^{-s})(\zeta(2s)+2\zeta_{\mathcal T,\mathrm{quad}}(s))}{L(s,\chi_{-4})}
=\frac{Z_{\mathbb Z[i]}(s)}{4L(s,\chi_{-4})}.
\]
The factor \(\zeta(2s)\) was dropped from the `1` term. At \(s=2\) the printed quotient gives \(1.532589\ldots\), not \(\zeta(2)=1.644934\ldots\) (`output_round25_audit.txt` §4). This is also a tautological Gaussian-lattice quotient once \(Z_{\mathbb Z[i]}\) is adjoined, not an isolation from the tree alone.

### F2. Section 4: wrong \(S_{\rm raw}\), false zero-resonance claim (lines 107–123)

- Eq. (12) sums over the **full Gaussian lattice** \(N=m^2+n^2\le X\) with weight \(N^{-1/2}\cos(t\log N)\). Round 24 did **not** test this; it tested the paper's k-scaled primitive-tree series \(F(s)=\zeta(s)Z_{\mathcal T}(s)\) with \(y=k\sqrt c\le X\) (`round24/spectral-detector-test.md` §2).
- For the full lattice, \(Z_{\mathbb Z[i]}(u)=4\zeta(u)L(u,\chi_{-4})\) has only the pole \(u=1\) (residue \(\pi\)). Its zeros \(\rho_k=\frac12+i\gamma_k\) are **zeros**, not poles; they contribute no residue to a Perron partial sum. The displayed pole term
  \[
  M(t;X)=\Re\frac{\pi X^{1/2+it}}{1/2+it}
  =\pi X^{1/2}\frac{\frac12\cos(t\log X)+t\sin(t\log X)}{\frac14+t^2}
  =O\!\left(\frac{X^{1/2}}{1+|t|}\right)
  \]
  is algebraically correct, but “each simple zero produces a resonance \(O(\ln X)\)” is false for this Dirichlet series. Smoothing cannot create a singularity absent from the analytic continuation. Round 24 verified for the k-scaled detector that the residual after subtracting \(s=2,1\) main terms approaches smooth \(F(\frac12-it)\), with null spectra at \(\gamma_1,\gamma_2,\gamma_3\).
- The correct detector uses the **primitive tree** \(Z_{\mathcal T}(s)=T(s/2)\) in Euclidean height, whose poles are at \(s=\rho_j\) because of \(1/\zeta(s)\):
  \[
  C_j=\operatorname*{Res}_{s=\rho_j}Z_{\mathcal T}(s)
  =\frac{\zeta(\rho_j/2)L(\rho_j/2,\chi_{-4})}{2(1+2^{-\rho_j/2})\zeta'(\rho_j)}
  \quad\text{(simple/non-cancellation)},
  \]
  \[
  P_{\mathcal T}(X,t)=\sum_{\mathcal T,\ c\le X^2}c^{-1/4}e^{it\log\sqrt c},\qquad
  R_{\mathcal T}=P_{\mathcal T}-\frac1\pi\frac{X^{3/2+it}}{3/2+it}.
  \]
  This has a Perron resonance \(C_j\log X\) at \(t\approx\gamma_j\). Round 24 found all six strongest peaks within \(0.075\) of \(\gamma_1,\ldots,\gamma_6\) at \(X=1000\) (Fisher \(p\approx0.0024\)); it is a finite-\(X\) observation, not a proof, and needs \(C_j\ne0\). The log-weight variant gives \(C_j(\log X)^2\) peaks.

### F3. Section 5.1 and table row 6: area is \(B_2/C_2\), not \(\mathfrak{su}(3)\) (lines 125–130)

\(\Delta=mn(m^2-n^2)=dn(d+n)(d+2n)\) with \(d=m-n\). This quartic is the \(B_2\) (dually \(C_2\)) positive-root product, not the \(\mathfrak{su}(3)=A_2\) cubic \(xy(x+y)\). The parenthetical “\(xy(x+y)\) under \(x=m-n,y=2n\)” omits two linear factors. The exact identity is
\[
Z_\Delta(s)=\frac{\xi_{B_2}(s)}{(1+2^{-2s})\zeta(4s)},\qquad
\xi_{B_2}(s)=\sum_{d,n\ge1}[dn(d+n)(d+2n)]^{-s}.
\]
Its abscissa is \(\sigma_a=1/2\) (main poles \(s=1/2,1/3\)), not \(1\); after \(\alpha=1/2\) (height \(\sqrt\Delta\)) the abscissa becomes \(1\). Poles at \(\rho/4\) (on \(\Re s=1/8\) under RH) require non-cancellation; local poles lie on \(\Re s=0\) where \(1+2^{-2s}=0\). Checks: \(Z_\Delta(2)=1/34\), \(Z_\Delta(4)=1437/1859138\), \(\xi_{B_2}(2)=\pi^8/302400\) (`output_round25_audit.txt` §5).

### F4. Section 5.2: wrong branch growth and overclaimed dynamics (lines 131–132)

- Along \(B^n(3,4,5)\), exact Binet growth is
  \[
  c_{B^n}=\alpha\lambda^n+\beta\lambda^{-n},\quad \lambda=3+2\sqrt2,\quad
  \alpha=\frac{10+7\sqrt2}{4}=4.9748737\ldots,\quad \beta=\frac{10-7\sqrt2}{4},
  \]
  with recurrence \(c_{n+1}=6c_n-c_{n-1}\), sequence \(5,29,169,\ldots\). The paper's \(1/(2\sqrt2)\) coefficient is off by \(\approx14\).
- Pure \(A^n,C^n\) are parabolic with exact \(c_A(n)=2n^2+6n+5\), \(c_C(n)=4n^2+8n+5\); leading constants \(2,4\), not both \(4d^2\).
- Mixed words avoiding \(B\) are hyperbolic: \(CA\) has per-letter rate \(2+\sqrt3\). Exact branch zetas: \(B\) has abscissa \(0\) and poles \(s=-2k+2\pi i m/\log\lambda\); \(A,C\) have abscissa \(1/2\) with residues \(1/(2\sqrt2),1/4\); alternating \(CA\) has abscissa \(0\) with poles on every line \(\Re s=-k\) (constant term \(1/3\)). The avoiding-\(B\) subtree has numerical pressure abscissa \(\sigma_{AC}\approx0.827\) with rigorous window \([\log2/\log\lambda,1]=[0.393,1]\).
- “Bridges Ruelle operators, Selberg zeta functions, and Ihara zeta functions” is unsupported as stated. Depth pressure is a finite-alphabet matrix-cocycle/Ruelle operator, distinct from the \(PSL_2(\mathbb Z)\) Mayer/Selberg operator. Round 24 found no new Maass/Selberg eigenvalues; ideal silver poles \(\Re s=0.6232,\ 2\pi/\log\lambda=3.5644\) do not match the Maass \(r_j\).

### F5. Section 5.3: “\(h(-D)\)-component forest” is false (lines 133–134)

Primitive solutions of \(a^2+Db^2=c^2\) correspond to split-only ideals \(\mathfrak a\) with \([\mathfrak a]^2=1\), i.e. classes in \(G[2]=\operatorname{Pic}(\mathcal O)[2]\), not \(h\) arbitrary classes. With \(G=\operatorname{Pic}(\mathcal O)\), \(q=h/|G[2]|\), \(w_D=|\mathcal O^\times|\),
\[
S_D^{\mathrm{odd}}(s)=\frac{w_D}{q}\sum_{\chi\in(G/G[2])^\vee}A_\chi(s),\qquad
A_\chi(s)=\prod_{p\ \mathrm{split}}\frac{1-p^{-2s}}{(1-\chi(\mathfrak p)p^{-s})(1-\chi(\bar{\mathfrak p})p^{-s})},
\]
full series for \(D\equiv1,2\pmod4\), plus a separate conductor-2 even sector for \(D\equiv3\pmod4\). For \(D=5\), \(h(-20)=2\), \(G=C_2\), \(G[2]=G\), so \(q=1\): the total sees only the trivial character, \(S_5(s)=2\zeta(s)L(s,\chi_{-20})/[(1+2^{-s})(1+5^{-s})\zeta(2s)]\), and there is no canonical two-tree forest. \(D=3,7\) have class number \(1\) yet nonzero even-height sectors. The only verified honest generalized tree is \(D=2\) (Cha–Nguyen–Tauber, checked \(c\le300\)); \(D=3\) has no standard-algorithm tree and \(D=5,7\) no known finite-root ternary tree. Class-field links belong to the ideal-pair theorem \(Q_k(s)=\sum_l\zeta_l(4s)P_{k-l}(s)\), \(L_K(s,\chi)=\widehat Q(\chi;s/4)/\widehat P(\chi;s/4)\); literal Pythagorean height is not an ideal invariant.

### F6. Section 5.4: Eisenstein/Shimura/BSD claim false (lines 135–136)

\(\theta_3(q)^3=1+6q+\cdots\) is weight-\(3/2\) **Eisenstein** (\(r_3(n)=12H(4n)\)); its Shimura lift is weight-2 Eisenstein, not an elliptic cusp form, and no central \(L\)-value/BSD link exists. Exact series:
\[
Z(s)=\sum_{d\ \mathrm{odd}}P(d)d^{-s}=\frac{6\zeta(s-1)(1-2^{1-s})}{\beta(s)},\qquad
F(s)=\sum_{d\ge1}r_3(d^2)d^{-s}=\frac{6\zeta(s-1)\zeta(s)(1-2^{1-s})}{\beta(s)},
\]
\(P(d)=6g(d)\) for odd \(d\), \(g(p^a)=p^{a-1}(p-1)\) \((p\equiv1)\), \(p^{a-1}(p+1)\) \((p\equiv3)\). Primitivity in spinor form needs Gaussian gcd \(1\) and \(d\) odd (rational gcd \(1\) insufficient). \(\operatorname{Res}_{s=2}Z=3/G\); \(Z(3)=24/\pi\), \(Z(5)=96/(5\pi)\), \(Z(0)=1\), \(Z(-2)=7/10\). Solutions with \(d\le41\) form one connected component with cycles, not a ternary tree. Script is `pythagorean_zeta_round24_quads.py`.

### F7. Section 5.5: 3SUM/VP–VNP overclaim (lines 137–138)

There is no reduction from factoring to 3SUM or VP vs VNP; the 3SUM hypothesis is refuted by the October-2026 Alman–Vassilevska Williams result formalized in `3sum-apsp`, making the old conditional vacuous. What is machine-checked is an **unconditional, class-restricted** \(\sqrt N\) barrier for modular collision/r-SUM enumeration schemes (`results/collision-factoring-barrier.md`). It does not rule out general factoring (GNFS is \(2^{\tilde O(n^{1/3})}\ll2^{n/2}\)); VP vs VNP is a separate circuit bridge, not a factoring reduction. State only this barrier and no factoring attack.

## 2. Table errors (lines 139–155)

- **Row 1 (tree \(c^{-s}\)):** generating function is now correct. “Zeros at \(\frac12+i\gamma_k\)” is false: \(T(\rho)=-\frac12\). Missing main pole \(s=1\) (residue \(1/(2\pi)\)). Poles are at \(s=\rho/2\) (\(\Re s=1/4\) under RH, non-cancellation) and local \(\Re s=0\); no \(\zeta\)-zero poles on \(\Re s=1/2\) for unscaled \(T\).
- **Row 2 (tree \(\sqrt c\)):** displayed algebra is equivalent to the correct form, but singularities omit the main pole \(s=2\) (residue \(1/\pi\)) and state “poles at \(\frac12+i\gamma_k\)” unconditionally. Say “poles at nontrivial zeros \(\rho\) of \(\zeta\) (on \(\Re s=1/2\) under RH, non-cancellation), plus local poles on \(\Re s=0\)”.
- **Row 3 (linear multiples):** \(\zeta(s)Z_{\mathcal T}(s)\) is correct for all integer triples; double \(\zeta\) pole at \(s=1\), \(\rho/2\) poles remain under RH.
- **Row 4 (quadratic/parameter multiples):** \(\zeta(2s)Z_{\mathcal T}(s)\) is correct but these are only \((k^2a,k^2b,k^2c)\), not all triples; \(1/\zeta(2s)\) poles cancel, but the \(s=1\) pole and local \(\Re s=0\) poles remain.
- **Row 5 (completed lattice):** correct; zeros at ζ zeros and \(L\) zeros, pole \(s=1\) residue \(\pi\).
- **Row 6 (area):** replace \(\mathfrak{su}(3)\) by \(B_2/C_2\), formula by \(\xi_{B_2}(s)/[(1+2^{-2s})\zeta(4s)]\), abscissa \(1\) by \(1/2\) (or note \(1\) after \(\alpha=1/2\) scaling).

## 3. Minor/fixable issues

- Abstract and Section 2 “critical lines” conflate zeros of numerator factors with singular lines of the tree. Rephrase via poles of \(1/\zeta(ds)\); location \(\Re s=1/(2d)\) is conditional on RH. Main pole of \(T\) is \(s=1\).
- Line 105 prints \(T(2)=0.05684015\); true value is \(6G/\pi^2-\frac12=0.056840309066158244\ldots\).
- Line 130 conflates \(\mathfrak{su}(3)\), \(B_2/C_2\), and \(G_2\); area is \(B_2/C_2\), while \(G_2\) is a different Eisenstein area-times-side identity.
- Abstract's “residue subtraction and smooth Mellin kernels resolve \(O(\ln X)\) zero resonances” must be replaced by the corrected primitive-tree detector.
- Section 6 path `BerggrenHyperbolicGeodesics.lean` is under `lean/catalog-additions/Computation/`, not `BerggrenZeta/`.

## 4. Lean/formal-verification audit (Section 6)

- `lean/berggren-zeta/BerggrenZeta/ClosedForm.lean` exists, has no `sorry`/`admit`/`axiom`/`native_decide`, and proves only \(\sum_n f(s,n)=\zeta(s)L(s,\chi_4)/((1+2^{-s})\zeta(2s))\) for \(\Re s>1\), i.e. the Euler-product identity for \(2T(s)+1\). Its README lists as unformalized: tree-node bijection, legs/twists, class-group theorem, area/\(B_2\) identity, continuation past \(\Re s=1/2\), and residue \(1/(2\pi)\). Do not claim the tree or analytic closed form is formalized.
- `lean/catalog-additions/Computation/BerggrenHyperbolicGeodesics.lean` exists and is source-clean of forbidden keywords; it proves hyperbolic distance/ring/hypercycle facts, not zeta continuation or Maass spectra.
- `lean/rational-scale/RationalScale/` exists with no `sorry`/`admit`/`axiom`/`native_decide`; declarations checked on standard axioms. **Erratum:** `RootSystemHeightZeta.lean` encodes the pre-audit transposed non-simply-laced tables for \(C_2,G_2,B_2,B_3,C_3\); those named formulas must not be cited as true until corrected (`ERRATA.md` §1). Abstract face-sum framework, \(A\)-type, \(A_3,\omega_2\), \(D_4\), and the rank-2 Catalog bridge are unaffected. `BoundaryCorrection.lean` does not exist (roadmap only).
- `lean/gln-artin/GlnArtin/` exists and is source-clean of `sorry`/`admit`/`axiom`/`native_decide`; standard axioms per Round-23 audit. Limits: Hilbert fields are existential, class numbers of \(\mathbb Q(\sqrt{-5}),\mathbb Q(\sqrt{-23})\) are conditional, and no analytic \(L\)-functions or Chebotarev/Frobenius compatibility.
- `lean/mzv/Mzv/ShuffleTwoTwo.lean` uses `native_decide` (`Lean.ofReduceBool`, `Lean.trustCompiler`); weight-12/16 MZV certificates are 90-digit/PSLQ-conditional, and only 7 of 9 weight-16 quotient dimensions are new. Do not say “all verified” without this scope.
- External family-384 ERH is a kernel-checked snapshot (Round 13, standard axioms) but gives only zero location, not \((L^*)\), simplicity, non-cancellation, or explicit-formula convergence.

## 5. True statements worth keeping

1. Rational Scale Principle \(Z_{H^\alpha}(s)=Z_H(\alpha s)\) and line transport (conditional locations).
2. Exact D4 boundary-ray identity \(Z_{\mathrm{prim}}(s)=4+4\cdot2^{-s}+8(1+2^{-s})\zeta_{\mathcal T}(s)\) and closed form \(T(s)=\frac1{2(1+2^{-s})}(\zeta(s)L(s,\chi_4)/\zeta(2s)-1-2^{-s})\).
3. Corrected isolation quotient with \(\zeta(2s)\), honestly labelled a Gaussian-lattice quotient.
4. Square-root-height pole theorem with residue \(C_j\), under simplicity/non-cancellation; no RH proof.
5. Corrected primitive-tree spectral detector and finite-\(X\) 6/6 alignment; structural failure explanation for old detectors.
6. Area = parity-filtered \(B_2/C_2\) Witten quotient \(\xi_{B_2}(s)/[(1+2^{-2s})\zeta(4s)]\), special values, pole picture.
7. Exact depth-branch zetas, word classification, avoiding-\(B\) pressure estimates, non-identification with Maass/Selberg spectra.
8. Generalized-forms character formula and conductor-2 even sector; honest distinction from a forest.
9. Exact quadruple zeta \(Z(s)=6\zeta(s-1)(1-2^{1-s})/\beta(s)\), primitive spinor criterion, Eisenstein/no-BSD verdict.
10. Class-restricted collision-factoring \(\sqrt N\) barrier and honest scope.

## 6. Line-by-line quick index

- **Lines 23–28 (abstract):** norm-indexed tree formula OK; spectral \(O(\ln X)\) zero-resonance and smooth-kernel claim false (F2); \(\mathfrak{su}(3)\) area claim false (F3); “class-number forests” misleading (F5); quadruples Shimura/BSD false (F6).
- **Lines 29–41 (introduction):** Euclidean/Berggren matrices and Lorentz embedding correct; “core discoveries verified” too strong given remaining errors.
- **Lines 42–55 (Rational Scale Principle):** definition and Proposition 2.1 correct as meromorphic reparametrization; no issue except conditional nature of pole locations.
- **Lines 56–58 (critical-line remark):** conflates zeros of numerator factors with singular lines; correct after rewriting in terms of poles of \(1/\zeta(ds)\) and RH-conditional locations (minor section 3).
- **Lines 59–68 (definitions):** norm-indexed lattice/primitive/tree definitions correct; convergence \(N^{-\sigma}\) on \(m^2+n^2\le X\) is \(O(X)\) lattice points, so \(\Re s>1\) correct.
- **Lines 69–94 (Theorem 3.1):** (1) Dedekind product/pole residue correct; (2) primitivity sieve correct; (3) D4 boundary-ray formula and proof correct; (4) linear/quadratic completions correct, but quadratic subset is not all triples (clarify).
- **Lines 98–103 (Corollary 3.2):** missing \(1/\zeta(2s)\) factor is fatal (F1).
- **Lines 104–106 (s=2 remark):** exact value \(6G/\pi^2-1/2\) correct; printed decimal wrong in last digits; “first seven plus tail” is numerical illustration only.
- **Lines 107–123 (Section 4):** log-derivative identity for full lattice is correct in norm variable; Eq. (12)/(13) misdescribe tested detector; zero-to-pole inference false; replace with primitive-tree detector (F2).
- **Lines 125–130 (Section 5.1):** wrong Witten type, wrong polynomial, wrong abscissa; replace by \(B_2/C_2\) quotient (F3).
- **Lines 131–132 (Section 5.2):** wrong B-branch constant; A/C constants wrong; mixed/avoiding-\(B\) and Selberg/Maass overclaims (F4).
- **Lines 133–134 (Section 5.3):** naive \(h(-D)\)-component forest false; \(D=5\) example invalid; replace by \(G[2]\) character formula (F5).
- **Lines 135–136 (Section 5.4):** Hurwitz/quaternion parametrization is fine in spirit; Eisenstein/Shimura/BSD claim false; replace by exact zeta and no-BSD statement (F6).
- **Lines 137–138 (Section 5.5):** factoring barrier overclaimed; 3SUM is refuted and VP–VNP unrelated; restrict to collision-enumerator barrier (F7).
- **Lines 139–155 (Table):** row 1 zeros wrong/missing pole \(s=1\); row 2 missing main pole and RH hypothesis; rows 3–4 need subset labels; row 5 correct; row 6 area wrong (section 2).
- **Lines 156–158 (Lean/conclusion):** file paths/scope overstated; errata and native_decide must be noted; no analytic/spectral/quadruple/class-field claims are formalized (section 4).
- **Lines 159–164 (references):** existing references are real; add only verified classical/report references if needed.

## 7. Reproducible numerical checks (`output_round25_audit.txt`)

- \(Z_{\mathbb Z[i]}(2)=4\zeta(2)L(2,\chi_{-4})=6.0268120397\ldots\), \(Z_{\mathrm{prim}}(2)=5.5684030907\ldots\).
- \(T(2)=0.056840309066158244\ldots\); direct seeds \(c\le 200000\) give \(0.0568395130\ldots\) (consistent \(O(1/X)\) tail).
- Corollary printed quotient at \(s=2\): \(1.5325891897\ldots\) vs \(\zeta(2)=1.6449340668\ldots\); corrected quotient matches.
- Area: \(Z_\Delta(2)=0.029411764705882353\ldots=1/34\), \(Z_\Delta(4)=1437/1859138\), \(Z_\Delta(2)\) direct seed sum agrees; \(\xi_{B_2}(2)=\pi^8/302400\).
- Depth: \(c_{B^n}\) Binet gives \(29,169\) for \(n=1,2\); \(c_A(0..3)=5,13,25,41\), \(c_C=5,17,37,65\).
- First corrected residue: \(C_1=0.6007048571+0.6406760953i\), \(|C_1|=0.8782438070\), matching Round 24.
- Quadruple: \(Z(3)=24/\pi\), \(Z(5)=96/(5\pi)\), \(Z(4)=21\zeta(3)/(4\beta(4))\), pole at \(s=2\) residue \(3/G=3.2752321911\ldots\).

## 8. Summary

| Item | Issue in revised paper | Fix |
|---|---|---|
| Section 3 identities | Correct | Keep; note parity/signs |
| Corollary 3.2 | Missing \(\zeta(2s)\) (fatal) | Correct numerator |
| \(T(2)\) | Rounded \(0.05684015\) | \(0.0568403091\ldots\) |
| Section 4 spectral | Zero/pole confusion; wrong \(S_{\rm raw}\) | Primitive detector + failure analysis |
| Section 5.1/table 6 | Wrong root system/polynomial/abscissa | \(B_2/C_2\), \(\xi_{B_2}/[(1+2^{-2s})\zeta(4s)]\), \(\sigma_a=1/2\) |
| Section 5.2 | Wrong B constant/A-C growth; Maass overclaim | Exact Binet; branch zetas; no Maass |
| Section 5.3 | False forest=h | \(G[2]\) character formula; D=5 |
| Section 5.4 | False Shimura/BSD | Exact Eisenstein zeta; no BSD |
| Section 5.5 | 3SUM/VP–VNP overclaim | Class-restricted barrier only |
| Table | Rows 1,2,6 wrong | Rebuilt |
| Lean Section 6 | “All verified” overstatement | Exact files/scope; errata; native_decide |

**Bottom line:** keep the corrected algebra and branch/quadruple/formula results; repair/retract spectral, area, depth, forest, BSD, factoring, table, and Lean-overclaim text. See `paper/pythagorean-trees-rational-scaling-audited.tex`.
