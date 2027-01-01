# Line-by-line mathematical audit of `round24/paper-submitted.tex`

**Auditor:** subagent (Round 24)  
**Date:** 2026-12-31  
**Files checked:** `round24/paper-submitted.tex`, `round24/suggested-directions.md`, `results/berggren-zeta-closed-form.md`, `results/eisenstein-and-class-number-bridges.md`, `results/all-sides-and-class-number-three.md`, `results/area-witten-and-general-proof.md`, and the earlier `paper/` notes (`explicit-formula-note.md`, `quarter-scaled-zeros-paper.md`, `rational-scale-principle-paper.md`).  
**Numerical verification:** `experiments/pythagorean_zeta_round24_audit.py` → `experiments/output_round24_audit.txt` (mpmath 35 digits; numpy for the detector test).


## 0. Executive verdict

The submitted paper is **not mathematically correct as written**. Its central claims fail because of a pervasive scaling error (`s` versus `s/2`, i.e. norm exponent `u` versus Euclidean-height exponent `s=2u`), compounded by a false primitive-tree identity and an invalid detector. With the paper's own definitions (Eq. (6), line 56), the true identities are:

\[
\begin{aligned}
Z_{\mathbb Z[i]}(s)&=\sum_{(m,n)\ne(0,0)}(m^2+n^2)^{-s/2}
   =4\zeta(s/2)L(s/2,\chi_{-4}), &&\operatorname{Re}s>2,\\
Z_{\mathrm{prim}}(s)&=\frac{Z_{\mathbb Z[i]}(s)}{\zeta(s)}
   =\frac{4\zeta(s/2)L(s/2,\chi_{-4})}{\zeta(s)}, &&\operatorname{Re}s>2,\\
Z_{\mathcal T}(s)&=\sum_{(a,b,c)\in\mathcal T}c^{-s/2}
  =\frac12\left(\frac{\zeta(s/2)L(s/2,\chi_{-4})}
      {(1+2^{-s/2})\zeta(s)}-1\right), &&\operatorname{Re}s>2.
\end{aligned}
\tag{A}
\]

Thus:

1. **Eq. (7) is mis-scaled.** It should read \(4\zeta(s/2)L(s/2,\chi_{-4})\), not \(4\zeta(s)L(s,\chi_{-4})\). At \(s=4\) the claimed RHS is \(4.28143\ldots\) while the direct lattice sum and the correct value are \(6.0268\ldots\) (ratio \(1.40766\)).
2. **Eq. (9) is false.** Primitive restriction does **not** cancel \(\zeta\) to isolate \(L(s,\chi_{-4})\): it gives \(4\zeta(s/2)L(s/2,\chi_{-4})/\zeta(s)\). At \(s=4\) this is \(5.56840\ldots\), versus the claimed \(4L(4,\chi_{-4})=3.95578\ldots\).
3. **Eq. (13) is false.** The correct tree identity is the third line of (A), not \(2L(s,\chi_{-4})/(1+2^{-s/2})\).
4. **The quotient claim is mis-stated.** For the paper's own \(\mathcal T_{\mathrm{all}}=\{k\cdot(a,b,c)\}\) (line 80), one has
   \[
   Z_{\mathcal T_{\mathrm{all}}}(s)=\sum_{\mathcal T}\sum_{k\ge1}(kc)^{-s/2}
   =\zeta(s/2)Z_{\mathcal T}(s),\qquad
   \frac{Z_{\mathcal T_{\mathrm{all}}}(s)}{Z_{\mathcal T}(s)}=\zeta(s/2),
   \tag{B}
   \]
   not \(\zeta(s)\). The paper's own proof (Eq. (14), line 103) proves (B); line 105 then substitutes a different, **square-scaled** family \(C=k^2c\), which is **not** all Pythagorean triples.
5. **The table is wrong in every row.** Row 139 and row 140 display functions that do not agree with direct tree sums (factors \(25.7\)–\(27.8\) off at \(s=2,4\), respectively); row 141 displays a function that is not either the all-triples series or the square-scaled series; row 142 gives \(\zeta(s)\) only for the artificial square-scaled family, and its zeros are the (unknown-location) nontrivial zeros \(\rho_k\), not proved to be \(\frac12+i\gamma_k\) without RH.
6. **The logarithmic-derivative identities are false under the paper's definitions.** Eq. (16) omits the factor \(1/2\) and uses \(s\) where \(s/2\) is required; Eq. (17) is not the correct isolation identity. The correct identity is given in §4 below.
7. **The spectral detector Eq. (18) is not derived from the explicit formula and fails numerically.** It is essentially a partial sum of the Dirichlet series \(\zeta(s)Z_{\mathcal T}(s)\) at \(s=1/2+it\); that series has no pole on \(\operatorname{Re}s=1/2\). In the implemented test (\(X=120\)), \(S(\gamma_1;X)=-46.1\) is not even a local maximum, while all largest local maxima occur at \(t\approx 2.84,4.18,5.52,\ldots\) unrelated to Riemann zeros.

The salvageable content is modest (§6): a **true square-root-height pole theorem** (poles of \(Z_{\mathcal T}(s)\) at nontrivial zeros \(\rho\), with residue and non-cancellation caveat), plus corrected (A), (B), and the log-derivative identity. These are reparametrizations of the known unscaled closed form in `results/berggren-zeta-closed-form.md`; the isolation, table, and detector should be withdrawn.


## 1. Exact ground truth and notation

Put \(\chi=\chi_{-4}\), \(L(u)=L(u,\chi)\), and use the **norm exponent** \(u\) first.

For \(\operatorname{Re}u>1\):

\[
\begin{aligned}
D(u)&:=\sum_{z\in\mathbb Z[i]\setminus\{0\}}N(z)^{-u}
      =\sum_{N\ge1}r_2(N)N^{-u}=4\zeta(u)L(u),\\
P(u)&:=\sum_{\substack{z\in\mathbb Z[i]\setminus\{0\}\\ \gcd(\operatorname{Re}z,\operatorname{Im}z)=1}}N(z)^{-u}
      =\frac{D(u)}{\zeta(2u)}=\frac{4\zeta(u)L(u)}{\zeta(2u)},\\
T(u)&:=\sum_{(a,b,c)\in\mathcal T}c^{-u}
      =\frac12\left(\frac{\zeta(u)L(u)}{(1+2^{-u})\zeta(2u)}-1\right).
\end{aligned}
\tag{1}
\]

These are classical/known: the Dedekind factorization is classical; \(P=D/\zeta(2u)\) is the primitive-lattice Möbius identity (degree 2); \(T\) is Theorem 1.1 / `berggren-zeta-closed-form.md`, Eq. (3) lines 46–54. The parity/local-factor relation is exactly

\[
P(u)=(1+2^{-u})(4+8T(u)).
\tag{2}
\]

The \(4\) in (2) is the four units \(\pm1,\pm i\) (the axis points of norm 1); the \(8\) is the dihedral/orbit size of a generic primitive odd-norm Gaussian integer; the factor \(1+2^{-u}\) is the both-odd parity sublattice \(z=(1+i)w\). This is the precise content of the paper's informal line 97, which omitted the units and the subtraction of \(1/2\).

Now set \(u=s/2\). Then \(D(s/2)=Z_{\mathbb Z[i]}(s)\), \(P(s/2)=Z_{\mathrm{prim}}(s)\), \(T(s/2)=Z_{\mathcal T}(s)\), and (A) follows immediately from (1)–(2). Note \(D(s/2)=\zeta(s)(1+2^{-s/2})(4+8Z_{\mathcal T}(s))\), i.e.

\[
Z_{\mathbb Z[i]}(s)=\zeta(s)\bigl(1+2^{-s/2}\bigr)\bigl(4+8Z_{\mathcal T}(s)\bigr).
\tag{3}
\]

Equation (3) is the exact replacement for the paper's Eq. (9) and Eq. (13).


## 2. Section-by-section line audit

### 2.1 Abstract and Introduction (lines 23–42)

- **Abstract, “completed lattice sum over all integer right triangles factors as \(\zeta_{\mathbb Q(i)}(s)=4\zeta(s)L(s,\chi_{-4})\)”**: false in two ways. (i) The object summed over Gaussian lattice points is not “all integer right triangles” (it includes axes, both parities, and all signs); the right-triangle series is \(T\). (ii) With height \(\sqrt c\), the exponent on the norm is \(s/2\), so the correct factorization is \(4\zeta(s/2)L(s/2,\chi_{-4})\).
- **Abstract, “restricting to primitive triples cancels \(\zeta(s)\) ... isolating \(L(s,\chi_{-4})\) up to local factors at \(p=2\)”**: false. \(P(s/2)=4\zeta(s/2)L(s/2)/\zeta(s)\); the denominator is \(\zeta(s)\), not a cancellation of the numerator. There remains a full \(\zeta(s/2)\), and a denominator \(1/\zeta(s)\).
- **Abstract, “quotient ... recovers \(\zeta(s)\) cleanly”**: see §2.3 and (B). With the stated \(\mathcal T_{\mathrm{all}}\) the quotient is \(\zeta(s/2)\).
- **Abstract, “Mellin–Fourier spectral transforms ... sharp resonance peaks directly at \(\gamma_k\)”**: unsupported and numerically contradicted (§5).
- **Line 41, “quarter-scaled zeros along \(\operatorname{Re}(s)=1/4\) arising from \(\zeta(2s)\)”**: the singularities at \(s=\rho/2\) are **poles**, not zeros, and they are **half-scaled**, not quarter-scaled: \(\rho=\frac12+i\gamma\) gives \(s=\frac14+i\gamma/2\). The term “quarter-scaled zeros” belongs to degree-\(d=4\) area examples (`quarter-scaled-zeros-paper.md`), not to the degree-\(2\) hypotenuse. The closed form is \(T(s)=\frac12[\zeta(s)L(s)/((1+2^{-s})\zeta(2s))-1]\), which has its main pole at \(s=1\) (not visible in the erroneous table row 139) and poles at \(\rho/2\) (subject to non-cancellation).
- **Line 44–48, Rational Scale Principle**: the formal substitution \(Z_\alpha(s)=\sum(H^\alpha)^{-s}=Z(\alpha s)\) is correct. Consequently, poles at \(s_0\) move to \(s_0/\alpha\). For \(\alpha=1/2\), the unscaled poles at \(\rho/2\) move to \(\rho\); this is the true pole theorem, not a cancellation. The paper does not apply this consistently: its Eq. (7) forgets the halving, while its Eq. (8)–(9) then treats \(\zeta(s)\) as if it were the numerator factor.

### 2.2 Section 2 and Eq. (7)–(8) (lines 54–72)

- **Eq. (6) (line 57)** defines \(Z_{\mathbb Z[i]}(s)=\sum (m^2+n^2)^{-s/2}\) for \(\operatorname{Re}s>2\). This definition and its convergence domain are correct.
- **Eq. (7) (line 63)** is false by the factor \(s\mapsto s/2\). The classical identity is
  \[
  \sum_{(m,n)\ne(0,0)}(m^2+n^2)^{-u}=4\zeta(u)L(u,\chi_{-4}),
  \]
  so with \(u=s/2\) the RHS is \(4\zeta(s/2)L(s/2,\chi_{-4})\). Numerical check (`output_round24_audit.txt` §A): at \(s=4\), direct lattice \(=6.02526\) (box \(45\), tail \(-0.00155\)), correct \(=6.026812\), paper RHS \(=4.281431\). At \(s=5\), direct \(=5.090235\), correct \(=5.090258\), paper \(=4.131775\).
- **Eq. (8) (line 66)** correctly defines the character values at primes. No error there.

### 2.3 Theorem 3.1 and proof (lines 75–106)

- **Eq. (9) (line 77)** claims \(Z_{\mathrm{prim}}=Z_{\mathbb Z[i]}/\zeta(s)=4L(s,\chi)\). The first equality is correct because scaling a lattice point by \(d\) contributes \(d^{-s}\) when the norm exponent is \(s/2\). But the resulting value is \(4\zeta(s/2)L(s/2,\chi)/\zeta(s)\), not \(4L(s,\chi)\). Eq. (9) is false (`output_round24_audit.txt` §B: at \(s=4\), correct \(5.568403\), claimed \(3.955778\)).
- **Eq. (12) (line 93)**, the Möbius step \(Z_{\mathbb Z[i]}(s)=\zeta(s)Z_{\mathrm{prim}}(s)\), is correct.
- **Line 97**: the informal orbit count is structurally right, but it must give
  \[
  Z_{\mathrm{prim}}(s)=(1+2^{-s/2})(4+8Z_{\mathcal T}(s)),
  \]
  not merely a factor \(1/(2(1+2^{-s/2}))\) times \(Z_{\mathrm{prim}}\). The omitted units contribute \(4\), and the generic orbit contributes \(8\); their omission is the source of the false \(-1/2\) and false constants in Eq. (13).
- **Eq. (13) (line 99)** is false. Correct:
  \[
  Z_{\mathcal T}(s)=\frac{1}{8}\left(\frac{Z_{\mathrm{prim}}(s)}{1+2^{-s/2}}-4\right)
  =\frac12\left(\frac{\zeta(s/2)L(s/2,\chi)}{(1+2^{-s/2})\zeta(s)}-1\right).
  \]
  Numerical check (§C): at \(s=4\), direct tree sum \(0.05683925\), correct \(0.05684031\), claimed row/eq value \(1.58231\) (factor \(27.84\)). At \(s=3\), direct \(0.193197\) (tail \(\sim 8\times10^{-4}\)), correct \(0.194019\), claimed \(1.43171\) (factor \(7.38\)).
- **Eq. (14) (line 103)** is correct for the stated \(\mathcal T_{\mathrm{all}}\): \(Z_{\mathcal T_{\mathrm{all}}}(s)=\zeta(s/2)Z_{\mathcal T}(s)\). Therefore **Eq. (11) (line 87) and the theorem statement are false for the defined \(\mathcal T_{\mathrm{all}}\)**: the ratio is \(\zeta(s/2)\), verified numerically at \(s=3\) (\(2.612375=\zeta(3/2)\)).
- **Line 105** changes the object. For the square-scaled family \(\sum_{\mathcal T}\sum_{k\ge1}(k^2c)^{-s/2}\) one indeed gets \(\zeta(s)Z_{\mathcal T}(s)\), but this is not \(\mathcal T_{\mathrm{all}}=\{k(a,b,c)\}\); it misses ordinary multiples such as \(2(3,4,5)=(6,8,10)\) (multiplier \(2\), not a square). Conversely its member \((9,12,15)\) is in \(\mathcal T_{\mathrm{all}}\) as a \(k=3\) multiple, but not in the square-scaled family. If the author wishes to keep the “quadratic” series, define it separately as
  \[
  Q(s):=\sum_{\mathcal T}\sum_{k\ge1}(k^2c)^{-s/2}=\zeta(s)Z_{\mathcal T}(s)
  =\frac12\left(\frac{\zeta(s/2)L(s/2,\chi)}{1+2^{-s/2}}-\zeta(s)\right),
  \tag{4}
  \]
  and do not call it all Pythagorean triples. Note \(Q(\rho_1)=0.3906+0.5767i\ne0\), so even \(Q\) does **not** vanish at Riemann zeros (contrary to table row 141); the hypothetical zeros of the erroneous row-141 formula are artifacts of its false \(\zeta(s)L(s,\chi)\) factor.

### 2.4 Section 4, Proposition 4.1 and Eqs. (16)–(17) (lines 115–125)

- **Eq. (16) (line 119)** claims
  \[
  -\frac{Z'_{\mathbb Z[i]}(s)}{Z_{\mathbb Z[i]}(s)}
  =-\frac{\zeta'(s)}{\zeta(s)}-\frac{L'(s,\chi)}{L(s,\chi)}
  =\sum_{n\ge1}\frac{\Lambda(n)(1+\chi(n))}{n^s}.
  \]
  With the paper's definition \(Z_{\mathbb Z[i]}(s)=4\zeta(s/2)L(s/2,\chi)\), the correct formulas are
  \[
  -\frac{Z'_{\mathbb Z[i]}(s)}{Z_{\mathbb Z[i]}(s)}
  =-\frac12\frac{\zeta'(s/2)}{\zeta(s/2)}
   -\frac12\frac{L'(s/2,\chi)}{L(s/2,\chi)}
  =\frac12\sum_{n\ge1}\frac{\Lambda(n)(1+\chi(n))}{n^{s/2}}.
  \tag{5}
  \]
  The RHS of (5) converges for \(\operatorname{Re}s>2\). Numerical check at \(s=3\): LHS \(=0.6790378\), paper RHS \(=0.1322336\).
- **Eq. (17) (line 123)** is algebraically consistent with the paper's *false* Eqs. (7) and (13), but false for the defined functions. Using (3), \(D(s)=\zeta(s)(1+x)B(s)\), \(x=2^{-s/2}\), \(B(s)=4+8Z_{\mathcal T}(s)\), the exact identity is
  \[
  -\frac{\zeta'(s)}{\zeta(s)}
  =-\frac{Z'_{\mathbb Z[i]}(s)}{Z_{\mathbb Z[i]}(s)}
   -\frac{\ln2}{2}\frac{2^{-s/2}}{1+2^{-s/2}}
   +\frac{8Z'_{\mathcal T}(s)}{4+8Z_{\mathcal T}(s)}.
  \tag{6}
  \]
  At \(s=3\): left side \(=0.1648227\), RHS of (6) \(=0.1648227\) (difference \(5.6\times10^{-37}\)); the paper's Eq. (17) evaluated with its actual defined \(Z\)'s gives \(-0.92705\). The error is the missing factor \(8/(4+8Z_{\mathcal T})=2/(1+2Z_{\mathcal T})\) on the tree derivative and the wrong overall scaling.
- **Line 126, “every nontrivial zero \(\rho_k\) manifests as a simple pole of residue \(-1\) along the critical line”**: for \(-\zeta'/\zeta\) this is true at simple zeros, but the statement is conditional on simplicity and RH unless one says “at \(\rho_k\)” with \(\operatorname{Re}\rho_k\) not known. The paper has not proved RH. It should also distinguish trivial zeros and the pole at \(s=1\). The “Proposition” as stated therefore does not establish the claimed isolation.

### 2.5 Euler-product remark (lines 107–113)

Eq. (15) itself is correct:
\[
\zeta(s)L(s,\chi_{-4})
=\frac1{1-2^{-s}}\prod_{p\equiv1(4)}\frac1{(1-p^{-s})^2}
 \prod_{p\equiv3(4)}\frac1{1-p^{-2s}}.
\]
But the following sentence (line 112) is wrong for \(Z_{\mathcal T}\): \(Z_{\mathcal T}\) is not the Euler product of \(D/\zeta\); it equals \(\frac12[\zeta L/((1+2^{-s})\zeta(2s))-1]\), with an additive \(-1/2\). Dividing \(D(s)\) by \(Z_{\mathcal T}(s)\) gives \(\zeta(2s)(1+2^{-s})\) (up to the \(-1\) correction), not \(\zeta(s)\). If one divides \(D\) by \(P\) one gets \(\zeta(2s)\); if one divides \(D\) by the Euler part \(1+2T=1+2Z_{\mathcal T}\) (in the appropriate variable) one gets \((1+2^{-s})\zeta(2s)\), not \(\zeta(s)\). The only “pure \(\zeta\)” quotient is the tautological scalar-multiple quotient in the unscaled/unrescaled variable (or Eq. (4) for square-scaled triples); it does not “strip local factors from \(D\)” in the manner claimed.

### 2.6 Section 4 detector (lines 127–130) and Table (lines 131–145)

- **Eq. (18), line 128**: as noted, \(S(t;X)\) is the real part of a truncation of \(Q(1/2+it)=\zeta(1/2+it)Z_{\mathcal T}(1/2+it)\). By (4), \(Q(s)\) is analytic in \(\operatorname{Re}s>0\) except at \(s=1,2\); in particular it has **no pole on the critical line**. A raw partial sum of a Dirichlet series with positive coefficients has no mechanism producing peaks at zeta zeros; the standard explicit formula requires coefficients of \(-\zeta'/\zeta\) (von Mangoldt) and a contour/Perron derivation, neither of which is present. Numerical test (§G of output): for \(X=120\), \(S(\gamma_1;X)=-46.1\) (percentile \(0.106\), not a local max); the top local maxima in \(t\ge2\) are at \(t\approx2.84,4.18,5.52,\ldots\), all far from \(\gamma_j\). As \(X\) grows, \(S(\gamma_1;X)\) changes sign irregularly (\(-2.7,8.8,-18.3,30.7\) at \(X=20,40,80,160\)). This refutes the detector claim.
- **Table row 1 (line 139)**: metric \(c^{-s}\) is right; displayed \(\frac{2}{1+2^{-s}}\frac{L(2s,\chi)}{\zeta(2s)}\) is wrong; correct is \(\frac12[\zeta(s)L(s,\chi)/((1+2^{-s})\zeta(2s))-1]\). It also misses the main pole at \(s=1\). The pole location \(s=\frac14+i\gamma_k/2\) is correct for \(\rho_k/2\) under RH, but these are poles, not “zeros”.
- **Table row 2 (line 140)**: metric \(c^{-s/2}\) is right; displayed \(\frac{2}{1+2^{-s/2}}L(s,\chi)\) is wrong; correct is (A) line 3. “\(\zeta(s)\) cancels out cleanly” is false: \(\zeta(s)\) is in the denominator and produces the poles at \(\rho_k\).
- **Table row 3 (line 141)**: metric \((k^2c)^{-s/2}\) does not match \(\mathcal T_{\mathrm{all}}\) as defined; displayed \(\frac{2}{1+2^{-s/2}}\zeta(s)L(s,\chi)\) is wrong; correct for the square-scaled series is (4); “zeros at \(1/2+i\gamma_k\)” is false for \(Q\) (numerically \(Q(\rho_1)\ne0\)).
- **Table row 4 (line 142)**: the quotient \(\zeta(s)\) is valid only for the square-scaled series, not the stated all-triples quotient; the zeros are the nontrivial zeros \(\rho_k\) (location \(1/2+i\gamma_k\) is RH, not a theorem). Also the table gives no hypotheses on simplicity/non-cancellation.


## 3. What is classical, what is new, what is unsupported

**Classical / already in the repository or literature:**

- \(\sum_{z\ne0}N(z)^{-u}=4\zeta(u)L(u,\chi_{-4})\) (Gaussian Dedekind factorization; classical).
- Primitive-lattice Möbius inversion \(P(u)=D(u)/\zeta(2u)\); equivalently `d² | n` primitive representation counts (Nowak/Huxley–Nowak lineage; `rational-scale-principle-paper.md` §8.1).
- The unscaled Berggren tree closed form \(T(u)=\frac12[\zeta(u)L(u)/((1+2^{-u})\zeta(2u))-1]\) and its pole/continuation analysis (`results/berggren-zeta-closed-form.md` §3–4; already formalized in the `berggren-zeta` Lean project for the Euler product).
- Rational Scale Principle as a change of variable \(Z_\alpha(s)=Z(\alpha s)\); its pole-location consequence (simple reparametrization).
- Scalar-multiple quotient: for any primitive set with height \(c\), all scalar multiples have series \(\zeta(u)\) times primitive series in the \(c^{-u}\) variable. This is tautological (Euler product of the scaling monoid), not an analytic discovery.
- Perron/explicit formula for the primitive hypotenuse count in the \(c^{-u}\) variable already appears in `paper/explicit-formula-note.md` (poles at \(\rho/2\), error \(X^{1/4+\varepsilon}\) under RH); the area case appears in `quarter-scaled-zeros-paper.md`.

**New/unsupported in the submission:**

- The claimed isolation of \(\zeta(s)\) from the primitive lattice/tree by Möbius inversion: false.
- The cancellation of \(\zeta(s)\) in the \(\alpha=1/2\) primitive tree: false (it is in the denominator).
- The “full triples” series with zeros at Riemann zeros: false (from wrong scaling and wrong expression).
- The table rows and the spectral detector: false/unsupported.
- The assertion that all these are “exact bridges”: only the corrected identities (A), (B), (3), (4), (5), (6) are true, and they are direct algebraic reparametrizations of classical identities.

**Genuinely valid (modest) insight to preserve:** the **square-root-height pole theorem**: under its natural Euclidean-height variable \(s\), the primitive Berggren tree zeta \(Z_{\mathcal T}(s)\) has poles at the nontrivial zeros \(\rho\) of \(\zeta\), with residue (7) below. This is a true and perhaps useful packaging/observation, but it is an immediate substitution \(s\mapsto s/2\) in the known unscaled closed form, not a new isolation of \(\zeta\). It also requires a non-cancellation hypothesis and simplicity for the residue; only finitely many zeros have been numerically checked (first five numerators \(|\zeta(\rho/2)L(\rho/2,\chi_{-4})|\approx1.98,1.37,1.57,3.20,1.65\), all nonzero).


## 4. Corrected square-root-height pole theorem (the salvageable result)

**Theorem (corrected).** Let \(\mathcal T\) be the primitive Berggren tree, \(Z_{\mathcal T}(s)=\sum_{(a,b,c)\in\mathcal T}c^{-s/2}\), and \(\chi=\chi_{-4}\). For \(\operatorname{Re}s>2\),
\[
Z_{\mathcal T}(s)=\frac12\left(\frac{\zeta(s/2)L(s/2,\chi)}
{(1+2^{-s/2})\zeta(s)}-1\right),
\]
which continues meromorphically to \(\mathbb C\). It has a simple pole at \(s=2\) with residue \(1/\pi\), possible boundary poles from \(1+2^{-s/2}=0\) on \(\operatorname{Re}s=0\), and possible poles at trivial zeros \(s=-2n\) (unremoved by the numerator). If \(\rho\) is a nontrivial zero of \(\zeta\) with \(\zeta'(\rho)\ne0\) and \(\zeta(\rho/2)L(\rho/2,\chi)\ne0\), then \(Z_{\mathcal T}\) has a simple pole at \(s=\rho\) with
\[
\operatorname*{Res}_{s=\rho}Z_{\mathcal T}(s)
=\frac{\zeta(\rho/2)L(\rho/2,\chi)}
 {2(1+2^{-\rho/2})\,\zeta'(\rho)}.
\tag{7}
\]
In particular, subject to this non-cancellation, the nontrivial zeros of \(\zeta\) are poles of the Euclidean-height primitive tree zeta; under RH they lie on \(\operatorname{Re}s=\frac12\). Numerically at \(\rho_1=\frac12+14.134725i\), (7) gives \(0.60070+0.64068i\), and \((s-\rho_1)Z_{\mathcal T}(s)\) approaches \(0.60067+0.64066i\) as \(s\to\rho_1\) (`output_round24_audit.txt` §E).

This is the only theorem in the submitted paper that survives in corrected form. It does not say \(\zeta(s)\) is isolated, nor that zeros are canceled; it says the zeros appear as poles of the primitive tree series itself.


## 5. Numerical counterexample summary (all in `output_round24_audit.txt`)

| Check | Paper claim | Correct / direct | Verdict |
|---|---|---|---|
| Eq. (7), \(s=4\) | \(4\zeta(4)L(4)=4.28143\) | \(4\zeta(2)L(2)=6.02681\) (direct box \(6.02526\)) | false (\(s/2\)) |
| Eq. (9), \(s=4\) | \(4L(4)=3.95578\) | \(4\zeta(2)L(2)/\zeta(4)=5.56840\) | false |
| Eq. (13)/row140, \(s=4\) | \(2L(4)/(1+2^{-2})=1.58231\) | direct \(0.05683925\), formula \(0.05684031\) | false (\(\times27.8\)) |
| Row139, \(s=2\) | \(1.46196\) | direct \(0.05683925\), formula \(0.05684031\) | false (\(\times25.7\)) |
| Row141/\(Q\), \(s=3\) | \(1.72099\) | \(Q(3)=0.233222\) (all-triples \(0.506851\)) | false (\(\times7.38\)) |
| Row141 at \(\rho_1\) | “zero” | \(Q(\rho_1)=0.3906+0.5767i\) | false |
| Eq. (16), \(s=3\) | RHS \(0.132234\) | LHS \(0.679038\), correct RHS \(0.679038\) | false (factor 2 + \(s/2\)) |
| Eq. (17), \(s=3\) | RHS vs LHS | paper \(=-0.92705\), \(-\zeta'/\zeta=0.164823\) | false |
| Detector \(X=120\), \(t=\gamma_1\) | sharp peak | \(S=-46.1\), not local max, percentile 0.106 | false |
| Tree bijection/constants | line 97 factor only | \(P=(1+2^{-u})(4+8T)\), units \(4\), orbit \(8\) | incomplete |

The small box-tail discrepancies in direct sums (\(10^{-3}\)–\(10^{-5}\) at \(s=4\)) are explicitly separated from the order-one discrepancies above; the latter are not truncation artifacts.


## 6. Recommendations: corrected title, abstract, theorem set, publication strategy

### 6.1 Publication strategy

1. **Do not publish as submitted.** Request withdrawal/replacement (not a narrow erratum): title, abstract, Eqs. (7), (9), (10)–(13), (16)–(17), and all table rows need correction.
2. **Rewrite as a short cautious note** (~5–8 pages) around the corrected \(\sqrt c\)-height pole theorem (7), labelling the classical identities and retracting the false claims. Frame it as expository/reparametrization, not a discovery of isolation of \(\zeta(s)\); cite `results/berggren-zeta-closed-form.md`, `paper/explicit-formula-note.md`, and `quarter-scaled-zeros-paper.md` §8.
3. **Remove the table and detector.** A spectral statement would need a smoothed residual explicit formula (as in the Round-13 area signal), not the raw cosine sum (18).
4. **State hypotheses:** simplicity of \(\rho\), non-cancellation \(\zeta(\rho/2)L(\rho/2,\chi)\ne0\), RH only conditionally for \(\operatorname{Re}\rho=\frac12\), and no unsupported convergence claim.

### 6.2 Recommended corrected title/abstract

**Title (suggested):** “Poles of the square-root-height Berggren tree zeta function at Riemann zeros” or, more conservative, “Exact formulas for the Berggren tree zeta function at Euclidean height and a correction to its primitive-lattice interpretation”.

**Abstract (suggested):**  
“Let \(T(u)=\sum_{\mathcal T}c^{-u}=\frac12[\zeta(u)L(u,\chi_{-4})/((1+2^{-u})\zeta(2u))-1]\) be the Berggren tree zeta function at hypotenuse height \(c\). We record the exact scaling to the Euclidean height \(\sqrt c\), \(Z_{\mathcal T}(s)=T(s/2)=\frac12[\zeta(s/2)L(s/2,\chi_{-4})/((1+2^{-s/2})\zeta(s))-1]\), together with the primitive Gaussian lattice identity \(Z_{\mathrm{prim}}(s)=4\zeta(s/2)L(s/2,\chi_{-4})/\zeta(s)\) and the local-factor relation \(Z_{\mathrm{prim}}=(1+2^{-s/2})(4+8Z_{\mathcal T})\). Consequently, under non-cancellation and simplicity hypotheses, the nontrivial zeros \(\rho\) of \(\zeta\) are simple poles of \(Z_{\mathcal T}\) with residues (7); under RH they lie on \(\operatorname{Re}s=\frac12\). These statements are direct reparametrizations of the classical Dedekind factorization and the known unscaled closed form. We explicitly correct a mis-scaling in a previous manuscript and retract claims of isolating \(\zeta(s)\), of a primitive cancellation of \(\zeta\), and of a raw cosine resonance detector.”

### 6.3 Corrected theorem set (replace Theorem 3.1 and Proposition 4.1)

1. **Theorem A (Gaussian lattice):** the first identity in (A): \(Z_{\mathbb Z[i]}(s)=4\zeta(s/2)L(s/2,\chi_{-4})\).
2. **Theorem B (primitive lattice):** the second identity in (A): \(Z_{\mathrm{prim}}(s)=4\zeta(s/2)L(s/2,\chi_{-4})/\zeta(s)\), together with \(Z_{\mathbb Z[i]}=\zeta(s)(1+2^{-s/2})(4+8Z_{\mathcal T})\); primitive restriction does **not** isolate \(L(s,\chi_{-4})\).
3. **Theorem C (tree and poles):** the third identity in (A) and residue formula (7), with simplicity/non-cancellation hypotheses.
4. **Theorem D (all triples):** for \(\mathcal T_{\mathrm{all}}=\{k(a,b,c)\}\), (B): \(Z_{\mathcal T_{\mathrm{all}}}=\zeta(s/2)Z_{\mathcal T}\). For the square-scaled family \(Q(s)=\sum(k^2c)^{-s/2}\), use (4) instead; \(Q\) is generally nonzero at \(\rho_k\).
5. **Proposition E (log derivatives):** use corrected (5)–(6); delete (16)–(17). **Withdraw** the detector (18) and all “spike” claims.


## 7. Note on the external assessment (`suggested-directions.md`)

The external assessment repeats the paper's main scaling error rather than catching it. It states \(\sum(m^2+n^2)^{-s/2}=4\zeta(s)L(s,\chi_{-4})\), whereas with exponent \(-s/2\) the correct RHS is \(4\zeta(s/2)L(s/2,\chi_{-4})\); equality with \(\zeta(s)L(s,\chi_{-4})\) holds only in norm variable \(u=s\). It says primitive restriction “divides out \(\zeta(s)\)” and leaves \(L(s,\chi)\): the correct primitive identity is \(4\zeta(s/2)L(s/2,\chi)/\zeta(s)\); dividing by \(\zeta(s)\) removes the inert-prime \(p\equiv3\pmod4\) local factor of \(D\) but does not remove the split-prime \(\zeta(u)\) factor, so “\(Z_{\mathrm{prim}}\) is \(L\) up to \(p=2\)” is false. Its claim that the \(\alpha=1/2\) tree has “\(\zeta(s)\) cancels out cleanly” is the opposite of the truth: \(\zeta(s)\) is in the denominator and produces poles at \(\rho\). The Rational Scale Principle is correct as a reparametrization, but the critical-line statement is conditional on RH and concerns poles, not zeros/cancellation. The future directions (generalized forms, class-group components, depth vs height, branch restrictions, higher-dimensional trees, ML/GUE tests) remain reasonable research directions, subject to the corrected variable and identities (1)–(3).

**Bottom line:** preserve the closed-form/pole-theorem content ((A)–(6), (7)), retract the isolation, table, and detector claims, and publish only a corrected cautious note after independent checking.
