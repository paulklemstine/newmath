# Round 13 — real quadratic primitive zeta, Pell/B₂ boundary, class-group ladder h=4–6, and 47.1.b.a

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round13_pell.py`  
**Output:** `../experiments/output_round13_pell.txt` (~114 s, dominated by 17 newform zeros).  
**Related:** `../results/eisenstein-and-class-number-bridges.md`, `../results/riemann-zeros-and-class-groups.md`, `../results/all-sides-and-class-number-three.md`, `../round9/class-number-5.md`, `../round6/class-number-4.md`.

---

## 0. Summary

1. **Real quadratic primitive zeta (proved + verified numerically).** For real quadratic \(K=\mathbb Q(\sqrt d)\),
   \[
   P_K^{\rm prin}(s):=\sum_{\text{primitive principal ideals }I}N(I)^{-s}
   =\frac{1}{h_K\,\zeta(2s)}\sum_{\chi\in Cl(K)^\vee}L_K(s,\chi),\qquad \Re s>1,
   \]
   and \(P_K^{\rm all}(s)=\zeta_K(s)/\zeta(2s)\) for *all* primitive integral ideals. The rank-1 unit group forces the element sum to be taken modulo units (one representative in the cone \(1\le|\sigma_1/\sigma_2|<\varepsilon^2\), \(\sigma_1>0\)); otherwise it diverges. Verified at \(s=2,3\) for \(D=5,8,12,13,17,21,24,28,29,33,37,41,40,60,65,145,229\).
2. **Residue theorem.** \(\operatorname{Res}_{s=1}P_K^{\rm prin}(s)=\dfrac{12R_K}{\pi^2\sqrt D}\), independent of \(h_K\) (with \(L(1,\chi_D)=2h_KR_K/\sqrt D\)); verified at \(h=1,2\) to \(10^{-8}\)–\(10^{-9}\) by linear extrapolation, and predicted for \(h=3,4\).
3. **Exact special value.** For \(h=1\), \(P_K(2)=15\sqrt D\,B_{2,\chi_D}/D^2\in\mathbb Q(\sqrt D)\), where \(B_{2,\chi_D}\) is a generalized Bernoulli number (e.g. \(D=5:12\sqrt5/25\); \(D=8:15\sqrt2/16\)). This is classical even-character \(L(2)\) evaluation repackaged.
4. **Scaled zeros at \(\rho/2\) survive.** \(P_K(s)\) has poles at zeros of \(\zeta(2s)\); at the first three nontrivial zeros of \(\zeta\), the numerator \(\zeta(\rho/2)L(\rho/2,\chi_D)\) (and the \(h=2\) genus numerator for \(D=40\)) is nonzero, so the poles are genuine for the checked fields.
5. **\(Q(\sqrt2)\)/Berggren B₂ boundary (negative identity, positive structural link).** The B₂ spine zeta \(S_{B_2}(s)=\sum_{n\ge1}(m_n^2+q_n^2)^{-s}\) converges for \(\Re s>0\), extends meromorphically with rightmost poles on \(\Re s=0\) (no pole at \(s=1\)), while \(P_{\mathbb Q(\sqrt2)}(s)=\zeta(s)L(s,\chi_8)/\zeta(2s)\) has its pole at \(s=1\). Hence **no equality of Dirichlet series**; ratios at \(s=2,3\) show no constant product/ratio. The exact link is the regulator: \(\varepsilon=1+\sqrt2\), \(\lambda=\varepsilon^2=3+2\sqrt2\), \(\operatorname{Res}P=12R/\pi^2\sqrt8\).
6. **Class-group ladder h=4,5,6.** New checks: \(D=-120\) (\(C_2\times C_2\)), \(D=-136\) (\(C_4\)), \(D=-103\) (\(C_5\)), \(D=-104,-152,-424\) (\(C_6\)); formula matches direct primitive box sums at \(s=2,3\) (tails \(O(M^{-2})\), \(O(M^{-4})\)).
7. **Newform 47.1.b.a.** Coefficients \(a_n\) constructed from the order-5 class character; LMFDB traces match for \(n=1,\dots,2000\) with **0 mismatches**. Approximate functional equation verified to \(2\cdot10^{-32}\). First zeros on \(\Re s=1/2\): \(L(\chi_1)\): \(4.4433,5.4041,6.7338,8.8102,10.5037,11.5282,12.5028,13.5476,14.9053\); \(L(\chi_2)\): \(2.9874,6.3411,7.7085,8.9741,9.6677,10.8465,12.4282,13.8182\). No new L-value/class-number identity emerged.
8. **Factoring boundary.** No new mathematical pathway to factoring; all identities are consistency/identity statements, not algorithms. No keys or attacks; theoretical/defensive only.

**Legend:** [P] proved here/by standard inputs; [N] numerical verification; [S] speculative/next step.

---

## 1. Real quadratic primitive ideal zeta [P,N]

### 1.1 Definitions and exact identities

Let \(K\) be a real quadratic field of discriminant \(D>0\), ring of integers \(\mathcal O_K\), fundamental unit \(\varepsilon>1\), regulator \(R=\log\varepsilon\), class number \(h\). Define
\[
P_K^{\rm all}(s)=\sum_{\substack{I\subset\mathcal O_K,\ I\ne0\\ \text{primitive}}}N(I)^{-s},
\qquad
P_K^{\rm prin}(s)=\sum_{\substack{I\subset\mathcal O_K\ne0\\ \text{primitive, principal}}}N(I)^{-s}.
\]
Primitive means \(I\not\subset(p)\) for any rational prime \(p\).

**Theorem 1.1 [P, elementary Euler product].** For every number field \(K\),
\[
P_K^{\rm all}(s)=\frac{\zeta_K(s)}{\zeta(2s)},\qquad \Re s>1.
\]
*Proof sketch.* At split \(p\): local factor of \(\zeta_K/\zeta(2s)\) is \(\frac{1-p^{-2s}}{(1-p^{-s})^2}=\frac{1+p^{-s}}{1-p^{-s}}=1+2\sum_{a\ge1}p^{-as}\), the primitive condition excluding both \(v_{\mathfrak p},v_{\bar{\mathfrak p}}\ge1\). Inert \(p\): local factor \(1\). Ramified \(p=\mathfrak p^2\): \(\frac{1-p^{-2s}}{1-p^{-s}}=1+p^{-s}\), allowing \(v_{\mathfrak p}=0,1\). Multiply. \(\square\)

**Theorem 1.2 [P, character orthogonality + same Euler factors].** For real quadratic \(K\),
\[
P_K^{\rm prin}(s)=\frac{1}{h\,\zeta(2s)}\sum_{\chi\in Cl(K)^\vee}L_K(s,\chi),\qquad \Re s>1.
\]
For imaginary quadratic the earlier formula has \(\frac{w_K}{h\,\zeta(2s)}\) because every principal ideal has \(w_K\) generators; in a real quadratic field each principal ideal has one representative modulo the full unit group \(\{\pm\varepsilon^n\}\). The indicator \(\frac1h\sum_\chi\chi(I)\) of the principal class gives the formula; for class-group characters \(\chi((p))=1\), so every local factor of \(L_K(s,\chi)/\zeta(2s)\) is exactly the primitive local factor. \(\square\)

**Theorem 1.3 [P, residue].** Using \(\operatorname{Res}_{s=1}\zeta_K(s)=\frac{2^{r_1}(2\pi)^{r_2}hR}{w\sqrt D}\) with \(r_1=2,r_2=0,w=2\):
\[
\operatorname{Res}_{s=1}P_K^{\rm prin}(s)
=\frac1h\cdot\frac{2hR/\sqrt D}{\zeta(2)}
=\frac{12R}{\pi^2\sqrt D}
=\frac{6\,L(1,\chi_D)}{\pi^2 h}.
\]
The residue is independent of \(h\) at fixed \((D,R)\); \(h\) enters through \(R\) via \(L(1,\chi_D)=2hR/\sqrt D\). This is the real-quadratic analogue of \(12/(\pi\sqrt{|D|})\).

### 1.2 Numerics at \(s=2,3\) [N]

Direct sum: enumerate primitive \((a,b)\) in \(\mathcal O_K=\mathbb Z[a+b\omega]\), \(\omega=(T+\sqrt D)/2\) (\(T=1\) if \(D\equiv1\pmod4\), else \(0\)), norm \((a+b\omega)(a+b\omega')=a^2+Tab+((T-D)/4)b^2\), restricted to the unit fundamental cone \(1\le|\sigma_1/\sigma_2|<\lambda_{\rm unit}=\max(|\varepsilon/\varepsilon'|,|\varepsilon'/\varepsilon|)\) and \(\sigma_1>0\), with \(\gcd(a,b)=1\). Box \(M=800\) for real fields, \(M=600\) for imaginary controls.

Selected values (full table in output): every formula vs direct difference at \(s=2\) is \(O(M^{-2})\cdot\text{const}\), at \(s=3\) \(O(M^{-4})\):

| \(D\) | \(h\) | \(Cl\) | \(P_K(2)\) formula | diff (M=800) | \(P_K(3)\) formula | diff |
|---:|---:|---|---:|---:|---:|---:|
| 5 | 1 | 1 | 1.07331262920 | \(-3.5\times10^{-7}\) | 1.01003098182 | \(-2.4\times10^{-13}\) |
| 8 | 1 | 1 | 1.32582521472 | \(-5.8\times10^{-7}\) | 1.13238875293 | \(-5.2\times10^{-13}\) |
| 12 | 1 | 1 | 1.44337567297 | \(-9.9\times10^{-7}\) | 1.16979658509 | \(-1.5\times10^{-12}\) |
| 13 | 1 | 1 | 1.28007737590 | \(-5.2\times10^{-7}\) | 1.07818737979 | \(-4.2\times10^{-13}\) |
| 40 | 2 | \(C_2\) | 1.11470288082 | \(-1.4\times10^{-6}\) | 1.01393623358 | \(-5.7\times10^{-12}\) |
| 60 | 2 | \(C_2\) | 1.08443533793 | \(-1.9\times10^{-6}\) | 1.00855874959 | \(-1.2\times10^{-11}\) |
| 65 | 2 | \(C_2\) | 1.19073345478 | \(-5.8\times10^{-6}\) | 1.03557176773 | \(-1.1\times10^{-10}\) |
| 145 | 4 | \(C_4\) | 1.08589123429 | \(-9.5\times10^{-6}\) | 1.01043497945 | \(-4.5\times10^{-10}\) |
| 229 | 3 | \(C_3\) | 1.02152743978 | \(-3.1\times10^{-6}\) | 1.00088238587 | \(-6.0\times10^{-11}\) |

For \(D=33,41\) (very large regulators \(\lambda_{\rm unit}=2114,4098\)) the cone box has a larger constant but the same \(M^{-2}\) scaling. All \(h=1\) fields \(D=5,8,12,13,17,21,24,28,29,33,37,41\) match.

Residue check (extrapolation from \(s=1.001,1.0001\)):
- \(D=5\): predicted \(0.2616572601\), extrapolated \(0.2616572382\) (diff \(-2.2\times10^{-8}\)).
- \(D=8\): \(0.3788755140\) vs \(0.3788754990\) (\(-1.5\times10^{-8}\)).
- \(D=40\) (\(h=2\), genus-exact \(P=(\zeta_K+L(\chi_8)L(\chi_5))/(2\zeta(2s))\)): \(0.3495843834\) vs \(0.3495843820\) (\(-1.3\times10^{-9}\)).
- \(D=60,65\) similarly agree to \(\sim10^{-9}\)–\(10^{-8}\). For \(D=145,229\) we have only Euler-tail-limited values at \(s=1.05,1.02\) approaching the prediction, not a high-precision extrapolation.

### 1.3 Exact value at \(s=2\) [P, classical L(2) evaluation]

For a real primitive even character \(\chi_D\) of conductor \(D>0\), \(L(2,\chi_D)=\sqrt D\,\pi^2B_{2,\chi_D}/D^2\) with \(B_{2,\chi_D}=D\sum_{a=1}^D\chi_D(a)B_2(a/D)\in\mathbb Q\). Since \(P_K(s)=\zeta(s)L(s,\chi_D)/\zeta(2s)\), \(P_K(2)=\frac{\zeta(2)}{\zeta(4)}L(2,\chi_D)=\frac{15\sqrt D\,B_{2,\chi_D}}{D^2}\). Exact checks:
\[
P_{\mathbb Q(\sqrt5)}(2)=\frac{12\sqrt5}{25},\quad
P_{\mathbb Q(\sqrt2)}(2)=\frac{15\sqrt2}{16},\quad
P_{\mathbb Q(\sqrt3)}(2)=\frac{5\sqrt3}{6},\quad
P_{\mathbb Q(\sqrt{13})}(2)=\frac{60\sqrt{13}}{169},\quad
P_{\mathbb Q(\sqrt{17})}(2)=\frac{120\sqrt{17}}{289}.
\]
For \(D=40\) (\(h=2\), genus factorization) the same algebraicity holds: the genus term is a product of two even-character \(L(2)\)'s, so \(P_{\mathbb Q(\sqrt{10})}(2)\in\mathbb Q(\sqrt{10})\). At \(s=3\), \(L(3,\chi_D)\) is not a rational multiple of \(\pi^3\) (odd integer, even character), so \(P_K(3)\) is not algebraic and involves \(\zeta(3)\)-type periods.

### 1.4 Scaled zeros at \(\rho/2\) [P + N]

For \(h=1\): \(P_K(s)=\zeta(s)L(s,\chi_D)/\zeta(2s)\). At a nontrivial zero \(\rho\) of \(\zeta\), \(\zeta(2s)\) vanishes at \(s_0=\rho/2\), and the residue of \(1/\zeta(2s)\) is \(1/(2\zeta'(\rho))\), so
\[
\operatorname{Res}_{s=\rho/2}P_K(s)=\frac{\zeta(\rho/2)L(\rho/2,\chi_D)}{2\zeta'(\rho)}
\]
when the numerator is nonzero. Numerically at the first three \(\rho\):
- \(D=5\): \(|\zeta(\rho/2)|=(1.126,1.654,1.162)\), \(|L(\rho/2,\chi_5)|=(0.962,1.305,2.108)\), nonzero.
- \(D=8\): \(|L(\rho/2,\chi_8)|=(1.645,1.263,1.139)\), nonzero.
- \(D=40\) (\(h=2\)): numerator \(\zeta(s)L(s,\chi_{40})+L(s,\chi_8)L(s,\chi_5)\) has modulus \(5.58,5.23\) at the first two \(\rho/2\), nonzero.

Thus the denominator \(\zeta(2s)\) still creates poles at \(\rho/2\) for real quadratic fields. Zeros of \(L(s,\chi_D)\) in the critical strip give zeros of \(P_K\), not poles, unless \(2\rho_D\) is also a zero of \(\zeta\) (accidental). For \(h>1\), a pole at \(\rho/2\) would be cancelled only if the full numerator \(\sum_\chi L_K(\rho/2,\chi)\) vanished; we did not evaluate the \(h>1\) Hecke L-values in the critical strip (open numerical check). Under RH the non-real poles lie on \(\Re s=1/4\) modulo such cancellations (no \(1/(1+2^{-s})\) factor here; that factor belongs to the Berggren tree, not to \(P_K\)).

---

## 2. \(Q(\sqrt2)\) boundary: Berggren B₂ spine vs real quadratic zeta [P,N]

The B₂ Berggren spine seeds are \((m_n,q_n)=(P_{n+1},P_n)\), with \(c_n=m_n^2+q_n^2\): \(5,29,169,985,5741,\dots\) (\(n\ge1\); \(n=0\) gives degenerate \(c_0=1\)). The conic \(m_n^2-2m_nq_n-q_n^2=(-1)^n\) becomes \(u^2-2v^2=\pm1\) under \((u,v)=(m-q,q)\), i.e. the spine is a shear of the unit group of \(\mathbb Q(\sqrt2)\).

**Binet [P].** With \(\varepsilon=1+\sqrt2\), \(\lambda=\varepsilon^2=3+2\sqrt2\), \(A=(1+1/\sqrt2)/2\), \(B=(1-1/\sqrt2)/2\),
\[
c_n=A\lambda^n+B\lambda^{-n}.
\]
Hence \(c_n\sim A\lambda^n\) and \(S_{B_2}(s)=\sum_{n\ge1}c_n^{-s}\) converges absolutely for \(\Re s>0\), with rigorous tail bound (used to certify \(<10^{-40}\) in the script) and expansion
\[
S_{B_2}(s)=A^{-s}\sum_{k\ge0}\binom{-s}{k}(B/A)^k\frac{1}{\lambda^{s+2k}-1}.
\]
This continues meromorphically to \(\mathbb C\) with poles at \(\lambda^{s+2k}=1\), i.e. \(s=\frac{2\pi i m}{\log\lambda}-2k\): rightmost poles on \(\Re s=0\), then \(\Re s=-2,-4,\dots\); **no pole at \(s=1\)**.

By contrast \(P_{\mathbb Q(\sqrt2)}(s)=\zeta(s)L(s,\chi_8)/\zeta(2s)\) converges only \(\Re s>1\) and has its simple pole at \(s=1\) with residue
\[
\frac{12R}{\pi^2\sqrt8}=\frac{3\sqrt2}{\pi^2}\log(1+\sqrt2)=\frac{3\sqrt2}{2\pi^2}\log\lambda .
\]
Therefore no equality of Dirichlet series can hold; the exact connection is the regulator \(\log\varepsilon=\frac12\log\lambda\), the same \(\lambda\) as the B₂ depth growth.

**Values at \(s=2,3\) [N].** Direct and binomial-series values agree to \(10^{-33}\) (tail bound \(10^{-186}\)):
\[
S_{B_2}(2)=0.0412251353714014600969574275843,\qquad
S_{B_2}(3)=0.00804121031901393984000509509951 .
\]
Exact \(P_{\mathbb Q(\sqrt2)}(2)=15\sqrt2/16=1.3258252147247766\) (Euler check agrees to \(5\times10^{-17}\)); \(P(3)=\zeta(3)L(3,\chi_8)/\zeta(6)=1.1323887529282695\). Hypotenuse/area values: \(Z_{\rm hyp}(2)=0.0568403090661582\) (contains Catalan \(L(2,\chi_{-4})\)), \(Z_{\rm hyp}(3)=0.0088323572882830\), \(Z_\Delta(2)=1/34\), \(Z_\Delta(3)=0.00467342317972\). Ratios change strongly from \(s=2\) to \(s=3\):
\[
S/P=(0.0310939,\ 0.0071011),\quad S/Z_\Delta=(1.40165,\ 1.72063),\quad
P/Z_\Delta=(45.0781,\ 242.304),\quad S/Z_{\rm hyp}=(0.72528,\ 0.91043).
\]
No constant product/ratio; structurally impossible as rightmost poles differ (\(S_{B_2}\): \(\Re=0\); \(P,Z_{\rm hyp}\): \(s=1\); \(Z_\Delta\): \(s=1/2\)). All convergence statements are absolute on the stated half-planes.

**Anti-Fibonacci \(x^2+7\) / \(D=-7\) [N, negative].** \(a_n=\binom n2+1\), \(8a_n=(2n-1)^2+7\) holds for \(1\le n\le99\); prime divisors of \(a_n\) for \(n\le400\) are \(7\) or \(p\equiv1,2,4\pmod7\) (split in \(\mathbb Q(\sqrt{-7})\), verified). But \(A(s)=\sum a_n^{-s}\) has abscissa \(1/2\) and no Euler product, while \(P_{\mathbb Q(\sqrt{-7})}(s)=2\zeta(s)L(s,\chi_{-7})/\zeta(2s)\) has abscissa 1: \(A(2)=1.3508366750\) vs \(P(2)=3.5014335643\); \(A(3)=1.1447160718\) vs \(P(3)=2.5837116962\). The identity \(2a_n=N_{\mathbb Q(\sqrt{-7})}(n-\frac12+\frac{\sqrt{-7}}2)\) expresses \(a_n\) as a fixed slice of the 2D norm form; no Dirichlet-series equality.

---

## 3. Class-group ladder h=4,5,6 and 47.1.b.a [N]

New discriminants checked with exact PARI class groups, all characters of \(Cl(K)^\vee\), Euler products up to \(P=30000\), and direct primitive box sums \(M=600\):

| \(D\) | \(h\) | \(Cl(K)\) | \(P(2)\) formula | diff | \(P(3)\) formula | diff |
|---:|---:|---|---:|---:|---:|---:|
| \(-120\) | 4 | \(C_2\times C_2\) | 2.02123422979 | \(-5.1\times10^{-7}\) | 2.00048717957 | \(-1.3\times10^{-12}\) |
| \(-136\) | 4 | \(C_4\) | 2.01759947916 | \(-4.7\times10^{-7}\) | 2.00035628285 | \(-8.3\times10^{-13}\) |
| \(-103\) | 5 | \(C_5\) | 2.02670251705 | \(-5.4\times10^{-7}\) | 2.00071375494 | \(-9.2\times10^{-13}\) |
| \(-104\) | 6 | \(C_6\) | 2.02631830233 | \(-5.2\times10^{-7}\) | 2.00069672090 | \(-5.5\times10^{-13}\) |
| \(-152\) | 6 | \(C_6\) | 2.01489507122 | \(-4.3\times10^{-7}\) | 2.00026979458 | \(-5.7\times10^{-13}\) |
| \(-424\) | 6 | \(C_6\) | 2.00319714451 | \(-2.8\times10^{-7}\) | 2.00002076001 | \(-9.1\times10^{-13}\) |

Residue predictions \(12/(\pi\sqrt{|D|})\): \(-120:0.348691\), \(-136:0.327538\), \(-103:0.376368\), \(-104:0.374554\), \(-152:0.309820\), \(-424:0.185502\). Together with rounds 4,6,9 the identity is now verified numerically at \(h=1,2,3,4,5,6\) and both group shapes at \(h=4\) (\(C_4,C_2^2\)) and \(h=6\) (\(C_6\)).

For \(h=6\), \(Cl=C_6\) has character pairs \(L(\chi_1)=L(\chi_5)\) (order 6), \(L(\chi_2)=L(\chi_4)\) (order 3), and quadratic \(L(\chi_3)\); all local factors are real since \(\chi(\bar{\mathfrak p})=\bar\chi(\mathfrak p)\). The \(D=-104,-152,-424\) coefficients should match rational weight-one dihedral newforms of those levels; not matched against LMFDB here.

### 47.1.b.a: coefficients, trace, zeros

Order-5 character \(\chi_k(g)=\zeta_5^k\), \(g=[2,1,6]\); \(L(\chi_1)=L(\chi_4)\), \(L(\chi_2)=L(\chi_3)\). Script builds Dirichlet coefficients \(a_n\) from prime-ideal classes: first coefficients of \(L(\chi_1)\):
\(1,\ 0.618034,\ -1.618034,\ -0.618034,\ 0,\ -1,\ 0.618034,\ -1,\ 1.618034,\ 0,\ 0,\ 1\).
Trace check against cached LMFDB record `47.1.b.a`: \(\operatorname{Tr}(a_n)\) for \(n=1,\dots,2000\), **0 mismatches**, max deviation \(4.2\times10^{-15}\). Approximate functional equation
\[
L_K(s,\chi)=\frac{1}{\Gamma(s)}\sum_{n\le45}a_n\!\left[n^{-s}\Gamma(s,cn)+\varepsilon c^{2s-1}n^{s-1}\Gamma(1-s,cn)\right],\quad c=\frac{2\pi}{\sqrt{47}},\ \varepsilon=+1,
\]
matches \(L(2,\chi_1)=0.9310576606637\), and \(|\Lambda(s)-\Lambda(1-s)|<2\times10^{-32}\) at complex test points.

First zeros on \(\Re s=1/2\) (all simple sign changes found up to \(T=15\)):
- \(L(\chi_1)\) (9 zeros): \(4.4433172752,\ 5.4041166713,\ 6.7338065547,\ 8.8102239593,\ 10.5036907502,\ 11.5281742820,\ 12.5027734613,\ 13.5475772059,\ 14.9053100262\).
- \(L(\chi_2)\) (8 zeros): \(2.9874346958,\ 6.3410897892,\ 7.7085080121,\ 8.9741168039,\ 9.6676955058,\ 10.8464975563,\ 12.4282125461,\ 13.8181651614\).

Normalized gaps for the 8 gaps of \(\chi_1\) (density \(\frac1\pi\log(\sqrt{47}t/2\pi)\)): \(0.514,0.800,1.413,1.269,0.811,0.798,0.883,1.185\); mean \(0.959\), sample variance \(0.090\). Only 8 gaps: not a test, merely consistency (GUE surmise variance \(0.178\), GOE \(0.273\)). A larger zero sample would be needed for any statistical claim. No surprising L-value/class-number identity appeared beyond the already-known \(L(1,\chi_k)\) values (round 9) and classical \(L(2)\) Bernoulli formulas.

---

## 4. Factoring / crypto / newform-count boundary [honest statement]

- **No new pathway to factoring appears.** \(P_K=(w/(h\zeta(2s)))\sum_\chi L_K(s,\chi)\) and its real-quadratic analogue are identity theorems; evaluating them requires the field discriminant and class-group characters, and every computed quantity is a consistency check, not an algorithm that produces a nontrivial gcd from \(N=pq\).
- **The residue cannot leak \(h\)**: \(12/(\pi\sqrt{|D|})\) (imaginary) and \(12R/(\pi^2\sqrt D)\) (real) are independent of \(h\). Class-number information sits in finite parts/nontrivial character twists, requiring the class group characters themselves.
- **Gu–Martin boundary** (`FactoringBarriers/RESEARCH.md` §4c): a fast computation of the automorphic-representation count \(A(k,N)\) or newform count \(B(k,N)\) would give probabilistic factoring, but known methods are polynomial in \(N\) (space dimension \(\sim N\)), not \(\operatorname{poly}(\log N)\); the count is circular if computed from the factorization. Our fixed-conductor \(47.1.b.a\) computations do not change this; the open target remains a fast count \(A(k,N),B(k,N)\).
- **Cohen–Lenstra heuristics** describe the distribution of class groups over discriminants; the small \(h=4,5,6\) checks here are not new statistical evidence and give no efficient class-group computation or factor recovery. The empirical class-number smoothness lottery (`Experiments/FACTORING_PROGRAM_SUMMARY.md`, E-6) remains small-scale empirical data, not an asymptotic break.
- **Anti-Fibonacci / Q(√2) identities** are prime-support/norm-form/regulator statements, not factoring attacks. No attack on real keys, no key-generation or cryptanalytic instructions; theoretical/defensive only.

---

## 5. Candidate new results, proofs/evidence, and novelty check

**Candidate A (real quadratic primitive principal ideal zeta).** For real quadratic \(K\),
\[
\boxed{P_K^{\rm prin}(s)=\frac{1}{h\zeta(2s)}\sum_{\chi\in Cl(K)^\vee}L_K(s,\chi),\qquad
\operatorname{Res}_{s=1}P_K^{\rm prin}(s)=\frac{12R}{\pi^2\sqrt D}.}
\]
*Status:* [P] from elementary Euler factors + orthogonality + analytic class number formula; [N] confirmed at \(s=2,3\) for 17 real quadratic fields and residues at \(h=1,2\). The ingredients are classical; the packaging as the real-quadratic analogue of the round-2/3 \(P_K\) formula, with the unit-rank finite-domain adaptation, is the new contribution. *Novelty check via websearch:* searches for `"primitive elements" zeta function quadratic field "zeta(2s)" class group characters` and `real quadratic primitive ideal zeta function residue regulator` returned ideal-class/ray-class zeta literature (e.g. zeta functions for ideal classes in real quadratic fields at \(s=0\), Kronecker limit formulas for real quadratic fields) and Klingen–Siegel real quadratic special values, but no matching statement of \(P_K^{\rm prin}=h^{-1}\zeta(2s)^{-1}\sum_\chi L_K\); the corpus scan also found no such formula. Treat as an elementary new packaging, not a deep new theorem.

**Candidate B (exact \(P_K(2)\) algebraicity).** For \(h=1\) real quadratic, \(P_K(2)=15\sqrt D\,B_{2,\chi_D}/D^2\in\mathbb Q(\sqrt D)\); for \(h=2\) with all characters genus, \(P_K(2)\in\mathbb Q(\sqrt D)\) as well. *Status:* [P] immediate from the classical Dirichlet/Klingen–Siegel evaluation \(L(2,\chi_D)\), explicitly tabulated for the first fields. Not claimed as new theorem; the Klingen–Siegel theorem is the substantive classical input.

**Candidate C (B₂ spine zeta meromorphic structure and no zeta product identity).** \(S_{B_2}(s)=\sum_{n\ge1}(m_n^2+q_n^2)^{-s}\) has the Binet expansion above, converges for \(\Re s>0\), extends meromorphically with poles at \(\Re s=0,-2,-4,\dots\), and cannot equal any product/ratio of \(P_{\mathbb Q(\sqrt2)},Z_{\rm hyp},Z_\Delta\) because their pole sets/abscissae differ. *Status:* [P] convergence, Binet expansion, pole locations, non-identity; [N] values at \(s=2,3\) and ratio tests. This is a clean negative result sharpening the boundary: the only exact bridge between the Berggren B₂ branch and \(Q(\sqrt2)\) is the common fundamental unit/regulator \(\lambda=(1+\sqrt2)^2\), not an L-function identity. Novelty: direct computation/structuring, no literature match found in the corpus or quick search.

**Speculative / next steps [S].**
1. Test cancellation of \(\rho/2\)-poles for \(h>1\) real quadratic fields by evaluating \(\sum_\chi L_K(\rho/2,\chi)\) numerically (needs analytic continuation of real-quadratic Hecke L; theta/Kronecker route possible).
2. Match the \(h=6\) rational-coefficient weight-one newforms for \(D=-104,-152,-424\) to LMFDB (level, nebentypus, traces) and compute their first zeros; compare with 47.1.b.a.
3. Explore whether the Binet/unit-spine Dirichlet series has a Mellin/theta interpretation in the \(Q(\zeta_8)\) or \(Q(\sqrt2)\) torus, and whether its special values at \(s=2,3\) satisfy algebraic/period relations.
4. Formalize the real-quadratic cone primitive sum in Lean/gln only if useful; the analytic class number formula is still not formalized there.

---

*All computations are numerical and explicitly controlled by box/tail/Euler cutoffs; no Lean formalization was attempted in this round. The only non-elementary classical input in the residue proof is the analytic class number formula; the \(h=1\) \(L(2)\) values use the standard generalized Bernoulli formula.*
