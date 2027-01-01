# Round 11 — Closing the vertical-growth gap for \(A(s)=\xi_{B_2}(s)\)

**Date:** 2026-12-29. **Read:** `round10/witten-contour-proof.md`, `round9/witten-so5.md`,
`round10/SUMMARY.md`, and primary sources fetched below.

**Verdict.** The Round-10 proof of \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\)
under RH is correct *given* the vertical-growth hypothesis (L) on \(A(s)\). I did not find
(L) in the literature and could not prove it. Newly found: an **explicit and much weaker**
bound is published by Wenguang Zhai (Acta Arith. 105 (2002), Lemma 5.2) for exactly the
same function \(Z(s)=A(s)\):
\[ |A(\sigma+it)|\ll |t|^{8(1/2-\sigma)/3}\log|t|\qquad(1/8<\sigma_1\le\sigma\le1/2). \tag{0.1} \]
At \(\sigma=1/8\) the exponent is \(1\), not \(0\). A **smoothed/integrated** version is
rigorous under RH alone (no (L)); in particular
\[ \frac1X\int_0^X P(t)\,dt=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3} +O_\varepsilon(X^{1/8+\varepsilon})\qquad(\mathrm{RH}), \tag{0.2} \]
and the same proof works for every fixed \(w\in C_c^\infty((0,\infty))\). The unweighted
\(O(X^{1/8+\varepsilon})\) still needs a weak subpolynomial hypothesis (L\(_*\)) below.

**Notation.** As in Round 10, with \(x=m+n,\ y=n\),
\[ A(s)=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s} =\sum_{x>y\ge1}[xy(x^2-y^2)]^{-s},\qquad Z_\Delta(s)=\frac{A(s)}{(1+2^{-2s})\zeta(4s)}, \tag{0.3} \]
\[ \operatorname*{Res}_{s=1/2}Z_\Delta=\frac c2,\qquad \operatorname*{Res}_{s=1/3}Z_\Delta=-\frac{c'}3,\qquad c=\frac{\Gamma(1/4)^2}{\sqrt2\,\pi^{5/2}},\quad c'=\frac{|\zeta(1/3)|(1+2^{-1/3})} {(1+2^{-2/3})\zeta(4/3)}>0. \tag{0.4} \]
Zhai's \(Z(s)\) in (0.1) is exactly \(A(s)\) in (0.3).

---

## 1. Truncated Perron: exact dependence on height and exponent

Let \(a_n=\#\{\text{seeds}:\Delta=n\}\), so \(P(X)=\sum_{n\le X}a_n\ll X^{1/2}\log X\) and
\(a_n\ll_{\varepsilon_0}n^{\varepsilon_0}\). Fix \(c>1/2\), \(\sigma_0\in(1/8,c)\), \(T\ge1\),
and assume on the strip \(\sigma_0\le\sigma\le c\), \(1\le|t|\le T\),
\[ |Z_\Delta(\sigma+it)|\le C T^K . \tag{1.1} \]
(\(K\) may depend on \(\sigma_0,c\); on \(\sigma\ge c>1/2\), \(K=0\) since the Dirichlet
series is bounded.) For non-integer \(X\),
\[ P(X)=\frac1{2\pi i}\int_{c-iT}^{c+iT}Z_\Delta(s)\frac{X^s}{s}\,ds+E(X,T,c), \tag{1.2} \]
\[ |E|\le\sum_{n\ge1}a_n\Big(\frac Xn\Big)^c \min\Big(1,\frac1{\pi T|\log(X/n)|}\Big) \ll_{\varepsilon_0}\frac{X^{1+\varepsilon_0}}T+\frac{X^c}{T}Z_\Delta(c)\quad(T\le X). \tag{1.3} \]
Indeed the core \(|n-X|\le X/T\) has \(O(X/T)\) terms \(a_n\ll X^{\varepsilon_0}\); dyadic
shells \(|n-X|\asymp Y>X/T\) contribute \(\sum_{|n-X|\asymp Y}a_n X/(TY)\ll X^{1+\varepsilon_0}/T\).
Shifting to \(\sigma_0\), under RH and \(\sigma_0>1/8\) only the poles \(s=1/2,1/3\) are
crossed, hence
\[ P(X)=cX^{1/2}-c'X^{1/3}+\frac1{2\pi i}\int_{\sigma_0-iT}^{\sigma_0+iT} Z_\Delta(s)\frac{X^s}{s}\,ds+O(\text{horizontal})+E. \tag{1.4} \]
By (1.1), the left vertical side is \(\ll X^{\sigma_0}T^K\log T\), and the horizontal sides
are \(\ll X^cT^{K-1}\). With \(T=X^\tau\), the three exponents are
\[ 1+\varepsilon_0-\tau,\qquad \sigma_0+K\tau,\qquad c+(K-1)\tau. \tag{1.5} \]
Balancing the first two (ignoring \(\varepsilon_0\)) gives
\[ \tau=\frac{1-\sigma_0}{1+K},\qquad E(\sigma_0,K):=1-\tau=\frac{\sigma_0+K}{1+K} =\sigma_0+\frac{K(1-\sigma_0)}{1+K}. \tag{1.6} \]
The horizontal side is harmless exactly when \(c\le(1+K\sigma_0)/(1+K)\); for
\(c=\frac12+\delta_c\) this holds for every sufficiently small \(K<1\).

**Consequences.**
1. If \(K>0\) is fixed, \(\inf_{\sigma_0>1/8}E(\sigma_0,K)=(1/8+K)/(1+K)>1/8\). Thus a
   fixed positive polynomial exponent **cannot** give \(O(X^{1/8+\varepsilon})\) for all \(\varepsilon\).
   Numerically: \(K=1\Rightarrow9/16\), \(K=1/4\Rightarrow3/10\), and \(K\to0\Rightarrow1/8\).
2. A sufficient and essentially weakest pointwise hypothesis in this framework is
\[ \tag{L\(_*\)}\qquad \exists\,\delta_j\downarrow0,\ \eta_j\downarrow0,\ C_j<\infty:\quad |A(1/8+\delta_j+it)|\le C_j|t|^{\eta_j}\quad(|t|\ge2). \]
   Round-10's (L) (subpolynomial on every compact vertical strip in \(\Re s>0\)) implies
   (L\(_*\)). Under RH, Titchmarsh Thm 14.2 gives
   \(|1/\zeta(4(\sigma+it))|\ll_{\sigma,\eta}|t|^\eta\) for every fixed \(\sigma>1/8\)
   and \(\eta>0\); Phragmén–Lindelöf (using the known polynomial strip bound for \(A\))
   upgrades the bound to the whole strip. Choosing \(T=X^{\tau_j}\) with
   \(\tau_j=(1-\sigma_j)/(1+\eta_j')\) proves
\[ P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon}) \qquad\text{under RH + (L\(_*\))}. \tag{1.7} \]
   Round-10's Lemma 5.1 (\(T=X\), \(\sigma_0=1/8+\varepsilon/4\), \(\eta=\varepsilon/8\)) is
   the special case and is correct.
3. Zhai's explicit (0.1) has \(K=K(\sigma_0)=\frac83(\frac12-\sigma_0)\to1\) as
   \(\sigma_0\downarrow1/8\). Inserting it in (1.6) gives only trivial exponents \(\ge1/2\).
   His mean-square bound at \(\sigma_0=24/73\) (below) gives
   \(P(X)=cX^{1/2}-c'X^{1/3}+O(X^{24/73}\log^C X)\), weaker than Wild's classical
   unconditional \(O(X^{1/4}\log X)\).

---

## 2. Smooth weights: rigorous theorems and what they can/cannot recover

Let \(w\in C_c^\infty((0,\infty))\) and
\[ S_w(X)=\sum_{\text{seeds}}w(\Delta/X),\qquad \widetilde w(s)=\int_0^\infty w(y)y^{s-1}\,dy. \tag{2.1} \]
Then \(\widetilde w\) is entire and \(|\widetilde w(\sigma+it)|\ll_{w,\sigma,A}(1+|t|)^{-A}\)
for every \(A>0\). Mellin inversion gives, for \(c>1/2\),
\[ S_w(X)=\frac1{2\pi i}\int_{(c)}\widetilde w(s)Z_\Delta(s)X^s\,ds. \tag{2.2} \]
Because of rapid decay, any polynomial bound \(|Z_\Delta(\sigma+it)|\ll|t|^M\) is
integrable against \(\widetilde w\). Under RH, shifting (2.2) to
\(\sigma_0=1/8+\varepsilon\) crosses only \(1/2,1/3\), horizontal integrals vanish, and
\[ \boxed{\ S_w(X)=\frac c2\,\widetilde w(1/2)X^{1/2} -\frac{c'}3\,\widetilde w(1/3)X^{1/3} +O_{w,\varepsilon}(X^{1/8+\varepsilon})\ } \tag{2.3} \]
under RH. No (L) is needed: only a polynomial bound on \(Z_\Delta\) on \(\Re s=1/8+\varepsilon\)
and in the strip, supplied by Zhai's (0.1) for \(A\) and Titchmarsh for \(1/\zeta(4s)\).
Without RH the same proof at any \(\sigma_0>1/4\) gives \(O_\varepsilon(X^{1/4+\varepsilon})\).

**Explicit triangular weight.** For \(w_1(y)=1-y\) on \(0<y<1\) and \(0\) otherwise,
\[ \widetilde w_1(s)=\frac1{s(s+1)},\qquad S_{w_1}(X)=\sum_{n\le X}a_n\Big(1-\frac nX\Big)=\frac1X\int_0^X P(t)\,dt. \tag{2.4} \]
Choose \(\sigma_0=1/8+\varepsilon/2\). Zhai (0.1) gives
\(|A(\sigma_0+it)|\ll|t|^{1-(4/3)\varepsilon}\log|t|\); Titchmarsh under RH gives
\(|1/\zeta(4s)|\ll|t|^{\varepsilon/3}\). Thus
\(|Z_\Delta(\sigma_0+it)|\ll|t|^{1-\varepsilon}\log|t|\), and
\(\int |Z_\Delta(\sigma_0+it)|/|s(s+1)|\,dt<\infty\). The residue calculation gives (0.2).
Without RH, \(\sigma_0=1/4+\varepsilon/2\) gives \(|Z_\Delta|\ll|t|^{2/3+o(1)}\) and
\((1/X)\int_0^X P(t)dt\) has the same main terms with error \(O_\varepsilon(X^{1/4+\varepsilon})\).

**General \((1-n/X)^k\).** Here \(\widetilde w_k(s)=B(s,k+1)=k!/[s(s+1)\cdots(s+k)]\),
which decays like \(|t|^{-k-1}\). A bound \(|Z_\Delta(\sigma_0+it)|\ll|t|^M\) suffices if
\(k>M\); with Zhai's bound at \(\sigma_0=1/8+\varepsilon\), \(M<1\), so already \(k=1\) works.

**Recovering \(P(X)\) from a cutoff fails quantitatively.** Let \(w_\delta\in C_c^\infty\)
equal \(1\) on \([0,1-\delta]\), \(0\) on \([1+\delta,\infty)\), transition width \(\delta\).
Then
\[ |S_{w_\delta}(X)-P(X)|\ll\sqrt X\,\delta\log X,\qquad |\widetilde w_\delta(\sigma+it)|\ll\min\big(|t|^{-1},\delta^{-A+1}|t|^{-A}\big)\ (A\ge1). \tag{2.5} \]
If \(|Z_\Delta(\sigma+it)|\ll|t|^M\), the vertical error is
\(\ll X^\sigma\delta^{-M}\) (\(M>0\), log if \(M=0\)). Balancing with (2.5) gives
\[ E_{\rm sm}(\sigma,M)=\frac12-\frac{1/2-\sigma}{M+1} =\frac{\sigma+M/2}{M+1}. \tag{2.6} \]
At \(\sigma=1/8,M=1\) this is \(5/16>1/4\), still far from \(1/8\). (Sharp Perron gives
\(E_{\rm Perron}=(\sigma+M)/(M+1)=9/16\) there.) Again one needs \(M\to0\) as
\(\sigma\downarrow1/8\); smoothing improves constants but cannot bypass (L\(_*\)).

---

## 3. Literature survey of vertical growth of \(A(s)=\xi_{B_2}(s)\)

| Source | Vertical growth / analytic statement | Exact? |
|---|---|---|
| **Zhai**, Acta Arith. 105 (2002), 387–403, Lemma 5.2, pp. 398–399 | \(Z(s)=\sum_{x>y\ge1}[xy(x^2-y^2)]^{-s}=A(s)\). Analytic for \(\Re s>1/8\) with simple poles \(1/2,1/3\). (2) \(\sigma\ge1/2\): \(|Z(\sigma+it)|\ll\min\{\log|t|,(\sigma-1/2)^{-1}\}\). (3) \(|Z(\sigma+it)|\ll|t|^{8(1/2-\sigma)/3}\log|t|\) uniformly for \(1/8<\sigma_1\le\sigma\le1/2\). (4) \(\int_T^{2T}|Z(24/73+it)|^2dt\ll T\log^7T\). | **Yes**, explicit exponents. |
| **Au**, arXiv:2412.17196v3 Prop. 3.3; v4 §11 | \(A=\xi_{B_2}\) is meromorphic on \(\mathbb C\); on every compact \(K\subset\mathbb R\), \(|A(\sigma+it)|=O(|t|^{M(K)})\). v3 has a self-contained appendix; v4 cites Essouabri [10, Thm 3, H0S]. | Polynomial, \(M(K)\) unspecified. |
| **Bridges–Brindle–Bringmann–Franke**, arXiv:2303.11864v1, Thm 1.2/5.14 | \(\zeta_{\mathfrak{so}(5)}=6^sA\) is meromorphic, poles simple in \(\{1/2,1/3,-1/3,-2/3,\dots\}\); on \(\sigma_0\le\sigma\le\sigma_1\), \(|\zeta_{\mathfrak{so}(5)}(s)|\le P_{\sigma_0,\sigma_1}(|\Im s|)\). | Polynomial, no exponent. |
| **Komori–Matsumoto–Tsumura**, I (Ann. Inst. Fourier 56 (2006)), IV (Glasgow Math. J. 53 (2011), 185–206), book (2023) | Multivariable root-system zetas are meromorphic and of polynomial order in imaginary parts (IV §3 integral representation). No explicit single-variable \(B_2\) exponent found. | Polynomial, no exponent. |
| **Essouabri**, Ann. Inst. Fourier 47 (1997), 429–483, Thm 3 | General polynomial vertical-strip bounds for polynomial Dirichlet series satisfying H0S. | Non-explicit; not re-read directly (as cited by Au/BBBF). |
| **Matuzas**, arXiv:2607.12728v4, 2608.16363v1 | Exact leading/second residues and pole locations; continuation input is KMT/Essouabri. No explicit vertical-growth bound stated in the parts read. | Not a source for (L). |

Zhai's (0.1) is the only explicit exponent found for \(A(s)\). Interpolating by
Phragmén–Lindelöf between his exponent \(1\) at \(1/8\) and boundedness at \(1/2\)
reproduces the linear exponent \(\frac83(1/2-\sigma)\), which vanishes at \(\sigma=1/2\),
not at \(1/8\). The point \(1/8\) is the boundary of the lattice-point continuation, not a
functional-equation centre.

---

## 4. Functional equation, Euler product, double sums, Tauberian routes

1. **No scalar functional equation is known.** I found no \(s\leftrightarrow\alpha-s\)
   equation for \(A(s)\) in Au, Matuzas, BBBF, or KMT. KMT's "functional relations" are
   identities among multivariable root-system zetas, not a one-variable equation with gamma
   factors. Without one, Phragmén–Lindelöf only interpolates known boundary exponents and
   cannot produce exponent \(0\) at \(\sigma=1/8\) from boundedness at \(\sigma>1/2\).

2. **Zhai's identity is an approximate functional equation, not Lindelöf.** For \(\Re s>1/2\),
   \(X\ge2\), Zhai's proof of Lemma 5.2 writes
\[ Z(s)=\sum_{n\le X}r(n)n^{-s}+\text{boundary terms} -s\int_X^\infty F(\omega)\omega^{-s-1}\,d\omega, \tag{4.1} \]
   where \(L(u)=\sum_{n\le u}r(n)=ku^{1/2}-k'u^{1/3}+F(u)\) and
   \(\int_1^M|F(u)|du\ll M^{9/8}\log^2M\). Balancing the partial sum \(X^{1/2-\sigma}\) with
   \(|t|X^{1/8-\sigma}\) at \(X=|t|^{8/3}\) gives exactly (0.1). Improving (0.1) to
   \(|t|^\eta\) on lines \(1/8+\delta\) would require square-root-type cancellation in
   partial sums of \(r(n)\) (or much better bounds for \(F\)); this is a strong subconvexity
   problem, not a consequence of meromorphic continuation.

3. **Euler product / Hecke \(L\): impossible in the naive sense.** The coefficients
   \(r(n)=\#\{(x,y):x>y\ge1,\ xy(x^2-y^2)=n\}\) are not multiplicative:
   \(r(2)=r(3)=0\) while \(r(6)=1\) since \(2\cdot1\cdot(4-1)=6\). Thus \(A(s)\) has no
   Euler product, and I found no finite Hecke-\(L\) factorization. The rationality
   \(A(2k)\in\mathbb Q\pi^{8k}\) comes from Weyl's volume formula, not an Euler product.

4. **Mellin–Barnes / Mordell–Tornheim double sum gives polynomial growth only.** Au's
   representation (for \(f_B(x)=(1+x)(1+2x)\)) is
\[ A(s)=\frac1{2\pi i}\int_{(c)}F_f(s,z)\zeta(s+z)\zeta(3s-z)\,dz, \qquad F_f(s,z)=\int_0^\infty f_B(x)^{-s}x^{z-1}\,dx, \tag{4.2} \]
   and BBBF (5.8) uses \(\zeta_{MT,2}(s,s-k,2s+k)\) plus an integral. Bounding these with
   known polynomial bounds for \(\zeta\) and \(\zeta_{MT,2}\) gives only polynomial growth
   (Au Prop. 3.3, BBBF Thm 5.14); exponents from Stirling do not vanish as
   \(\sigma\downarrow1/8\). I could not extract (L\(_*\)).

5. **Tauberian theorems alone do not give the power saving.** Quantitative Tauberian
   theorems require a zero-free region/horizontal control or a bound on the Dirichlet series
   on a line to the right of the abscissa. Here \(1/\zeta(4s)\) creates poles at \(\rho/4\)
   on \(\Re s=1/8\) under RH, and \(A\) is the growth obstruction. Nonnegativity of \(a_n\)
   gives no cancellation in \(A\). Moreover even Zhai's classical RH bound is
   \(O(X^{127/616}\log^{963/308}X)\) with \(127/616\approx0.206>1/8\); no classical theorem
   implies the target. Zhai's proof uses \(F\), exponential sums, and Möbius sums—inputs not
   contained in the Witten identity. Using Zhai's estimates inside the contour gives only
   \(24/73\) (mean square) or \(5/16\) (smoothing + pointwise), not \(1/8\).

---

## 5. Precise missing lemma and recommendations for the paper

**Missing lemma.** It suffices to prove (L\(_*\)), or the weaker mean-square statement
\[ \exists\,\delta_j\downarrow0,\ \eta_j\downarrow0:\qquad \int_T^{2T}|A(1/8+\delta_j+it)|^2\,dt\ll_j T^{1+\eta_j}\quad(T\ge2). \tag{5.1} \]
Indeed dyadic Cauchy–Schwarz then gives
\(\int_1^X|A(\sigma_j+it)|/t\,dt\ll X^{\eta_j/2}\log X\), and (1.7) follows. Neither (L\(_*\))
nor (5.1) is in the literature found; (5.1) is a natural open target.

**Recommendations.**
1. **State the rigorous RH-only theorem in smoothed/integrated form:** (2.3) for every
   \(w\in C_c^\infty((0,\infty))\), and explicitly (0.2)/(2.4). These need only RH plus
   published polynomial bounds (Zhai (0.1) and Titchmarsh), not (L).
2. **Do not advertise unweighted \(O(X^{1/8+\varepsilon})\) under RH alone.** State it either
   under RH + (L\(_*\)) (preferred: weaker and transparent) or under Round-10's (L), clearly
   flagging that (L) is unproved and stronger than needed.
3. **Quote Zhai's explicit bound (0.1) honestly** as the state of the art; note it is not
   Lindelöf-type and does not close the gap. Mention (5.1) as the natural future target.
4. Keep the formal explicit formula of Round 10 separate: it additionally needs convergence,
   simple-zero/non-cancellation, and \(1/\zeta'\) control; do not let it obscure the rigorous
   smoothed theorem.
