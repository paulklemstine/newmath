# Round 17 — Mean square of \(A(s)=\xi_{B_2}(s)\) at \(\Re s=1/4\): off-diagonal formulation, new bounds, and analog models

**Date:** 2026-12-30. **Read:** `round16/meansquare-14.md`, `round16/wildcard-converses.md`, `round15/growth-3.md`, `round14/growth-2.md`, `round13/growth-attack.md`, `round13/erh-384-check.md`, `round11/close-the-gap.md`.
**Script/output:** `experiments/pythagorean_zeta_round17_meansquare.py` \(\to\) `experiments/output_round17_meansquare.txt`.
Family 384 is kernel-checked, so RH/ERH may be quoted unconditionally; the new power-saving theorem in §2 is in fact unconditional (it uses only Zhai's published bounds on \(F\)).

## 0. Verdict

1. **Target (MS\(_{14}\)): \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\) is still not proved.** The exact reduction to a signed off-diagonal/additive-energy estimate (OD-T) from Round 16 is re-derived in §1; all four balanced-AFE terms are displayed and the missing term is isolated.
2. **New unconditional rigorous bound [PROVED].** Using the Stieltjes tail, the exact weighted Plancherel identity, and a one-variable slicing (large-sieve) bound for the quartic form \(\Delta=pq(p+q)(p+2q)\),
   \[
   \int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{419/273+\varepsilon},\qquad 419/273\approx1.5348,
   \tag{0.1}
   \]
   improving Hardy convexity \(211/119\approx1.773\) and the trivial pointwise bound \(T^2\). General form: if \(\int_U^{2U}|F|^2\ll U^\beta\), \(\beta<7/4\), then the exponent is \(1+1/(7-4\beta)\).
3. **Truncated balanced polynomial [PROVED].** For \(P_X(t)=\sum_{\Delta\le X,\ \Delta=pq(p+q)(p+2q)}\Delta^{-1/4-it}\) (multiplicity included), \(\int_T^{2T}|P_X|^2dt\ll T X^{1/4}\log^2X\) for \(X\le cT^3\); at \(X=cT^2\) this is \(T^{3/2}\log^2T\). Thus the term-\(00\) AFE polynomial already has mean square \(O(T^{3/2+\varepsilon})\); the loss \(T^{1/2}\) over the diagonal is exactly the loss in the slicing/Cauchy–Schwarz step.
4. **Conditional theorems.** (i) If \(\int_1^M|F|^2du\ll M^{5/4+\varepsilon}\) (implied by the natural pointwise scale \(F\ll u^{1/8+\varepsilon}\); numerically \(\mathrm{RMS}/u^{1/8}\approx0.31\)–\(0.39\)), then (0.1) improves to \(T^{3/2+\varepsilon}\). (ii) If the signed off-diagonal bounds (OD-T) hold for all four balanced-AFE terms, then (MS\(_{14}\)) holds and gives unweighted \(O_\varepsilon(X^{1/4+\varepsilon})\).
5. **Analog models and numerics.** The cusp-form line mean square on \(\Re s=1/4\) is \(T^2\) up to \(T^{o(1)}\) (not \(T^{3/2}\) as stated in Round 16), the \(E_8\) primitive quotient has poles on the line, and the signed benchmark \(Z(s)=\zeta(2s)/\zeta(s)\) satisfies \(|Z(1/4+it)|\ll_\varepsilon t^{-1/4+\varepsilon}\) (hence mean square \(O(T^{1/2+\varepsilon})\)) under RH. New NUFFT data confirm window-shape stability of the \(T\log T\) coefficient and give the term-\(00\) diagonal coefficient \(1.38\)–\(1.40\) vs full \(A\) coefficient \(\approx2.91\) on \(X=10^{17}\), \(T\le1.4\times10^4\).

## 1. Exact signed off-diagonal formulation [re-derivation]

Let \(s=1/4+it\), \(f(x)=(1+x)(1+2x)\), \(F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx\). The balanced Mellin–Barnes formula at \(c=1/4\) is
\[
A(1/4+it)=\frac1{2\pi}\int_{\mathbb R}F(1/4+it,1/4+iy)\,
 \zeta(1/2+i(t+y))\zeta(1/2+i(3t-y))\,dy+O(e^{-\pi t/2}),
\tag{1.1}
\]
with the integral supported (up to exponential error) on \(0<y<2t\). Insert the smooth approximate functional equation for each \(\zeta(1/2+iu)\),
\[
\zeta(1/2+iu)=\sum_{n\ge1}\frac{V_u(n/\sqrt u)}{n^{1/2+iu}}
 +\chi(1/2+iu)\sum_{m\ge1}\frac{V_{-u}(m/\sqrt u)}{m^{1/2-iu}}+O(u^{-N}),
\tag{1.2}
\]
where \(V\) is a fixed smooth cutoff with \(V\equiv1\) on \([0,1-\eta]\), \(\operatorname{supp}V\subset[0,2]\), uniformly for \(t\le u\le 3t\). There are four terms \((\varepsilon_1,\varepsilon_2)\in\{0,1\}^2\).

**Term (0,0) — exact evaluation.** The \(y\)-integral is a Fourier transform in \(\log x\): with \(u=t+y,\,v=3t-y\),
\[
\frac1{2\pi}\int_{\mathbb R}F(s,1/4+iy)e^{-iy\log n+iy\log m}\,dy
 =f(n/m)^{-s}(n/m)^{1/4}.
\tag{1.3}
\]
Multiplying by \(n^{-1/2}e^{-it\log n}m^{-1/2}e^{-3it\log m}\) gives
\[
P_T(t)=\sum_{n,m\le C T^{1/2}}\alpha_{n,m}(t)\,\Delta_{n,m}^{-1/4}e^{-it\log\Delta_{n,m}},
\qquad \Delta_{n,m}=nm(m+n)(m+2n),
\tag{1.4}
\]
with \(\alpha_{n,m}(t)\) smooth, real, bounded, equal to \(1+O(\eta)\) in the bulk, and \(\alpha=0\) for \(n,m>C T^{1/2+\eta}\). For the sharp idealization \(\alpha\equiv1\) on \(\Delta\le X\) one has exactly
\[
\int_T^{2T}\Big|\sum_{\Delta\le X}b_\Delta e^{-it\log\Delta}\Big|^2dt
=T\sum_{\Delta\le X}b_\Delta^2
+2\Re\sum_{\Delta<\Delta'\le X}b_\Delta b_{\Delta'}
\frac{e^{2iT\log(\Delta'/\Delta)}-e^{iT\log(\Delta'/\Delta)}}{i\log(\Delta'/\Delta)},
\tag{1.5}
\]
where \(b_\Delta=r(\Delta)\Delta^{-1/4}\), \(r(\Delta)=\#\{(n,m):\Delta_{n,m}=\Delta\}\). The first term is the diagonal
\[
T\sum_{\Delta\le X}r(\Delta)^2\Delta^{-1/2}\asymp T\log X;\qquad X\asymp T^2\ \Rightarrow\ \asymp T\log T.
\tag{1.6}
\]
Numerically (Round 16 and §5) \(\sum_{\Delta\le54T^2}r^2\Delta^{-1/2}/\log T\approx1.38\)–\(1.40\) for \(T=10^3\)–\(10^4\), while term (0,0) contributes \(I(P_T)/(T\log T)\approx1.34\)–\(1.39\); the other AFE terms and multiplicities bring the full \(A\) coefficient to \(\approx2.91\).

**Other three terms.** For \((\varepsilon_1,\varepsilon_2)\ne(0,0)\), the factors \(\chi(1/2+iu)\) and/or \(\chi(1/2+iv)\) contribute phases with \(y\)-derivative \(\mp\log(u/2\pi),\mp\log(v/2\pi)\). Combined with \(\log x\), each has additional stationary points in \((x,y)\); after stationary phase they are again double sums of length \(O(T^{1/2})\) with weights of size \((\Delta_{n,m}')^{-1/4}\) (possibly with modified phases), not smaller terms. None can be discarded. Denote them \(P_T^{(1,0)},P_T^{(0,1)},P_T^{(1,1)}\).

**(OD-T) [missing].** With smooth weights as in (1.4), the four off-diagonal quadratic forms
\[
\sum_{\Delta\ne\Delta'}r(\Delta)r(\Delta')
(\Delta\Delta')^{-1/4}\alpha_\Delta\alpha_{\Delta'}
K_T\!\left(\log\frac{\Delta}{\Delta'}\right)\ll_\varepsilon T^{1+\varepsilon},
\qquad
K_T(z)=\int_T^{2T}e^{-itz}\,dt,
\tag{1.7}
\]
for all four AFE terms, imply \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\). The absolute-value version of (1.7) is false with the wrong size: at \(T=200,400\) the absolute kernel bound is \(4.42T^2\) and \(3.47T^2\) (Round 16), while the actual signed term (0,0) is \(-13\%\) and \(-4.4\%\) of the diagonal. Thus (1.7) requires genuine cancellation in the quartic additive correlations, not additive energy on absolute values.

## 2. New rigorous bounds [PROVED]

### 2.1 Slicing lemma for the quartic double sum
**Lemma A.** For \(\sigma=1/4\) and \(X\ge1\),
\[
\int_T^{2T}\Big|\sum_{\substack{p,q\ge1\\ \Delta(p,q)\le X}}\Delta(p,q)^{-1/4-it}\Big|^2dt
\ll T X^{1/4}\log^2 X
\tag{2.1}
\]
uniformly for \(X\le cT^3/(\log T)^3\) (in particular \(X\le T^{3-\delta}\)). At \(X=cT^2\) the right side is \(\ll T^{3/2}\log^2T\).

*Proof.* Decompose into dyadic blocks \(p\in[P,2P]\), \(q\in[Q,2Q]\), at most \(O(\log^2X)\) nonempty blocks. For fixed \(p\), write \(\theta_{p,q}=\log\Delta(p,q)\) and \(a_{p,q}=\Delta(p,q)^{-1/4}\). Since \(\partial_q\log\Delta=1/q+1/(p+q)+2/(p+2q)\ge1/q\ge1/(2Q)\),
\[
|\theta_{p,q}-\theta_{p,q'}|\ge \frac{|q-q'|}{2Q}.
\]
Hence, by the elementary mean-value bound \(|K_T(\theta_{p,q}-\theta_{p,q'})|\le2/|\theta_{p,q}-\theta_{p,q'}|\le4Q/|q-q'|\),
\[
\int_T^{2T}\Big|\sum_q a_{p,q}e^{-it\theta_{p,q}}\Big|^2dt
\le T\sum_q a_{p,q}^2+4Q\sum_{q<q'}\frac{a_{p,q}a_{p,q'}}{q'-q}
\ll (T+Q\log Q)\sum_q a_{p,q}^2.
\]
For \(X\le cT^3/(\log T)^3\) one has \(Q\le X^{1/3}\ll T/\log T\), so the second term is \(\ll T\sum_q a_{p,q}^2\). Cauchy–Schwarz over at most \(2P\) values of \(p\) gives
\[
\int_T^{2T}\Big|\sum_{p,q}a_{p,q}e^{-it\theta_{p,q}}\Big|^2dt
\ll T P\sum_{p,q}a_{p,q}^2.
\]
On a block with \(P\le Q\), \(\Delta(p,q)\asymp P Q^3\) (and for \(P\ge Q\), \(\Delta\asymp P^3Q\)); in either case \(\Delta^{-1/2}\ll P^{-1/2}Q^{-1/2}\max(P,Q)^{-1}\). Thus \(\sum_{p,q}a_{p,q}^2\ll P^{1/2}Q^{1/2}/\max(P,Q)\). If \(P\le Q\), then \(P Q^3\ll X\) and \(P\le Q\) give \(P^{3/2}Q^{-1/2}=P(P/Q)^{1/2}\le P\ll X^{1/4}\); if \(P\ge Q\), \(P^{1/2}Q^{1/2}\ll X^{1/4}\) from \(P^3Q\ll X\) (split \(P\le X^{1/4}\) and \(P\ge X^{1/4}\)). Therefore every block contributes \(\ll T X^{1/4}\), and the number of blocks is \(O(\log^2X)\). \(\square\)

### 2.2 Plancherel bound for the Stieltjes tail
Recall from Round 14 (2.1) with \(L(u)=\sum_{\Delta\le u}1=k u^{1/2}-k'u^{1/3}+F(u)\),
\[
A(s)=\frac{ks}{s-1/2}-\frac{k's}{s-1/3}+s\int_1^\infty F(u)u^{-s-1}du
\qquad(\Re s>\theta:=23/146),
\tag{2.2}
\]
and the sharp-cutoff form
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac k2\frac{X^{1/2-s}}{s-1/2}
-\frac{k'}3\frac{X^{1/3-s}}{s-1/3}+E_X(s),
\tag{2.3}
\]
where
\[
E_X(s)=s\int_X^\infty F(u)u^{-s-1}du-X^{-s}F(X).
\tag{2.4}
\]
Put \(G_\sigma(v)=F(e^v)e^{-\sigma v}\). Plancherel in \(t\) gives, for \(\sigma=1/4\),
\[
\int_{\mathbb R}\frac{|E_X(\sigma+it)+X^{-\sigma-it}F(X)|^2}{\sigma^2+t^2}\,dt
=2\pi\int_X^\infty |F(u)|^2u^{-2\sigma-1}\,du.
\tag{2.5}
\]
On \([T,2T]\), \(1/(\sigma^2+t^2)\asymp T^{-2}\), hence
\[
\int_T^{2T}|E_X(1/4+it)|^2dt\ll
T^2\int_X^\infty |F(u)|^2u^{-3/2}du+T\,X^{2\theta-1/2}\log^{2A}X.
\tag{2.6}
\]
With Zhai's bounds \(|F(u)|\ll u^\theta\log^A u\), \(\int_1^M|F|\ll M^{9/8}\log^2M\) (unconditional), dyadic summation gives
\[
\int_U^{2U}|F|^2du\ll U^{\beta}\log^{A+2}U,\qquad
\beta:=\theta+\frac98=\frac{749}{584},
\qquad
\int_X^\infty |F(u)|^2u^{-3/2}du\ll X^{\beta-3/2}\log^{A+2}X
\tag{2.7}
\]
(the last sum converges because \(\beta<3/2\)). The boundary term in (2.6) has exponent \(1+(2\theta-1/2)\alpha\), which is smaller than the first term at the optimum below.

### 2.3 Unconditional mean-square theorem
**Theorem A.** With \(\theta=23/146\), \(\beta=\theta+9/8=749/584\), choose \(\alpha=1/(7/4-\beta)=584/273\) and \(X=T^\alpha\). Then, unconditionally,
\[
\int_T^{2T}|A(1/4+it)|^2dt\ll_{\varepsilon}T^{419/273+\varepsilon},
\qquad \frac{419}{273}=1+\frac{1}{4}\frac{584}{273}=1+\frac{146}{273}.
\tag{2.8}
\]
*Proof.* Apply Lemma A to \(P_X\) in (2.3): \(\int_T^{2T}|P_X|^2dt\ll T X^{1/4}\log^2X\) (valid since \(\alpha=2.139<3\)). Apply (2.6)–(2.7) to \(E_X\): the main tail is \(\ll T^2X^{\beta-3/2}\log^C X\), the boundary term is \(\ll TX^{2\theta-1/2}\log^C X\), and the residue terms contribute \(\ll T(X^{1/4}/T)^2=X^{1/2}/T\). With \(X=T^\alpha\), the two leading exponents equal
\[
1+\frac{\alpha}{4}=2+\left(\beta-\frac32\right)\alpha
\ \Longleftrightarrow\ 1=\alpha\left(\frac74-\beta\right),
\]
giving \(1+\alpha/4=419/273\); all other terms have smaller exponents. Logs are absorbed into \(T^\varepsilon\). \(\square\)

*General table.* If \(\int_U^{2U}|F|^2\ll U^\beta\log^C U\) with \(\beta<17/12\), the same proof gives exponent \(1+1/(7-4\beta)\):
\[
\begin{array}{c|c|c}
\text{input on }F & \beta & \text{mean-square exponent}\\ \hline
\text{pointwise }F\ll u^\theta\ (\text{trivial }L^2) & 1+2\theta=211/146 & 200/127=1.5748\\
\text{pointwise }F\ll u^\theta+\text{Zhai }L^1\ (9/8) & 749/584=1.2825 & 419/273=1.5348\\
\text{conjectural }L^2\text{ input }F\ll u^{1/8+\varepsilon} & 5/4 & 3/2\\
\text{(OD-T) / diagonal prediction} & - & 1+\varepsilon
\end{array}
\]
Thus even a full proof of the natural \(L^2\) bound \(|F|\sim u^{1/8}\) gives only \(T^{3/2}\), not the diagonal \(T\log T\); reaching \(T^{1+\varepsilon}\) requires cancellation in (1.7), not only distribution bounds for \(F\).

### 2.4 Truncated balanced polynomial and conditional full theorems
**Theorem B [proved].** For \(P_{cT^2}(t)=\sum_{\Delta\le cT^2}\Delta^{-1/4-it}\),
\[
\int_T^{2T}|P_{cT^2}(t)|^2dt\ll T^{3/2}\log^2T.
\tag{2.9}
\]
This is Lemma A with \(X=cT^2\). It applies to the sharp term-\((0,0)\) polynomial of (1.4) (smooth weights of bounded variation are handled by dyadic partial summation/strip decomposition at the same exponents).

**Theorem C [conditional].** (i) Under **(F2)** \(\int_1^M|F(u)|^2du\ll_\varepsilon M^{5/4+\varepsilon}\), Theorem A with \(\beta=5/4\) gives \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{3/2+\varepsilon}\). **(F2)** follows from the natural pointwise hypothesis \(F(u)\ll_\varepsilon u^{1/8+\varepsilon}\). (ii) Under **(OD-T)** (1.7) for all four balanced-AFE terms, \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\); by Round-16 Theorem 1 this implies \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{1/4+\varepsilon})\).

**Hardy convexity.** Combining Theorem A's anchor \(\lambda(1/4)\le419/273\) with Zhai's \(\lambda(24/73)=1\) lowers the Hardy-convexity upper envelope on \((1/4,24/73)\) compared with Round 15's \(211/119\) anchor, but the minimum Perron exponent \(\inf_{\sigma>1/4}(\lambda(\sigma)-1+2\sigma)/(\lambda(\sigma)+1)\) remains \(24/73\) (attained from Zhai's line), so there is **no new unweighted exponent**.

## 3. Which methods can/cannot bound (OD-T)?

- **Large sieve.** On \(\Delta\le X\), the generic Montgomery–Vaughan bound is \((T+X)\sum b_\Delta^2\); for \(X\gg T\) it is \(\gg X\log X\) and with the Stieltjes tail gives exponent \(>2\). Lemma A is the sharp one-coordinate refinement using the algebraic monotonicity of \(\Delta(p,q)\), saving \(X^{1/4}\) over \(X\). It stops at \(T^{3/2}\) at \(X=T^2\) because Cauchy–Schwarz over \(p\sim T^{1/2}\) loses \(T^{1/2}\).
- **Van der Corput / Poisson.** \(\partial_p\log\Delta,\partial_q\log\Delta>0\), and at the top scale \(p,q\asymp T^{1/2}\), \(t\asymp T\), the second derivatives are \(t/p^2\asymp1\): precisely the critical curvature scale, so second-derivative tests give no cancellation. Poisson summation in \(q\) produces a dual sum of the same length \(T^{1/2}\) with Legendre-type phase — this is the dual balanced-AFE term \((0,1)\), not a shorter sum. No exponent-pair argument beats Zhai's \(F\) bound.
- **Decoupling/BDG.** Decoupling bounds higher moments of curved exponential sums; here the second moment is already diagonal \(T\log T\) and the obstacle is signed additive correlations of the *values* of a quartic form. The curvature is \(O(1)\), so no large-parameter saving is available; even a hypothetical \(T^{1+\varepsilon}\) fourth moment does not control the signed quadratic form (1.7).
- **Spectral/Selberg trace formula.** \(A(s)\) is not a standard automorphic \(L\)-function (no Euler product; \(r(n)\) not multiplicative) and has no Rankin–Selberg unfolding. The Selberg quotient identity of Round 16 only cancels the shared \(\zeta(4s)\); it gives no new mean-square.
- **Shintani/multiple zeta.** The binary-cubic Shintani zeta is a different four-variable object; no identity connects it to \(A\). Its best subconvexity \(t^{98/99}\) is far from \(t^\varepsilon\) and does not yield (1.7). Mordell–Tornheim moment theorems require domains (\(\sigma>1/2\), or \(4\sigma>3/2\)) empty at \(\sigma=1/4\) (Round 14 §1).
- **Moment estimates.** Cauchy–Schwarz in \(y\) with the fourth moment of \(\zeta\) gives \(T^{9/4}\log^2T\), worse than \(T^2\). The balanced AFE term (0,0) has mean square \(O(T^{3/2})\) by Theorem B, but the three dual terms and the signed off-diagonals remain uncontrolled at the \(T^{1+\varepsilon}\) scale.
- **Exact missing statement.** Prove (1.7) (with smooth weights) for the four balanced-AFE terms, or equivalently prove cancellation in the near-collision sum over \(\Delta(p,q)\approx\Delta(p',q')\) at scale \(|\Delta-\Delta'|\lesssim \Delta/T\). A sufficient large-sieve formulation is a uniform cluster bound: if every frequency interval of length \(\asymp1/T\) contains at most \(T^{o(1)}\) seeds (weighted), binwise large sieve gives \(T^{1+\varepsilon}\); this is not proved. Lemma A only gives the unconditional \(T^{3/2}\) substitute.

## 4. Analog mean-square models [benchmarks]

1. **\(E_8\) all / primitive.** \(Z_{E8}^{\rm all}=240\zeta(s)\zeta(s-3)\): exact asymptotic \(\int_T^{2T}|Z_{E8}^{\rm all}(1/4+it)|^2dt\sim C_{E8}T^8\), \(C_{E8}=13.853677\ldots\), from the shifted second moment at \(3/4,15/4\). The primitive quotient \(Z_{E8}^{\rm prim}=Z_{E8}^{\rm all}/\zeta(2s)\) has poles at \(\rho/2\) on \(\Re s=1/4\) (under 384), so its literal line mean square diverges and typical size is \(t^{7/2+o(1)}\). No boundedness and no transferable contour balance.
2. **Cusp-form line.** For a normalized weight-\(k\) newform \(L(s,f)\) with \(a=(k-1)/2\), \(\Lambda(s,f)=(N^{1/2}/2\pi)^s\Gamma(s+a)L(s,f)\), FE gives
   \[
   |L(1/4+it,f)|=|\gamma(3/4-it)/\gamma(1/4+it)|\,|L(3/4-it,f)|\asymp t^{1/2}|L(3/4-it,f)|.
   \tag{4.1}
   \]
   Using the standard GL2 second-moment bound at \(3/4\) (\(\int_T^{2T}|L(3/4-it,f)|^2dt\ll T^{1+\varepsilon}\)), this gives \(\int_T^{2T}|L(1/4+it,f)|^2dt\ll T^{2+\varepsilon}\), and the shifted moment asymptotic predicts \(\asymp T^2\). This **corrects Round 16's \(T^{3/2}\)** (which would correspond to gamma ratio \(t^{1/4}\)); the single-cusp case is worse, not better, than \(B_2\). Dividing by \(\zeta(2s)\) adds poles at \(\rho/2\) on \(\Re s=1/4\) and destroys literal \(L^2\).
3. **Signed benchmark \(Z(s)=\zeta(2s)/\zeta(s)=\sum\lambda(n)n^{-s}\).** At \(s=1/4+it\),
   \[
   |Z(1/4+it)|^2=\frac{|\zeta(1/2+2it)|^2}{|\chi(1/4+it)|^2|\zeta(3/4-it)|^2}.
   \tag{4.2}
   \]
   Under 384/RH, \(|\zeta(1/2+2it)|\ll_\varepsilon t^\varepsilon\), \(|1/\zeta(3/4-it)|\ll_\varepsilon t^\varepsilon\) (fixed \(\Re>1/2\)), and \(|\chi(1/4+it)|\asymp t^{1/4}\). Hence \(|Z(1/4+it)|\ll_\varepsilon t^{-1/4+\varepsilon}\) and
   \[
   \int_T^{2T}|Z(1/4+it)|^2dt\ll_\varepsilon T^{1/2+2\varepsilon}
   \tag{4.3}
   \]
   (heuristically \(\asymp T^{1/2}\log T\), using mean square \(\log T\) for \(\zeta(1/2)\) and \(\zeta(3/2)/\zeta(3)\) for \(1/\zeta(3/4)\)). Thus a signed Euler-product series can decay on the target line because the scalar future equation moves the inverse zeta to \(\Re>1/2\); \(A\) has no scalar FE and cannot be treated this way. The \(A_2\) sibling \(jk(j+k)^{-s}\) at \(\sigma=1/3\) has the same \(1/2+1/2\) MB balance and the same obstruction.

## 5. Numerical extension [finite range only]

Script `pythagorean_zeta_round17_meansquare.py` (\(\sim89\) s) uses the Round-16 NUFFT + Stieltjes tail. Cutoff reliability (Round 16 table): \(X=10^{15}\) agrees with \(X=10^{17}\) to \(10^{-5}\) in window integrals through \(T=5000\) (drift \(0.56\%\) at \(T=10^4\)), and \(X=10^{14}\) is the reference for \(T\le3000\).

**Window-shape dependence, \(X=10^{15}\).** For \(W(a,b;T)=\int_{aT}^{bT}|A|^2dt\) and \(L=(b-a)T\), \(W/(L\log(\sqrt{ab}T))\) should tend to the same leading coefficient \(C\approx2.91\) as \(T\to\infty\). Values at \(T=1000,2000\):
\[
\begin{array}{c|cccccc}
(a,b)&(1,2)&(1,1.5)&(1.5,2)&(1,3)&(2,3)&(2,4)\\ \hline
T=1000&2.06&2.04&2.06&2.12&2.13&2.17\\
T=2000&2.17&2.13&2.18&2.20&2.19&2.20
\end{array}
\]
The shape dependence at fixed \(T\) is \(\lesssim0.1\) and shrinks; all windows rise slowly toward \(\approx2.9\) as \(T\) grows. This supports a common \(T\log T\) leading coefficient independent of the window, with finite-\(T\) subleading drift.

**Cumulative fits, \(X=10^{15}\).** On ranges inside \([500,5000]\): \(T\log T\) gives \(A=2.85\)–\(3.13\), \(B=-8.6\) to \(-10.8\), rms \(3\times10^{-3}\)–\(10^{-2}\); \(T\log^2 T\) gives leading \(C=0.13\)–\(0.41\), rms only slightly smaller. On the larger \(X=10^{17}\) range \([500,14000]\) Round 16 gave stable \(A=2.91\pm0.04\), \(B=-9.0\pm0.2\) and negative \(C\) on central ranges. Conclusion (finite range): data are consistent with \(I(T)=C T\log T+D T+o(T)\), \(C\approx2.91\), and disfavor pure \(T\log^2T\) on the larger range, but cannot distinguish \(\log\) vs \(\log^2\) by themselves.

**Truncated polynomial and diagonal.** At \(X=54T^2\):
\[
\begin{array}{c|cccc}
T&1000&3000&6000&10000\\ \hline
\sum_{\Delta\le X}r^2\Delta^{-1/2}/\log T&1.399&1.391&1.386&1.383\\
I(P_T)/(T\log T)&1.335&1.365&1.390&1.392\\
I(P_T)/\text{diagonal}&0.954&0.981&1.003&1.006
\end{array}
\]
The diagonal itself is almost the whole mean square of \(P_T\) (signed off-diagonal \(\lesssim5\%\)), and its coefficient drifts slowly toward \(\approx1.38\), below the full \(A\) coefficient \(\approx2.91\) by a factor \(\approx2.1\). The other AFE terms are therefore not negligible in the constant.

**Extra \(\sigma\) grid, \(X=10^{14}\).** Adding \(\sigma=0.22,0.24,0.26,0.28,0.32,0.35,0.45\) between Round 16 points confirms the monotone transition: cumulative \(\lambda[1000,3000]=1.365,1.268,1.191,1.135,1.070,1.047,1.020\) at those \(\sigma\). On \(\sigma\ge0.3\) the exponent is consistent with \(1\); at \(\sigma=0.25\) it is \(1.227\) (still pre-asymptotic, consistent with \(T\log T\)); at \(\sigma=0.2\) it is \(1.482\). Numerical range supports \(T^{1+\varepsilon}\) at \(\sigma=1/4\) and bounded mean square above, but proves neither.

## 6. Clean statements and status ledger

- **(Theorem A, unconditional) [PROVED].** \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{419/273+\varepsilon}\) (\(419/273\approx1.5348\)), using only Zhai's \(F(u)\ll u^{23/146}\log^{315/146}u\) and \(\int_1^M|F|\ll M^{9/8}\log^2M\). More generally \(\beta<17/12\) with \(\int_U^{2U}|F|^2\ll U^\beta\) gives exponent \(1+1/(7-4\beta)\).
- **(Theorem B, unconditional) [PROVED].** The truncated quartic polynomial \(P_{cT^2}\) satisfies \(\int_T^{2T}|P_{cT^2}|^2dt\ll T^{3/2}\log^2T\); general \(X\le cT^3/(\log T)^3\) gives \(TX^{1/4}\log^2X\).
- **(Theorem C, conditional) [CONDITIONAL].** **(F2)** \(\int_1^M|F|^2\ll M^{5/4+\varepsilon}\) (implied by \(F\ll u^{1/8+\varepsilon}\)) \(\Rightarrow\) \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{3/2+\varepsilon}\). **(OD-T)** (1.7) for all four balanced-AFE terms \(\Rightarrow\) \(T^{1+\varepsilon}\) and unweighted \(O_\varepsilon(X^{1/4+\varepsilon})\).
- **Proved benchmarks.** \(E_8\) all mean square \(\sim C_{E8}T^8\); \(E_8\) primitive diverges on the line; cusp form line mean square \(\asymp T^{2+o(1)}\) (upper \(O(T^{2+\varepsilon})\)) — correcting the Round-16 \(T^{3/2}\); signed \(\zeta(2s)/\zeta(s)\) satisfies \(\int_T^{2T}|Z(1/4+it)|^2dt\ll T^{1/2+2\varepsilon}\).
- **Still open / exact gap.** (OD-T) (1.7): signed cancellation in additive correlations of \(\Delta=pq(p+q)(p+2q)\) near collisions at scale \(\Delta/T\). No known large sieve, van der Corput, Poisson, decoupling, spectral, Shintani or moment estimate proves it. Target \(T^{1+\varepsilon}\) (or \(T\log T\)) remains open; numerical data on \(T\le1.4\times10^4\) favor \(I(T)\approx2.91\,T\log T-4.98\,T\) but do not prove it.
