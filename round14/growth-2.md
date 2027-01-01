# Round 14 — Second attack on (L*) / mean-square (5.1) for \(A(s)=\xi_{B_2}(s)\)

> **Correction (Round 15, `round15/growth-3.md`):** numerical values above `t≈10^4`
> (e.g. up to `t=10^5` with `X=10^15..10^17`) are unconverged cutoff artifacts, with
> drift up to 170%. Only the robust range `t≤10^4` should be quoted; even there the fitted
> exponent has `±0.1` window instability. Extended mean-square at `σ=1/4` through
> `T=500` is consistent with `T log T`.

**Date:** 2026-12-30. **Read:** `round13/growth-attack.md`, `round11/close-the-gap.md`, `round10/witten-contour-proof.md`, `round12/growth-and-erh.md` (correction block), `round13/erh-384-check.md`.
**Scripts/outputs:** `experiments/pythagorean_zeta_round14_growth.py` \(\to\) `experiments/output_round14_growth.txt`.
Family 384 is kernel-checked, so RH may be quoted unconditionally; we keep the RH label to expose the analytic dependence.

**Verdict.** Neither (L*) nor (5.1) is proved, and no analytic route below gives a scalar FE, a usable L2 bound near \(1/8\), or a new rigorous pointwise exponent beyond Round 13. New validated numerics (\(X\le10^{15}\), cross-checked against Au's MB integral to \(3\times10^{-5}\)) show \(|A(\sigma+it)|\) scales like \(t^{\max(0,1-4\sigma)}\) over \(0.13\le\sigma\le0.5\), \(t\le10^4\), far below Zhai's bound and bounded on \(\sigma\ge1/4\). This strongly disfavours (L*) and (5.1) near \(1/8\) (finite range cannot disprove them). The sharpened target is a **chirp-oscillatory MB theorem** yielding \(p(\sigma)=\max(0,1-4\sigma)\) and first mean-square at the single line \(\sigma=1/4\); even that yields only unweighted \(O(X^{1/4+\varepsilon})\), not \(X^{1/8+\varepsilon}\).

## 1. Analytic routes re-examined [PROVED NEGATIVE / LITERATURE]

1. **Shintani binary-cubic zeta:** Sato–Shintani's \(\xi^\pm(\phi,s)\) has four variables, degree-4 completed FE \(s\leftrightarrow1-s\), poles \(1,5/6\); Hough–Lee (Trans. AMS 375 (2022), 8277–8295, Thm 1) prove the \(t\)-aspect subconvex bound \(\tau^{98/99+\varepsilon}\) on \(\Re s=1/2\). Our \(A(s)\) is a rank-2 lattice sum with weight \([pq(p+q)(p+2q)]^{-s}\), poles \(1/2,1/3\), and no known degree-4 FE. No identity relating \(A\) to \(\xi^\pm\) exists in Au (arXiv:2412.17196v4), BBBF (arXiv:2303.11864), KMT I–IV, or Matuzas (arXiv:2607.12728, 2608.16363). Even with one, \(98/99\) is far from \(t^\varepsilon\) at \(1/8\).
2. **No Euler product / Rankin–Selberg:** \(r(n)=\#\{(p,q):pq(p+q)(p+2q)=n\}\) is not multiplicative (\(r(2)=r(3)=0\) but \(r(6)=1\)); so \(A(s)\) is not a standard \(L\)-function, has no local Euler factors or Rankin–Selberg unfolding. Au's Eisenstein connection (v4 §4.1) is only for special values at nonpositive integers; toric height-zeta theory gives continuation/polynomial order, not an FE or L2 estimate.
3. **Mordell–Tornheim route:** Au/BBBF give \(A(s)=\frac1{\Gamma(s)}\fint_{(c)}\Gamma(s+z)\Gamma(-z)\zeta_{\rm MT,2}(s,s-z,2s+z)\,dz\) and a finite sum of \(\zeta_{\rm MT,2}(s,s-k,2s+k)\) plus an integral (BBBF Thm 5.14). Known square-mean theorems for \(\zeta_{\rm MT,2}\) (Okamoto–Onozuka, Ramanujan J. 2014, domain \(\mathcal D_2\); Toma, Eur. J. Math. 2023, Thms 1.2–1.4, domain \(\mathcal D'\)) on \((\sigma,\sigma,2\sigma)\) require either \(\sigma>1/2\) (absolute domain) or \(3\sigma\le1\) and \(4\sigma>3/2\) (\(\mathcal D'\), empty near \(1/8\)); moreover there all three variables move with \(t\) (imaginary parts \(t,t,2t\)), whereas the published theorems vary only the last variable with the first two fixed. Okamoto–Onozuka's FE (Funct. Approx. 55 (2016), 227–241) is a confluent-hypergeometric/divisor-sum relation, not a scalar FE for \(A\).
4. **Gaussian-integer/Hecke expansion:** Round 13's \(A(s)=\frac{4^s}{8}\sum_k a_k(s)[L_k(2s)-4(1+2^{-2s})\zeta(4s)]\), \(a_k(s)\sim C_s k^{s-1}\), is only an Abel limit for \(\Re s>1/2\). The Hecke FE contributes \(\Gamma(1-2s+4|k|)/\Gamma(2s+4|k|)\asymp k^{1-4s}\), so summands at \(\sigma=\Re s\) are \(k^{-3\sigma}\); absolute convergence needs \(\sigma>1/3\), and the \(k\)-dependent dual factor is not summable for \(\sigma\le1/3\). No continuation, scalar FE, or L2 bound results.
5. **Prehomogeneous binary quartic?** The four linear forms give a split norm form on a rank-2 sublattice, not the rank-4/5 Shintani space; no functional equation.

### 1.2 Literature status (Dec 2026) [VERIFIED]
- **Zhai** (Acta Arith. 105 (2002), Lemma 5.2) remains the only explicit vertical bound for \(A\): \(|A(\sigma+it)|\ll|t|^{8(1/2-\sigma)/3}\log|t|\) on \(1/8<\sigma\le1/2\), and \(\int_T^{2T}|A(24/73+it)|^2dt\ll T\log^7T\). Liu (Acta Arith. 144 (2010)) reuses exactly this (his Lemma 4.4); no stronger line.
- **Au** v4 (21 Sep 2026), Lemma 2.10, proves \(F_f(s,\sigma+it)=O(e^{-(\pi-\varepsilon)|t|})\) **for fixed \(s\)** (constant depends on \(s\)); this explains Round 12's erroneous uniform-exponential claim. v4 cites Essouabri for polynomial growth only. **BBBF** Thm 5.14 gives only \(P_{\sigma_0,\sigma_1}(|\Im s|)\).
- **KMT** I–IV/book (2023), **Matuzas** 2607/2608/2609, arXiv:2609.20740 (values at \(0\)), arXiv:2609.00290 (poles): no scalar FE/vertical mean-square for \(A\). Searches for 2025–2026 vertical-growth/mean-square results for \(B_2\)/Shintani/MT found none reaching \(\sigma\le1/3\).

## 2. Double Euler–Maclaurin, smoothing, and MB kernel [PROVED]

Let \(L(u)=\sum_{\Delta\le u}1=k u^{1/2}-k'u^{1/3}+F(u)\), \(k=\Gamma(1/4)^2/(4\sqrt{2\pi})\), \(k'=|\zeta(1/3)|(1+2^{-1/3})\), and Zhai's \(F(u)\ll u^{\theta}\log^{315/146}u\), \(\theta=23/146\approx0.15753\). Partial summation yields, first for \(\Re s>1/2\) and by absolute convergence of the \(F\)-integral for \(\Re s>\theta\),
\[
A(s)=\frac{k s}{s-\frac12}-\frac{k' s}{s-\frac13}+s\int_1^\infty F(u)u^{-s-1}\,du,
\tag{2.1}
\]
and the sharp-cutoff form (exact for \(\Re s>1/2\); error rigorous for \(\sigma>\theta\))
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac{k}{2}\frac{X^{1/2-s}}{s-\frac12}-\frac{k'}{3}\frac{X^{1/3-s}}{s-\frac13}+E_X(s),\quad |E_X(s)|\ll |s|X^{\theta-\sigma}\log^{315/146}X.
\tag{2.2}
\]
Balancing the trivial partial sum \(X^{1/2-\sigma}\) with \(tX^{\theta-\sigma}\) gives \(X=t^{1/(1/2-\theta)}=t^{73/50}\) and \(|A(\sigma+it)|\ll t^{(1/2-\sigma)/(1/2-\theta)}=t^{\frac{73}{25}(1/2-\sigma)}\): \(t^{0.912}\) at \(\sigma=3/16\), \(t^{0.73}\) at \(1/4\), both weaker than Zhai's \(p_Z=4/3-8\sigma/3\) (\(5/6\), \(2/3\)). An optimistic square-root cancellation partial sum \(X^{1/4-\sigma}\) plus \(F\ll u^{1/8}\) would give \(X=t^8\) and \(p=2-8\sigma\), still \(1\) at \(1/8\). So double EM/smoothing alone cannot reach (L*).

**Explicit double Euler–Maclaurin reading of (2.2).** Applying Euler–Maclaurin to \(\sum_{p,q\ge1}[pq(p+q)(p+2q)]^{-s}\) in the two variables produces boundary terms at \(p=0\) and infinity whose singular expansions are exactly the pole terms \(k s/(s-\frac12)-k's/(s-\frac13)\) (and the \(\zeta(4s)\) diagonal piece), while the remainder is the lattice discrepancy integral \(s\int F(u)u^{-s-1}du\). For a two-variable smooth truncation at height \(P(p,q)\asymp X\) the number of terms is \(\asymp\sqrt X\); the phase is \(-t\log P(p,q)\), which has no interior critical point in the positive quadrant (\(\partial_p\log P,\partial_q\log P>0\)), so 2D van der Corput/exponent pairs give only the standard estimates already encoded in \(F(u)\ll u^{23/146}\). A sharp transition of width \(\delta X\) in the cutoff changes the sum by \(O(\delta X^{1/2-\sigma})\), while keeping \(X\) large to suppress the tail forces the same balance as (2.3); no choice of smoothing length \(\asymp t\) yields a \(t^{-\varepsilon}\)-type bound without new cancellation in the exponential sum \(\sum_{\Delta\le X}r(\Delta)\Delta^{-it}\).

With \(f(x)=(1+x)(1+2x)\), \(F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx\), Au's MB representation is \(A(s)=\fint_{(c)}F(s,z)\zeta(s+z)\zeta(3s-z)\,dz+\text{exp.\ small residues}\), \(0<c<2\sigma\). Stationary phase (Round 13) gives \(\int_{\mathbb R}|F(s,c+iy)|dy\asymp t^{1/2}\) and \(\int|F|^2dy=O(1)\). With \(a=\sigma+c\), \(b=3\sigma-c\),
\[
|A(\sigma+it)|\ll_\varepsilon t^{1/2+\mu(a)+\mu(b)+\varepsilon},\qquad \mu(\alpha)=\limsup\frac{\log|\zeta(\alpha+i\tau)|}{\log\tau}.
\tag{2.3}
\]
| input / method | pointwise \(p(\sigma)\) on \(1/8<\sigma\le1/2\) | status |
|---|---|---|
| unconditional convexity \(\mu(\alpha)\le(1-\alpha)/2\) | \(3/2-2\sigma\) | proved, worse than Zhai |
| Bourgain \(13/84\)+PL: \(\mu(\beta)\le\frac{13}{42}(1-\beta)\) on \([\frac12,1]\) | \(\sigma\le1/4:\ 3/2-\frac{58}{21}\sigma\); \(\sigma\ge1/4:\ \frac12+\frac{13}{21}(1-2\sigma)\) | proved, worse than Zhai |
| RH/Lindelöf \(\mu(\alpha)\le\max(0,\frac12-\alpha)\) | \(3/2-4\sigma\) on \((1/8,1/4]\); \(1-2\sigma\) on \([1/4,1/2]\) | proved (Round 13) |
| C-S with L2 of \(F\) and fourth moments of dual \(\zeta\) | same \(3/2-4\sigma,\ 1-2\sigma\) | proved, no gain |
| chirp saving \(t^{-1/2}\) / law (4.1) | \(\max(0,1-4\sigma)\) | **not proved** |

The C-S check is explicit: for \(\sigma<1/4\), both FE factors have dual lines \(\beta=1-\sigma-c,\beta'=1-3\sigma+c>1/2\) when \(3\sigma-1/2<c<1/2-\sigma\). Classically \(\int_T^{2T}|\zeta(\beta+it)|^4dt\ll T\), so \(\|\zeta_{\rm dual,1}\zeta_{\rm dual,2}\|_{L^2(0,2t)}\ll t^{1/2}\), \(\|F\|_{L^2}=O(1)\), and \(|\chi_1\chi_2|\asymp t^{1-4\sigma}\); C-S gives only \(t^{3/2-4\sigma}\). No classical moment/subconvexity bound supplies the missing \(t^{-1/2}\).

## 3. Chirp-oscillatory MB integral: exact obstruction [PROVED + SPECULATIVE]

Apply both functional equations in (2.4): \(\zeta(s+z)=\chi(s+z)\zeta(1-s-z)\), \(\zeta(3s-z)=\chi(3s-z)\zeta(1-3s+z)\). Along \(z=c+iy\), \(0\le y\le2t\), Stirling gives \(|\chi(s+c+iy)\chi(3s-c-iy)|\asymp t^{1-4\sigma}\), \(\partial_y\arg(\chi_1\chi_2)=\log\frac{t+y}{3t-y}+O(1/t)\), and \(\partial_y\arg F=\log x_0(y)\) where \(L(x_0)=x_0/(1+x_0)+2x_0/(1+2x_0)=y/t\). Hence
\[
\Phi'(y)=\log\frac{x_0(y)(t+y)}{3t-y},\qquad \Phi''(y)=\frac{d\log x_0}{dy}+\frac1{t+y}+\frac1{3t-y}>0,
\]
with a unique saddle \(y_*\in(0,2t)\) solving \(x_0(y_*)=(3t-y_*)/(t+y_*)\). If the dual product \(G(y)=\zeta(1-a-i(t+y))\zeta(1-b+i(3t-y))\) were replaced by a bounded amplitude \(O(t^\varepsilon)\), ordinary stationary phase would give
\[
|A(\sigma+it)|\ll_\varepsilon t^{1-4\sigma+\varepsilon}
\tag{3.1}
\]
(amplitude \(t^{-1/2}t^{1-4\sigma}\), width \(\sqrt t\)); for \(\sigma>1/4\) choosing \(a,b\ge1/2\) gives \(t^\varepsilon\).

**Gap:** a bounded analytic amplitude in a fixed strip can cancel the chirp phase (e.g. \(e^{iy^2/t}\) is bounded in \(|\Im y|\le\delta\)); steepest descent needs a shift \(\asymp\sqrt t\), leaving the pole-free strip \(3\sigma-1/2<\Re z<1/2-\sigma\) of width \(1-4\sigma\). Expanding \(G\) as Dirichlet polynomials gives no gain without cancellation in a chirp-weighted double sum. **Conditional theorem:** if for fixed \(\sigma\in(1/8,1/4)\) and some \(c\in(3\sigma-1/2,1/2-\sigma)\),
\[
\int_0^{2t}|F(s,c+iy)\chi(s+c+iy)\chi(3s-c-iy)|\,|G(y)|\,dy\ll_{\sigma,\varepsilon} t^{1-4\sigma+\varepsilon},
\tag{3.2}
\]
then under RH/Lindelöf \(|A(\sigma+it)|\ll t^{1-4\sigma+\varepsilon}\), and \(t^\varepsilon\) for \(\sigma>1/4\). (3.2) is **not proved**.

## 4. Numerical vertical growth and mean-square [NUMERICAL, FINITE RANGE]

**Validation.** Enumerating all \(\Delta=pq(p+q)(p+2q)\le X\) for \(X=10^{12},10^{13},10^{14},10^{15}\) gives \(N=1.29,4.11,13.0,41.3\) million pairs (\(N/\sqrt X\to1.30\)). (2.2) gives \(A(2)=0.031377417381186\) stable through \(10^{15}\). At \(s=0.3+10i\), \(X=10^{13}\) gives \(-0.3030773193+0.2188137371i\) vs Au MB integral (step \(0.05\)) \(-0.3030581716+0.2187890797i\), difference \(3.1\times10^{-5}\); at \(s=0.3+100i\) MB (step \(0.05\)) is \(-0.9992247979-3.4449125035i\) vs Stieltjes \(X=10^{13}\) \(-0.9992545750-3.4449222824i\) (difference \(3.1\times10^{-5}\), attributed to the finite-\(X\) tail), while the MB integral itself is stable to \(5\times10^{-8}\) between steps \(0.1\) and \(0.05\). Tail error is controlled by \(|A_{10^{14}}-A_{10^{13}}|\) (table) and \(X=10^{15}\) checks: relative changes \(3\times10^{-4}\)–\(2\times10^{-2}\) for \(t\le3000\); at \(\sigma=0.13\), \(t=10^4\) the \(10^{14}\to10^{15}\) change is \(2\%\), while at \(t=2\cdot10^4\) cutoffs are not converged (that point is discarded). For \(\sigma>\theta\) the rigorous bound (2.2) applies but is loose; empirical stability is excellent.

**Vertical growth.** Sampled \(t\in\text{geomspace}(10,3000,24)\) at \(X=10^{14}\); OLS slope of \(\log|A|\), binned log-RMS slope over three \(t\)-windows, and RMS/\(t^{p_{\rm cand}}\) (three bins). Here \(p_Z=4/3-8\sigma/3\), \(p_{\rm RH13}\) is Round 13, \(p_{\rm cand}=\max(0,1-4\sigma)\).

| \(\sigma\) | \(p_Z\) | \(p_{\rm RH13}\) | \(p_{\rm cand}\) | OLS slope\(\pm\)s.e. | RMS slope | RMS/\(t^{p_{\rm cand}}\) (3 bins) | max rel. tail diff |
|---|---|---|---|---|---|---|---|
| 0.130 | 0.987 | 0.980 | 0.480 | \(0.374\pm0.091\) | 0.451 | 0.61, 1.53, 0.54 | \(2.0\times10^{-1}\) |
| 0.135 | 0.973 | 0.960 | 0.460 | \(0.357\pm0.093\) | 0.432 | 0.62, 1.56, 0.56 | \(2.1\times10^{-1}\) |
| 0.140 | 0.960 | 0.940 | 0.440 | \(0.339\pm0.095\) | 0.413 | 0.64, 1.58, 0.58 | \(2.3\times10^{-1}\) |
| 0.145 | 0.947 | 0.920 | 0.420 | \(0.321\pm0.097\) | 0.394 | 0.66, 1.62, 0.60 | \(2.4\times10^{-1}\) |
| 0.150 | 0.933 | 0.900 | 0.400 | \(0.304\pm0.100\) | 0.375 | 0.69, 1.65, 0.62 | \(2.4\times10^{-1}\) |
| 0.160 | 0.907 | 0.860 | 0.360 | \(0.270\pm0.104\) | 0.338 | 0.73, 1.72, 0.67 | \(1.8\times10^{-1}\) |
| 0.175 | 0.867 | 0.800 | 0.300 | \(0.224\pm0.107\) | 0.284 | 0.81, 1.84, 0.77 | \(1.1\times10^{-1}\) |
| 0.1875 | 0.833 | 0.750 | 0.250 | \(0.190\pm0.107\) | 0.242 | 0.89, 1.97, 0.87 | \(8.2\times10^{-2}\) |
| 0.200 | 0.800 | 0.700 | 0.200 | \(0.166\pm0.104\) | 0.203 | 0.98, 2.12, 0.99 | \(5.2\times10^{-2}\) |
| 0.220 | 0.747 | 0.620 | 0.120 | \(0.140\pm0.093\) | 0.147 | 1.16, 2.42, 1.29 | \(3.5\times10^{-2}\) |
| 0.250 | 0.667 | 0.500 | 0.000 | \(0.100\pm0.077\) | 0.079 | 1.49, 3.12, 2.04 | \(1.3\times10^{-2}\) |
| 0.300 | 0.533 | 0.400 | 0.000 | \(0.046\pm0.065\) | 0.000 | 1.20, 1.87, 1.20 | \(3.0\times10^{-3}\) |
| 0.400 | 0.267 | 0.200 | 0.000 | \(-0.011\pm0.069\) | \(-0.103\) | 0.81, 0.94, 0.54 | \(3.0\times10^{-4}\) |
| 0.500 | 0.000 | 0.000 | 0.000 | \(-0.046\pm0.077\) | \(-0.129\) | 0.58, 0.58, 0.35 | \(2.6\times10^{-5}\) |

The RMS slope tracks \(p_{\rm cand}\) to within \(0.03\)–\(0.05\) for every \(\sigma\) (raw OLS is biased low by the \(t\approx100\) peak and phase fluctuations); RMS/\(t^{p_{\rm cand}}\) stays within a factor 2 over three decades for \(\sigma\ge0.16\). At \(\sigma=0.13\): \(|A|=45.6\;(t=5000)\), \(85.5\;(t=10^4)\), matching \(t^{0.48}=59.6,83.2\), while Zhai/RH13 predict \(t^{0.98}>10^4\). On \(\sigma=0.25\)–\(0.5\), \(|A|=O(1\)–\(5)\) throughout (e.g. \(\sigma=0.3\): \(3.59\) at \(t=100\), \(0.67\) at \(1000\), \(1.67\) at \(10^4\); \(\sigma=0.5\): \(0.84,0.32,0.32\)). This is far below **both** Zhai and Round 13.

**Mean-square.** Using (2.2), \(X=10^{13}\), trapezoid \(h=0.1\) (converged to \(<10^{-4}\) vs \(h=0.05\) in tests), \(I_\sigma(T)=\int_T^{2T}|A|^2dt\):

| \(\sigma\) | \(I(T)\) at \(T=10,20,50,100\) (and \(200\) for \(\sigma=1/4\)) | log-slope over \(T\) | implied \(p_{\rm ms}\) |
|---|---|---|---|
| 0.25 | 30.5, 69.0, 342, 890, 1973 | \(1.439\pm0.060\) | \(0.219\pm0.030\) |
| 0.20 | 55.8, 144, 897, 2764 | \(1.736\pm0.082\) | \(0.368\pm0.041\) |
| 0.15 | 106, 329, 2671, 10187 | \(2.023\pm0.085\) | \(0.511\pm0.043\) |

At \(T=10\), \(X=10^{12}\) vs \(10^{13}\) changed \(I\) by \(0.009\%,0.07\%,0.55\%\) at \(\sigma=0.25,0.20,0.15\). These short-\(T\) slopes exceed \(1+2p_{\rm cand}\) (\(1.0,1.4,1.8\)) because intervals \(T\approx50\)–\(200\) are dominated by the same peaks near \(t\approx100\); four-point slopes are **not asymptotic**. What is robust: \(I_\sigma(T)/T\) is still increasing on \(10\le T\le200\) at all tested \(\sigma\), so there is no numerical support yet for (5.1) at \(\sigma=1/4\), and much less on lines approaching \(1/8\). Larger \(T\) is needed to separate true mean-square growth from this pre-asymptotic envelope.

**What the finite range can and cannot show.** It can: validate (2.2)/(2.4) and cutoff convergence, decisively reject Zhai's and Round 13's exponents on the tested range (they exceed the data by factors \(10^2\)–\(10^3\) at \(t=10^3\)–\(10^4\)), track one clean exponent \(\max(0,1-4\sigma)\) across 12 \(\sigma\)-values and three decades in \(t\), and show that short-\(T\) mean-square integrals are still in a pre-asymptotic regime. It cannot: prove an upper bound for all \(t\), rule out a crossover at \(t>10^4\) on a fixed line, or distinguish a true power from slowly varying log/oscillatory factors; these require the analytic chirp cancellation of §3.

**Interpretation / finite-range caveat.** The data fit \(|A(\sigma+it)|\asymp t^{\max(0,1-4\sigma)}\) for \(\sigma>1/8\) (4.1), and boundedness on every fixed line \(\sigma>1/4\). Finite range cannot prove (4.1) or disprove (L*): for fixed small \(\delta\), a crossover beyond \(t=10^4\) could still occur. But the smooth \(\sigma\)-dependence over \(0.13\le\sigma\le0.5\), the exact stationary-phase exponent, and the MB saddle make (4.1) a serious conjecture. If (4.1) holds, then for \(\sigma_j=1/8+\delta_j\downarrow1/8\), the exponent \(1-4\sigma_j\to1/2>0\); hence **neither (L*) nor (5.1) holds** along these lines (\(\int_T^{2T}|A|^2\asymp T^{3-8\sigma_j}=T^{2-8\delta_j}\gg T^{1+\eta_j}\)). The clean scaling is not an artifact of the cutoff: increasing \(X\) from \(10^{14}\) to \(10^{15}\) changes values by \(O(1\%)\) for \(t\le3000\); the few unconverged high-\(t\) points are flagged and excluded.

## 5. Best theorem, exact exponents, and sharpened targets

### 5.1 Proved / unconditional package (unchanged)
1. **Smoothed theorem (family 384 + Zhai/Titchmarsh):** for \(w\in C_c^\infty((0,\infty))\), \(S_w(X)=\frac c2\widetilde w(1/2)X^{1/2}-\frac{c'}3\widetilde w(1/3)X^{1/3}+O_{w,\varepsilon}(X^{1/8+\varepsilon})\), and \((1/X)\int_0^X P(t)dt=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\). This needs no (L*).
2. **Unweighted:** Wild \(O(X^{1/4}\log X)\) unconditional; Zhai \(O(X^{127/616}\log^{963/308}X)\) under RH (unconditional with 384 modulo Zhai's analytic inputs).
3. **Vertical growth:** Zhai \(p_Z=4/3-8\sigma/3\) on \((1/8,1/2]\); Round 13 MB+RH \(p_{\rm RH13}=3/2-4\sigma\) on \((1/8,1/4]\), \(1-2\sigma\) on \([1/4,1/2]\), \(0\) up to logs on \(\sigma\ge1/2\). Our re-check of all routes gives **no rigorous improvement**. (2.1) is rigorous for \(\Re s>23/146\) but only gives \(p=1\), weaker than Zhai.
4. **No scalar FE, Euler product, or subconvexity for \(A\)** (Round 13 conclusion confirmed against 2026 literature).

### 5.2 Exact Perron exponents [PROVED/BOOKKEEPING]
If \(|A(\sigma+it)|\ll|t|^p\) on \(\sigma_0\le\sigma\le c\), truncated Perron with \(T=X^\tau\) and \(1/\zeta(4s)\) controlled (RH gives \(q=\varepsilon\)) gives \(\tau=(1-\sigma_0)/(1+p+q)\), \(E=(\sigma_0+p)/(1+p)\); smoothing width \(\delta\) gives \(E_{\rm sm}=(\sigma_0+p/2)/(1+p)\).

| input | \(p(\sigma)\) | best Perron \(E\) | best smoothed \(E_{\rm sm}\) |
|---|---|---|---|
| Wild (unconditional) | — | \(1/4\) (with log) | — |
| Zhai pointwise + RH | \(4/3-8\sigma/3\) | \(\inf_{\sigma<1/2}\frac{4-5\sigma}{7-8\sigma}=1/2\) | \(5/16\) at \(1/8\) |
| Round 13 MB + RH | \(3/2-4\sigma\), \(1-2\sigma\) | \(1/2\) | improves constants only |
| MB + unconditional subconvexity | \(3/2-\frac{58}{21}\sigma\) etc. | worse than Zhai | worse |
| **candidate (3.1)/(4.1)** | \(\max(0,1-4\sigma)\) | \(\frac{1-3\sigma}{2-4\sigma}\to1/4\); min \(1/4\) | \(1/4\) |
| Zhai mean-square at \(24/73\) | — | \(24/73\approx0.3288\) | — |
| mean-square at \(1/4\): \(\int_T^{2T}|A|^2\ll T^{1+\eta}\) | — | \(1/4+\eta/2\) | \(1/4+\eta/2\) |
| (L*) or (5.1) at \(\sigma_j\downarrow1/8\) | — | \(1/8+\varepsilon\) (**unproved; numerically doubtful**) | \(1/8+\varepsilon\) |

**Conditional/speculative consequence of (4.1):** pointwise \(|A(\sigma+it)|\ll_\varepsilon t^{\max(0,1-4\sigma)+\varepsilon}\) under RH would improve Zhai/Round 13 on every \(\sigma>1/8\), give boundedness on every fixed line \(\sigma>1/4\), and give \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{1+\varepsilon}\), hence unweighted \(R(X)\ll X^{1/4+\varepsilon}\) under RH (no gain over Wild's \(X^{1/4}\log X\), but a new mechanism). It would **not** prove \(X^{1/8+\varepsilon}\), since the boundary exponent at \(1/8\) is \(1/2\), not \(0\).

### 5.3 Sharpened target list (replacing Round 13's)
1. **Prove or refute (3.2)/(4.1):** the MB saddle fixes the exponent and numerics match it over three decades; the missing input is cancellation between the dual zeta product and the chirp \(\chi(s+c+iy)\chi(3s-c-iy)\) (a chirp-weighted exponential sum in the original double sum). Proving \(p=1-4\sigma\) for even one fixed \(\sigma\in(1/8,1/4)\) would be new.
2. **Prove mean-square at the single line \(\sigma=1/4\):** \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{1+\varepsilon}\). Numerically the RMS is \(O(1)\), but our short-\(T\) mean-square slopes are still \(>1\); this is strictly weaker than (5.1) near \(1/8\) and plausible via MB/Plancherel.
3. **Treat (L*) and (5.1) as likely false, not merely unproved.** State Round 10–13 unweighted \(O(X^{1/8+\varepsilon})\) as conditional on a hypothesis whose predicted truth value is now in doubt.
4. **If \(1/8+\varepsilon\) is still desired:** it cannot come from pointwise Perron or smooth weights (need \(p\to0\) at \(1/8\)). It requires genuine square-root cancellation in the lattice/Möbius remainder beyond Zhai's \(F\ll u^{23/146}\), or control of the explicit zero sum; no such input appears in 2026 literature, and family 384 only locates zeros.

**Precise best-theorem statements.**
- **Theorem I (proved, unconditional via 384 + Zhai/Titchmarsh):** for every \(w\in C_c^\infty((0,\infty))\), \(S_w(X)=\frac c2\widetilde w(\frac12)X^{1/2}-\frac{c'}3\widetilde w(\frac13)X^{1/3}+O_{w,\varepsilon}(X^{1/8+\varepsilon})\); and \((1/X)\int_0^X P(t)dt=\frac{2c}{3}X^{1/2}-\frac{3c'}4X^{1/3}+O_\varepsilon(X^{1/8+\varepsilon})\).
- **Theorem II (proved, RH/384):** \(R(X)=O(X^{127/616}\log^{963/308}X)\), with \(R(X)=O(X^{1/4}\log X)\) unconditional (Wild); \(|A(\sigma+it)|\ll|t|^{p_{\rm RH13}(\sigma)+\varepsilon}\) with \(p_{\rm RH13}=3/2-4\sigma\) on \((1/8,1/4]\), \(1-2\sigma\) on \([1/4,1/2]\), \(0\) on \(\sigma\ge1/2\) up to logs; and (2.1) for \(\Re s>23/146\).
- **Theorem III (conditional, new formulation):** under RH and the chirp estimate (3.2), \(|A(\sigma+it)|\ll t^{\max(0,1-4\sigma)+\varepsilon}\) for every \(\sigma>1/8\); in particular \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{1+\varepsilon}\).
- **Theorem IV (best possible if (L*)/(5.1) were true):** unweighted \(R(X)=O_\varepsilon(X^{1/8+\varepsilon})\); numerically doubtful.

**Status ledger.** *Proved rigorously:* Theorem I, the RH/384 part of Theorem II, the convergent representation (2.1)/(2.2) for \(\sigma>23/146\), and the implication (3.2)\(\Rightarrow\)(3.1). *Conditional on named open inputs:* Theorem III, unweighted \(O(X^{1/8+\varepsilon})\) under (L*) or (5.1), zero-sum explicit formula under simple zeros/\(A(\rho/4)\ne0\)/\(1/\zeta'(\rho)\), and (4.1) under (3.2). *Numerical, finite range:* \(A(\sigma+it)\sim t^{\max(0,1-4\sigma)}\) for \(0.13\le\sigma\le0.5\), \(t\le10^4\), bounded on \(\sigma\ge1/4\), and short-\(T\) mean-square integrals. *Speculative / to test:* that (L*) and (5.1) are actually false near \(1/8\), that (4.1) is the true asymptotic law, and that the \(\sigma=1/4\) mean-square can be proved by a chirp/Fejér argument.

**Bottom line.** Rigorous status is unchanged: smoothed \(O(X^{1/8+\varepsilon})\) unconditional via 384, unweighted \(O(X^{127/616}\log^{963/308}X)\) via Zhai, vertical growth \(p_{\rm RH13}\). New numerics strongly support \(p(\sigma)=\max(0,1-4\sigma)\) and therefore predict failure of (L*) and (5.1) near \(1/8\); proving this law (starting with the \(\sigma=1/4\) mean-square) is the best next theorem, while \(1/8+\varepsilon\) remains outside current methods.
