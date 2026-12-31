# Round 16 — Mean-square and boundedness at \(\Re s=1/4\) for \(A(s)=\xi_{B_2}(s)\)

**Date:** 2026-12-30. **Read:** `round15/growth-3.md`, `round14/growth-2.md`, `round13/growth-attack.md`, `round11/close-the-gap.md`, `round10/witten-contour-proof.md`, `round13/erh-384-check.md`, `round15/SUMMARY.md`.
**Scripts/outputs:** `experiments/pythagorean_zeta_round16_meansquare.py` \(\to\) `experiments/output_round16_meansquare.txt`. Family 384 is kernel-checked, so RH/Dedekind ERH are quoted unconditionally (“RH” below means this verified theorem). Numerical statements are finite-range.

## 0. Verdict
1. **The target (MS\_14) \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\) is not proved.** No unweighted exponent beyond Zhai's \(127/616\) is obtained. The missing input is isolated as a **signed additive-energy/off-diagonal estimate** (OD-T) for \(\Delta_{n,m}=nm(m+n)(m+2n)\), plus control of three complementary balanced-AFE terms (§3–4).
2. **Exact Perron consequence [PROVED].** Under RH and the polynomial strip bound, if \(\int_1^X|A(\sigma_0+it)|^2dt\ll X^{p+\varepsilon}\) with \(\sigma_0\ge1/4,\ p\ge1\), truncated Perron gives
   \[
   P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon\!\left(X^{(p-1+2\sigma_0)/(p+1)+\varepsilon}\right).
   \tag{T1}
   \]
   At \(\sigma_0=1/4\): \(p=1+\varepsilon\) (or any \(T\log^C T\) bound) gives \(O_\varepsilon(X^{1/4+\varepsilon})\); \(p=2\) gives \(O(X^{1/2+\varepsilon})\). The \(X^{1/4+\varepsilon}\) milestone only removes the logarithm from Wild's \(X^{1/4}\log X\) and is weaker than Zhai's \(127/616\), but is the natural realistic target below (L*).
3. **Rigorous weighted mean-square identity [PROVED].** With \(F(u)=L(u)-ku^{1/2}+k'u^{1/3}\) and \(G(v)=F(e^v)e^{-v/4}\), \(\int_{\mathbb R}|A(1/4+it)-R(t)|^2(1/4+t^2)^{-1}dt=2\pi\int_0^\infty|G(v)|^2dv<\infty\), \(R(t)=O(1)\). This gives only \(I(T)=o(T^2)\).
4. **Numerics (NUFFT, \(T\le1.4\times10^4\), \(X\le10^{17}\)).** Window integrals at \(\sigma=1/4\) are reliable to \(T=10^4\) (drift \(<0.6\%\) at \(T=1.1\times10^4\), \(<10^{-4}\) for \(T\le9000\)). Cumulative fits favor \(I(T)=A T\log T+B T+o(T)\) with \(A\approx2.91\), \(B\approx-5.0\) in window form (cumulative \(F(T)=2.91T\log T-9.0T\)); \(T\log^2T\) fits require a negative leading coefficient on large ranges \([500,10^4]\)–\([2000,12000]\). Data thus favor \(T\log T\) over pure \(T\log^2T\) while remaining consistent with (MS\_14). For \(\sigma=0.3,0.375,0.4,0.5\), \(I(T)\approx c(\sigma)T\) (bounded mean square); at \(\sigma=0.2\) it grows faster. Transition at \(\sigma=1/4\).
5. **Analog models.** For \(Z_{E8}^{\rm all}(s)=240\zeta(s)\zeta(s-3)\), \(\int_T^{2T}|Z_{E8}^{\rm all}(1/4+it)|^2dt\sim C_{E8}T^8\), \(C_{E8}=240^2\frac{255}{8(2\pi)^7}\zeta(3/2)\zeta(15/2)\zeta(9/2)^2/\zeta(9)=13.8537\ldots\). The primitive quotient has poles at \(\rho/2\) on \(\Re s=1/4\); a cusp-form quotient has mean square \(\asymp T^{3/2+o(1)}\) and poles on \(\Re s=1/4\). Neither is viable; the \(1/2+1/2\) balance of the two MB zeta factors is special to \(B_2\) (and \(A_2\)).

## 1. Exact Perron form of the mean-square barrier [PROVED]
Let \(Z_\Delta(s)=A(s)/[(1+2^{-2s})\zeta(4s)]=\sum_{n\ge1}a_nn^{-s}\), \(a_n\ge0\), \(a_n\ll_\varepsilon n^\varepsilon\). By 384/RH the zeros of \(\zeta(4s)\) in the strip lie on \(\Re s=1/8\), so for \(\sigma_0>1/8\), \(|Z_\Delta(\sigma_0+it)|\ll_{\sigma_0,\varepsilon}(1+|t|)^\varepsilon|A(\sigma_0+it)|\) (the factor \((1+2^{-2s})^{-1}\) is bounded and nonzero on \(\Re s>1/8\)).

**Lemma 1.** If (MS\(p\)): \(\int_1^X|A(\sigma_0+it)|^2dt\ll X^{p+\varepsilon}\) holds with \(p\ge1\), then \(\int_1^T|A(\sigma_0+it)|/t\,dt\ll_\varepsilon T^{(p-1)/2+\varepsilon}\). *Proof:* dyadic split and Cauchy–Schwarz: on \([2^j,2^{j+1}]\), \(\int|A|/t\le(\int|A|^2)^{1/2}(\int t^{-2})^{1/2}\ll2^{j(p-1+\varepsilon)/2}\); geometric sum dominated by the last term (log at \(p=1\)).

**Theorem 1.** Under RH, \(\sigma_0\in[1/4,1/2)\), \(p\ge1\), and (MS\(p\)), (T1) holds with \(E=(p-1+2\sigma_0)/(p+1)\). *Proof:* truncated Perron at \(c=1/2+\delta\), \(T=X^\tau\) gives \(P(X)=\frac1{2\pi i}\int_{c-iT}^{c+iT}Z_\Delta(s)X^s/s\,ds+O(X^{1+\varepsilon}/T)\). Shift to \(\sigma_0\); under RH only \(s=1/2,1/3\) are crossed, giving \(cX^{1/2}-c'X^{1/3}\). The vertical side is \(\ll X^{\sigma_0}T^{(p-1)/2+\varepsilon}\) by Lemma 1 and the zero-free inverse bound; balancing \(1-\tau=\sigma_0+\tau(p-1)/2\) gives \(\tau=2(1-\sigma_0)/(p+1)\) and \(E=1-\tau\). Horizontal sides use the RH pointwise bound \(p_{\rm RH}(\sigma)\le1/2\) on \([\sigma_0,1/2]\) (Round 13), giving \(X^{c-(1-p_{\rm RH})\tau+o(1)}<X^E\) for \(\delta\) small; near-Perron is \(X^{1-\tau}=X^E\). \(\square\)

| \(\sigma_0\) | \(p\) | \(E\) in (T1) |
|---|---|---|
| \(1/4\) | \(1+\varepsilon\) (target) | \(1/4+\varepsilon\) |
| \(1/4\) | \(5/4\) | \(1/3\) |
| \(1/4\) | \(3/2\) | \(2/5\) |
| \(1/4\) | \(2\) (pointwise \(t^{1/2}\)) | \(1/2\) |
| \(1/4\) | \(211/119\) (Hardy convexity) | \(0.459\) |
| \(>1/4\) | \(1+\varepsilon\) | \(\sigma_0\) (worse than Wild's \(1/4\) unless \(\sigma_0\le1/4\)) |

Only mean square on or below \(\sigma_0=1/4\) helps. Known rigorously: Zhai \(\lambda(24/73)=1\); \(\lambda(\sigma)\le2p_{\rm RH}+1\); Hardy convexity \(\lambda(1/4)\le211/119\approx1.773\); pointwise gives \(\lambda(1/4)\le2\). No rigorous lower bound \(\lambda(1/4)>1\) is known; numerical \(T\log T\) suggests \(\lambda(1/4)=1\) with log.

## 2. Rigorous weighted Plancherel identity and its limitation [PROVED]
For \(\Re s>23/146\), (Round 14 (2.1)) \(A(s)=ks/(s-1/2)-k's/(s-1/3)+s\int_1^\infty F(u)u^{-s-1}du\), with \(k=\Gamma(1/4)^2/(4\sqrt{2\pi})=1.311028777\), \(k'=|\zeta(1/3)|(1+2^{-1/3})=1.745916789\), and \(F(u)\ll u^{23/146}\log^{315/146}u\). At \(s=1/4+it\), \(A(1/4+it)-R(t)=(1/4+it)\widehat G(t)\), \(\widehat G(t)=\int_0^\infty G(v)e^{-itv}dv\), \(G(v)=F(e^v)e^{-v/4}\), \(R(t)=O(1)\). Since \(G(v)\ll e^{-(13/146-\varepsilon)v}\in L^1\cap L^2\), Plancherel gives
\[
\int_{\mathbb R}\frac{|A(1/4+it)-R(t)|^2}{1/4+t^2}dt=2\pi\int_0^\infty|G(v)|^2dv=2\pi\int_1^\infty|F(u)|^2u^{-3/2}du<\infty.
\tag{T2}
\]
Thus \(\int_{|t|\ge T}|A|^2(1+t^2)^{-1}dt\to0\) and \(I(T)=o(T^2)\); no rate. To reach (MS\_14) one needs quantitative high-frequency control of \(G\), not just \(G\in L^2\). \(G\) has jumps \(r(\Delta)\Delta^{-1/4}\) at \(v=\log\Delta\); its distributional derivative has atomic squared mass up to \(X\) growing like \(\sum_{\Delta\le X}r(\Delta)^2\Delta^{-1/2}\asymp(k/2)\log X\), so a direct \(H^1\) estimate is impossible. The unweighted mean square is governed by the \(T\)-scale additive energy of \(\{\log\Delta:\Delta\lesssim T^2\}\).

## 3. Balanced Mellin–Barnes contour: CS, AFE, missing off-diagonal estimate
Au/BBBF: \(A(s)=\frac1{2\pi}\int_{\mathbb R}F(s,c+iy)\zeta(s+c+iy)\zeta(3s-c-iy)dy+R_{\rm res}(s)\), \(0<c<2\sigma\), \(F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx\), \(f=(1+x)(1+2x)\), \(R_{\rm res}\) exponentially small. At \(\sigma=1/4\) **choose \(c=1/4\)**: both zeta factors lie on \(\Re=1/2\),
\[
A(1/4+it)=\frac1{2\pi}\int_0^{2t}F(1/4+it,1/4+iy)\zeta(1/2+i(t+y))\zeta(1/2+i(3t-y))dy+O(e^{-\pi t/2}).
\tag{3.1}
\]
This is the unique known balanced choice (real parts sum to \(1\)).

**(a) Cauchy–Schwarz loses a power of \(t\).** Stationary phase gives \(\int|F|dy\asymp t^{1/2}\) and for \(c=1/4\), \(\int|F|^2dy\asymp t^{1/4}\). CS gives \(|A|^2\le(\int|F|^2)(\int|\zeta(1/2+i(t+y))\zeta(1/2+i(3t-y))|^2dy)\ll t^{1/4}\cdot t\log^4t\), hence \(I(T)\ll T^{9/4}\log^4T\), worse than the trivial pointwise \(T^2\). The optimized flat CS gives only \(T^2\). The true integral has oscillatory cancellation in \(y\), discarded by CS.

**(b) Balanced smooth AFE.** Using the smooth approximate functional equation for \(\zeta(1/2+iu)\) with lengths \(u^{1/2\pm\eta}\) (errors \(O(u^{-N})\)) in (3.1) yields four double sums over \(n,m\le T^{1/2+\eta}\). The “\(\zeta\cdot\zeta\)” term, via \(\frac1{2\pi}\int F(s,c+iy)X^{-iy}dy=X^cf(X)^{-s}\) with \(X=n/m\), is exactly
\[
P_{T,\eta}(t)=\sum_{n,m\le T^{1/2+\eta}}\alpha_{n,m}(t)[nm(m+n)(m+2n)]^{-1/4}e^{-it\log(nm(m+n)(m+2n))},
\tag{3.2}
\]
smooth weights of bounded variation, \(\alpha=1+O(\eta)\) in the bulk. The three terms with one or two \(\chi\)-factors have phases \(\arg\chi(u),\arg\chi(v)\), whose \(y\)-derivatives are \(\mp\log(u/2\pi)\) by Stirling; combined with the kernel they have additional stationary points and give dual double sums of the same length scale. None can be dropped.

**(c) Diagonal and actual value.** For (3.2) the diagonal mean square over a window of length \(T\) is \(T\sum_{n,m}|\alpha|^2\Delta^{-1/2}\sim T\sum_{\Delta\le cT^{2+4\eta}}r(\Delta)^2\Delta^{-1/2}\sim k\,T\log T\), \(k=1.3110\). Numerically (§5) the truncated \(P_T\) has mean square equal to its actual diagonal to \(0.5\)–\(5\%\), leading coefficient \(\approx1.38\) at \(T=8000\); full \(A\) has coefficient \(\approx2.9\), so other AFE terms contribute a comparable piece and term00 is only \(\sim60\%\).

**(d) Off-diagonal criterion (missing lemma).** With \(b_\Delta=r(\Delta)\Delta^{-1/4}\),
\[
\int_T^{2T}\Big|\sum_{\Delta\le cT^2}b_\Delta e^{-it\log\Delta}\Big|^2dt
=T\sum_\Delta b_\Delta^2+2\Re\sum_{\Delta<\Delta'}b_\Delta b_{\Delta'}\frac{e^{2iT\log(\Delta'/\Delta)}-e^{iT\log(\Delta'/\Delta)}}{i\log(\Delta'/\Delta)}.
\tag{3.3}
\]
Absolute value of the second term is bounded by \(2\sum_{\Delta<\Delta'}b_\Delta b_{\Delta'}\min(T,\Delta'/|\Delta'-\Delta|)\). Numerically (FFT autocorrelation, \(X=54T^2\)) this absolute kernel bound is \(\approx(3.5\text{--}4.4)T^2\), as large as the trivial bound, while the actual signed off-diagonal is only \(O(T\log T)\) (negative, \(4\)–\(13\%\) of diagonal). Hence:
> **(OD-T) [MISSING]:** For every \(\varepsilon>0\),
> \[
> \sum_{\Delta\ne\Delta'\le cT^2}r(\Delta)r(\Delta')(\Delta\Delta')^{-1/4}
> \frac{\sin(T\log(\Delta/\Delta'))}{\log(\Delta/\Delta')}\ll_\varepsilon T^{1+\varepsilon}.
> \tag{3.4}
> \]
A smooth balanced AFE with negligible errors plus (OD-T) for all four terms implies (MS\_14). **This is conditional; (OD-T) is unproved.** It requires signed oscillation against additive correlations of the quartic-form values \(\Delta\), not an absolute additive-energy bound.

**(e) Poisson/van der Corput.** In (3.2) the phase is \(-t\log\Delta_{n,m}\), with \(\partial_n\log\Delta,\partial_m\log\Delta>0\) in the positive quadrant: no interior critical point. Two-dimensional van der Corput/exponent-pair estimates on dyadic rectangles (the standard lattice-discrepancy input) yield only the known Zhai bounds \(p_Z=4/3-8\sigma/3\), not (3.4); the best known square-mean line from that technology remains \(24/73\). No known four-zeta-shift or additive-divisor correlation bound implies (3.4).

## 4. Stieltjes/truncated-sum threshold \(b=24/73\)
With \(F(u)\ll u^\theta\log^Au\), \(\theta=23/146\), the sharp-cutoff formula is
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac{k}{2}\frac{X^{1/2-s}}{s-1/2}-\frac{k'}{3}\frac{X^{1/3-s}}{s-1/3}+E_X(s),\qquad |E_X|\ll|s|X^{\theta-\sigma}\log^AX.
\tag{4.1}
\]
At \(\sigma=1/4\) the partial sum has \(\asymp\sqrt X\) terms, diagonal \(T\sum_{\Delta\le X}r^2\Delta^{-1/2}\asymp T\log X\), tail contribution \(T\cdot(TX^{\theta-1/4})^2=T^3X^{-2(1/4-\theta)}\). Large sieve on \(\{\log\Delta\}\) gives \((T+X)X^\varepsilon\sum_{\Delta\le X}r^2\Delta^{-2\sigma}\) (\(\asymp(T+X)\log X\) at \(\sigma=1/4\), \(O((T+X)X^\varepsilon)\) for \(\sigma>1/4\)); balancing tail and \(X\) gives \(I(T)\ll T^{3/(1+2(\sigma-\theta))+\varepsilon}\), at \(\sigma=1/4\) exponent \(3/(1+26/146)=2.546>2\). At \(b=24/73=(1/2+\theta)/2\), balancing \(X^{1/2-\sigma}\) against \(TX^{\theta-\sigma}\) reproduces Zhai's line; finer exponential-sum estimates give \(T\log^7T\). Pushing to \(\sigma=1/4\) would require \(F(u)\ll u^{o(1)}\) (effectively (L*)); even the numerically observed \(F\ll u^{1/8+\varepsilon}\) gives \(b=(1/2+1/8)/2=5/16>1/4\). The Stieltjes route cannot reach (MS\_14) without new cancellation in the oscillatory tail, equivalent to §3.

## 5. Numerical study (NUFFT, large \(T\)) [NUMERICAL, FINITE RANGE]
**Method.** Enumerating \(\Delta\le X\) gives \(N\approx1.31\sqrt X\) logs; the finite Stieltjes sum on \(t_m=0.1m\) was evaluated by a Gaussian NUFFT (size \(2^{19}\)–\(2^{20}\), design band \(t\lesssim2.6\)–\(5.2\times10^4\), alias error \(<10^{-10}\) for \(t\le2\times10^4\)); tail terms added analytically. Validation at \(X=10^{12}\): NUFFT vs direct at \(t=100,1000,5000\) agrees to \(1.0\times10^{-11},1.0\times10^{-11},4.4\times10^{-11}\); \(A(2)=0.031377417381186\). This is \(\sim10^3\) times faster than direct evaluation and allows \(X=10^{17}\) (\(N=4.14\times10^8\)) in \(\sim3.4\) minutes.

**Cutoff convergence at \(\sigma=1/4\) (windows).**
| \(T\) | 1000 | 3000 | 5000 | 7000 | 9000 | 10000 | 14000 |
|---|---|---|---|---|---|---|---|
| \(I(T)\), \(X=10^{17}\) | 14946.6 | 55081.9 | 98468.7 | 145206.7 | 193061.9 | 218824.9 | 317656.6 |
| \(I_{10^{15}}/I_{10^{17}}\) | 1.00000 | 1.00000 | 1.00000 | .98626 | .96617 | .95561 | .77679 |
| \(I_{10^{16}}/I_{10^{17}}\) | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | .99978 | .82537 |

Thus \(X=10^{15}\) is accurate to \(10^{-5}\) through \(T=5000\), \(X=10^{16}\) through \(T=9000\); \(X=10^{17}\) is the reference to \(T=14000\). Pointwise values converge less well than window integrals (Round 15); all statements below use window/cumulative integrals.

**Main table (\(\sigma=1/4\), \(X=10^{17}\)).**
| \(T\) | 100 | 300 | 500 | 1000 | 2000 | 3000 | 5000 | 7000 | 10000 | 14000 |
|---|---|---|---|---|---|---|---|---|---|---|
| \(I(T)\) | 890.2 | 3424.5 | 6488.2 | 14946.6 | 34414.6 | 55081.9 | 98468.7 | 145206.7 | 218824.9 | 317656.6 |
| \(I/T\) | 8.90 | 11.42 | 12.98 | 14.95 | 17.21 | 18.36 | 19.69 | 20.74 | 21.88 | 22.69 |
| \(I/(T\log T)\) | 1.933 | 2.001 | 2.088 | 2.164 | 2.264 | 2.293 | 2.312 | 2.343 | 2.376 | 2.377 |
| \(I/(T\log^2T)\) | .420 | .351 | .336 | .313 | .298 | .286 | .272 | .265 | .258 | .249 |

**Cumulative model fits \(F(T)=\int_{10}^T|A|^2dt\).**
| range | power \(\lambda\) | \(T\log T\): \(A,B\) (rms) | \(T\log^2T\): leading \(C\) (rms) |
|---|---|---|---|
| 100–3000 | 1.2667 | 2.84, -8.6 (2.0e-2) | +0.096 (8.4e-3) |
| 100–10000 | 1.2269 | 2.91, -9.0 (1.5e-2) | -0.053 (3.0e-2) |
| 500–10000 | 1.2075 | 2.91, -9.0 (5.1e-3) | -0.063 (9.1e-3) |
| 1000–10000 | 1.2001 | 2.91, -9.0 (4.1e-3) | -0.096 (4.3e-3) |
| 2000–12000 | 1.1851 | 2.92, -9.1 (2.9e-3) | -0.045 (2.4e-3) |
| 5000–14000 | 1.1667 | 2.91, -9.0 (1.5e-3) | +0.090 (1.3e-3) |

The \(T\log T\) fit is stable: \(A=2.91\pm0.04\), \(B=-9.0\pm0.2\) for all ranges inside \([500,14000]\) (window form \(I(T)\approx2.91T\log T-4.98T\)). The \(T\log^2T\) fit has negative leading coefficient on central ranges \([100,10^4]\)–[2000,12000]; a three-term \(T\log^2T+DT\log T+ET\) parametrization only marginally lowers rms. Local cumulative slopes \(d\log F/d\log T\) are \(1.379,1.275,1.227,1.196,1.171\) on dyadic blocks \(100\to12000\); \(T\log T\) with \(B=-9\) predicts \(1+ A/(A\log T+B)\approx1.15\)–\(1.17\) at the upper end, while pure \(T\log^2T\) predicts \(1.22\). Still, \(\log T\) vs \(\log^2T\) is numerically delicate and we claim discrimination only on this finite range.

**Partial Dirichlet polynomial \(P_T(t)=\sum_{\Delta\le54T^2}\Delta^{-1/4-it}\) and additive energy.**
| \(T\) | \(N\) | distinct | diag \(T\sum r^2\Delta^{-1/2}\) | \(I(P_T)\) | \(I(P_T)/\)diag | \(I(P_T)/(T\log T)\) | full \(I(A)/(T\log T)\) |
|---|---|---|---|---|---|---|---|
| 1000 | 8978 | 8609 | 9665 | 9224 | 0.954 | 1.335 | 2.164 |
| 3000 | 27534 | 26718 | 33411 | 32787 | 0.981 | 1.365 | 2.293 |
| 8000 | 74435 | 72879 | 99513 | 98936 | 0.994 | 1.376 | 2.347 |
The truncated polynomial's mean square is almost exactly its diagonal (within \(0.6\)–\(5\%\), signed off-diagonal negative); full \(A\) has \(\sim60\%\) larger coefficient, so the complementary AFE terms matter. For the absolute kernel bound (3.3) via FFT autocorrelation: at \(T=200\), diagonal \(1500.3\), absolute off-diagonal bound \(1.766\times10^5=4.42T^2\), actual signed off-diagonal \(-197\) (\(-13\%\) of diagonal); at \(T=400\), diagonal \(3374.5\), absolute bound \(5.552\times10^5=3.47T^2\), actual \(-148\) (\(-4.4\%\)). This quantifies the gap in (OD-T): absolute additive energy is \(\asymp T^2\), actual oscillatory sum \(O(T\log T)\).

**Other \(\sigma\) (\(X=10^{14}\), reliable \(T\le3000\)).**
| \(\sigma\) | 0.200 | 0.250 | 0.300 | 0.333 | 0.375 | 0.400 | 0.500 |
|---|---|---|---|---|---|---|---|
| \(I(3000)/(3000\log 3000)\) | 17.41 | 2.293 | 0.566 | 0.297 | 0.162 | 0.120 | 0.049 |
| \(I(3000)/3000\) | 139.4 | 18.36 | 4.53 | 2.38 | 1.30 | 0.96 | 0.39 |
| \(\lambda_{[1000,3000]}\) | 1.482 | 1.227 | 1.096 | 1.058 | 1.035 | 1.028 | 1.015 |

For \(\sigma\ge0.3\), \(I/T\) is flat to a few percent on \(T=500\)–\(3000\) (bounded mean square, \(\lambda=1\)); the effective exponent approaches \(1\) as \(\sigma\) grows. At \(\sigma=0.25\) it is \(\approx1.23\) on this range (consistent with \(\log T\)); at \(\sigma=0.2\) still \(\approx1.48\). The mean-square transition at \(\sigma=1/4\) is clearly visible.

## 6. Analog models [PROVED / benchmark]
**\(E_8\) theta numerator.** \(Z_{E8}^{\rm all}(s)=240\zeta(s)\zeta(s-3)\). On \(\sigma=1/4\), the functional equations give \(Z_{E8}^{\rm all}(1/4+it)=240\chi(1/4+it)\chi(-11/4+it)\zeta(3/4-it)\zeta(15/4-it)\), with \(|\chi(1/4+it)\chi(-11/4+it)|=(t/2\pi)^{7/2}(1+O(1/t))\). The mean value theorem for \(|\zeta(a+it)\zeta(b+it)|^2\), \(a,b>1/2\), gives
\[
\lim_{T\to\infty}\frac1T\int_T^{2T}|\zeta(a+it)\zeta(b+it)|^2dt
=\sum_{n_1n_3=n_2n_4}(n_1n_2)^{-a}(n_3n_4)^{-b}
=\zeta(2a)\zeta(2b)\frac{\zeta(a+b)^2}{\zeta(2a+2b)}
\]
(absolutely convergent), hence \(\int_T^{2T}|Z_{E8}^{\rm all}(1/4+it)|^2dt\sim C_{E8}T^8\), \(C_{E8}=240^2\frac{255}{8(2\pi)^7}\zeta(3/2)\zeta(15/2)\zeta(9/2)^2/\zeta(9)=13.853677\ldots\). Numerically at \(t=10,100,1000\), the functional-equation evaluation matches to 12 digits. The primitive \(Z_{E8}^{\rm prim}=Z_{E8}^{\rm all}/\zeta(2s)\) has poles at \(\rho/2\) on \(\Re s=1/4\) under RH, so its literal line mean square diverges and typical size is \(t^{7/2+o(1)}\) (Perron exponent \(19/6\), Round 15). The two zeta factors have fixed real parts \(1/4,-11/4\), not \(1/2+1/2\); no balanced contour.

**Cusp-form quotient.** For a normalized weight-\(k\) cusp-form \(L(s,f)\), the functional equation centered at \(1/2\) gives at \(\sigma=1/4\) mean square \(\asymp T^{3/2+o(1)}\); dividing by \(\zeta(2s)\) adds poles at \(\rho/2\) on \(\Re s=1/4\). No boundedness, no free contour variable to balance two factors.

**Positive benchmark.** \(Z_0(s)=\zeta(2s)\) has \(Z_0(1/4+it)=\zeta(1/2+2it)\) and classical second moment \(\int_T^{2T}|Z_0|^2dt=\frac12\int_{2T}^{4T}|\zeta(1/2+iu)|^2du\sim T\log T\) (coefficient \(1\), versus \(\approx2.9\) for \(A\)). Thus the \(B_2\) height zeta is a genuine balanced two-variable analogue, not a trivial \(\zeta\) model.

**\(A_2\) sibling.** \(A_2(s)=\sum_{j,k\ge1}[jk(j+k)]^{-s}\) has MB factors \(s+z,2s-z\) (sum \(3s\)); at \(\sigma=1/3\), \(z=1/6\) puts both on \(\Re=1/2\). The mean-square problem at \(\sigma=1/3\) is the exact \(D=3\) analogue; no proof known.

## 7. Status ledger and missing lemmas
**Proved.** (i) (T1) mean-square Perron formula under RH/384; at \(\sigma_0=1/4\), (MS\_14) \(\Rightarrow O_\varepsilon(X^{1/4+\varepsilon})\). (ii) Weighted Plancherel identity (T2), \(I(T)=o(T^2)\). (iii) \(E_8\) asymptotic (E8) with constant \(13.8537\ldots\), primitive pole pathology; cusp quotient \(T^{3/2+o(1)}\); \(\zeta(2s)\) benchmark coefficient \(1\). (iv) Conditional reduction (OD-T) \(\Rightarrow\) (MS\_14) (for the term00 polynomial; analogous conditions for the other three terms).
**Rigorous but insufficient bounds.** Zhai \(\lambda(24/73)=1\); Hardy convexity \(\lambda(1/4)\le211/119\); pointwise \(p_{\rm RH}(1/4)=1/2\Rightarrow\lambda(1/4)\le2\); weighted Plancherel \(o(T^2)\). None reaches \(T^{1+\varepsilon}\).
**Conditional.** Balanced AFE + signed off-diagonal estimates (OD-T and siblings) \(\Rightarrow\) (MS\_14) \(\Rightarrow\) unweighted \(O_\varepsilon(X^{1/4+\varepsilon})\). Directly assuming (MS\_14) or (L*) gives the same. Numerics support (MS\_14) but do not prove it.
**What is needed.** (a) Prove signed additive-energy/oscillatory cancellation (3.4) for the quartic form \(\Delta=pq(p+q)(p+2q)\) and all four balanced-AFE double sums. (b) Or prove a local mean-square estimate for \(F(u)\) at scale \(u/T\) sharper than \(u^{23/146}\); the Stieltjes threshold \(b=(1/2+\theta)/2=24/73\) cannot reach \(1/4\). (c) Or find a scalar functional equation/spectral identity with a large-sieve mean-square; none exists in verified literature. CS loses a factor \(T\); Plancherel with \(1/t^2\) loses the unweighted line.

**Bottom line.** (MS\_14) remains open, sharply localized to a concrete signed additive-energy estimate for the \(B_2\) height form. Large-\(T\) NUFFT numerics favor \(I(T)\approx2.91T\log T-4.98T\) (hence consistent with \(T^{1+\varepsilon}\) and with log rather than log-square growth) and show bounded mean square for \(\sigma>1/4\). A proof would yield unweighted \(O(X^{1/4+\varepsilon})\) (removing Wild's log; still weaker than Zhai's \(127/616\)) and be the first mean-square theorem at the balanced line of a root-system height zeta.

**Concrete intermediate theorems (for citation/bookkeeping).**
- **(T1) [proved]** Under RH/384 and the polynomial strip bound, \((\mathrm{MS}\,p)\) on \(\sigma_0\ge1/4\) implies \(P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon(X^{(p-1+2\sigma_0)/(p+1)+\varepsilon})\); in particular (MS\_14) implies \(O_\varepsilon(X^{1/4+\varepsilon})\).
- **(T2) [proved]** \(\int_{\mathbb R}|A(1/4+it)-R(t)|^2(1/4+t^2)^{-1}dt=2\pi\int_1^\infty|F(u)|^2u^{-3/2}du<\infty\), hence \(I(T)=o(T^2)\).
- **(T3) [conditional, missing (OD-T)]** Balanced smooth AFE plus signed off-diagonal bounds (3.4) for all four terms implies \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\).
- **(T4) [proved benchmark]** For \(Z_{E8}^{\rm all}(s)=240\zeta(s)\zeta(s-3)\), \(\int_T^{2T}|Z_{E8}^{\rm all}(1/4+it)|^2dt\sim C_{E8}T^8\) with \(C_{E8}=13.853677\ldots\); the primitive quotient has poles on \(\Re s=1/4\).
