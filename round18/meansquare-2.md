# Round 18 — Mean square of \(A(s)=\xi_{B_2}(s)\) at \(\Re s=1/4\): beyond \(T^{419/273}\)
**Date:** 2026-12-30. **Read:** `round17/meansquare-proof.md`, `round17/output_round17_meansquare.txt`, `round16/meansquare-14.md`, `round15/growth-3.md`, `round11/close-the-gap.md`; Zhai, Acta Arith. 105 (2002), 387–403 (full PDF checked: Lemma 3.2, (5.16), Lemma 5.3).
**Script/output:** `experiments/pythagorean_zeta_round18_meansquare.py` \(\to\) `experiments/output_round18_meansquare.txt` (wall \(1.4\) s).
Family 384 is kernel-checked; RH/ERH may be quoted unconditionally. All numerical statements are finite-range.
## 0. Verdict
1. **[PROVED] Unconditional improvement to \(T^{3/2+\varepsilon}\).** Round 17 used only \(|F(u)|\ll u^{23/146}\) and \(\int_1^M|F|\ll M^{9/8}\), giving \(\beta=749/584\) and exponent \(419/273=1.5348\). Zhai's Lemma 3.2 actually proves the much stronger \(L^2\) bound
   \[
   \int_1^T|F(u)|^2\,du\ll T^{5/4}\log^4T .
   \tag{0.1}
   \]
   Inserting \(\beta=5/4\) in the Round-17 Stieltjes/Plancherel/slicing theorem gives
   \[
   \boxed{\ \int_T^{2T}|A(1/4+it)|^2\,dt\ll T^{3/2}\log^4T\ }\qquad(\text{unconditional}).
   \tag{0.2}
   \]
   The conditional input **(F2)** of Round-17 Theorem C(i) is therefore a theorem. The \(5/4\) exponent is natural and numerically stable, so this is the limit of the present Stieltjes-tail input; beating \(3/2\) requires a genuinely different input (signed cancellation).
2. **Slicing cannot be improved by elementary absolute-value methods.** Lemma A's \(T X^{1/4}\) is sharp for one-coordinate slicing; a \(2\)-coordinate additive-energy bound with the numerically observed spike size \(N_D(h)\lesssim D^{1/4+\varepsilon}\) also gives only \(T^{3/2}\). Van der Corput/Poisson is at critical curvature (\(\partial^2\Phi\asymp1\)), dual sums have the same length, and the factorization \(\Delta=xy(x^2-y^2)=uv\) does not separate the phase.
3. **(OD-T) numerical and conditional analysis.** The true absolute kernel bound using the exact \(|\log(\Delta'/\Delta)|\) is about \(15\)–\(17\) times the diagonal at \(T=100\)–\(400\), far below Round 16's loose \(\min(T,X/h)\) bound (\(83\)–\(165\) times diagonal). Signed near/far pieces cancel; the signed ratio changes sign and is \(\lesssim0.06\) of the diagonal for \(T\ge400\). Additive spikes \(N_D(h)=\#\{(\Delta,\Delta'):\Delta'-\Delta=h\}\sim3.9D^{1/4}\) show why absolute value methods stop at \(T^{3/2}\). No Bombieri–Iwaniec, Deshouillers–Iwaniec, Kuznetsov or Shintani estimate applies; a clean conditional benchmark is the cluster hypothesis (CL-T) in §2.3, which numerically holds with ratio \(1.47\)–\(1.56\).
4. **No unweighted improvement.** Perron at \(\sigma=1/4\) with mean-square exponent \(\lambda\) gives \(E=(\lambda-1/2)/(\lambda+1)\): old \(565/1384=0.4082\), new \(2/5=0.4\), and even \(\lambda=1+\varepsilon\) gives \(1/4+\varepsilon\), all \(>127/616\approx0.2062\). Zhai's \(127/616\) comes from his \(S_1^*\) estimate, not from mean-square at \(\sigma=1/4\). Hardy convexity with the new anchor \(\lambda(1/4)=3/2\) still has its minimum at \(\sigma=24/73\), so no new exponent.
5. **Benchmarks.** Exact constants/exponents: \(E_8\) all mean square \(C_{E8}T^8\) (\(C_{E8}=13.8536772409\ldots\)); \(E_8\) primitive diverges on the line; holomorphic cusp form line mean square \(\sim\frac32 C_fT^2\); signed \(Z=\zeta(2s)/\zeta(s)\) gives \(T^{1/2+o(1)}\). New provable model \(Z_{\rm res}(s)=\zeta(2s)^2\) has mean square \(\sim\frac1{2\pi^2}T\log^4T=T^{1+o(1)}\): its two critical-line zeta factors coincide in frequency, collapsing the Mellin–Barnes average to a classical fourth moment; in \(B_2\) the two frequencies are \(t+y\) and \(3t-y\), distinct for every \(y\ne t\).
## 1. Improved unconditional theorem [PROVED]
### 1.1 The missing \(L^2\) input (Zhai 2002, Lemma 3.2)
With \(L(u)=\sum_{\Delta\le u}1=ku^{1/2}-k'u^{1/3}+F(u)\), Zhai proves (in our notation) for every \(T\ge10\)
\[
\int_1^T|F(u)|^2\,du\ll T^{5/4}\log^4T .
\tag{1.1}
\]
His proof writes \(F=-F_1-F_2-F_3+O(\log^2)\), \(F_i\) being sums of \(\psi(\xi(y,u))\) with \(y\lesssim u^{1/4}\); Vaaler's approximation to \(\psi\) reduces each dyadic \(y\)-block to exponential sums \(e(h\xi(y,u))\) with \(h\le H_0\asymp T^{1/4}N_0^{-1}\); integrating \(e(h(\xi(y_1,u)-\xi(y_2,u)))\) in \(u\) by the first-derivative bound gives \(\ll T^{2/3}N_0^{4/3}/(h|y_1-y_2|)\), and summing over \(h\) and \(y_1\ne y_2\) gives \(\ll T^{2/3}N_0^{7/3}\log N_0\ll T^{5/4}\log T\) at \(N_0\asymp T^{1/4}\). This is exactly the natural square-root error scale: numerically \(\mathrm{RMS}(F)/u^{1/8}\approx0.3\)–\(0.4\).
### 1.2 Insertion into the Round-17 Stieltjes/Plancherel argument
Recall from Round 17: for \(\sigma=1/4\),
\[
A(s)=\sum_{\Delta\le X}\Delta^{-s}+\frac{k}{2}\frac{X^{1/2-s}}{s-1/2}
-\frac{k'}{3}\frac{X^{1/3-s}}{s-1/3}+E_X(s),
\tag{1.2}
\]
\[
\int_T^{2T}|E_X(1/4+it)|^2dt\ll
T^2\int_X^\infty |F(u)|^2u^{-3/2}du+T X^{2\theta-1/2}\log^{C}X,
\qquad \theta=\frac{23}{146}.
\tag{1.3}
\]
Dyadic summation using (1.1) gives
\[
\int_X^\infty |F(u)|^2u^{-3/2}du
\le\sum_{j\ge0}(2^jX)^{-3/2}\int_1^{2^{j+1}X}|F|^2
\ll X^{-1/4}\log^4X\sum_{j\ge0}2^{-j/4}(j+1)^4
\ll X^{-1/4}\log^4X .
\tag{1.4}
\]
The boundary term in (1.3) is \(T X^{2\theta-1/2}=T X^{-27/146}\) (up to logarithms). The two residue terms have squared mean \(\ll (X^{1/2}+X^{1/6})/T\). Lemma A of Round 17 (unchanged) gives
\[
\int_T^{2T}\Big|\sum_{\Delta\le X}\Delta^{-1/4-it}\Big|^2dt
\ll T X^{1/4}\log^2X\qquad (X\le cT^3/\log^3T).
\tag{1.5}
\]
Choose \(X=T^2\), admissible in (1.5). Then the first term of (1.5) is \(\ll T^{3/2}\log^2T\), the main tail of (1.3) is \(\ll T^2\cdot T^{-1/2}\log^4T=T^{3/2}\log^4T\), the boundary is \(T^{46/73}\log^CT\ll T\), and the residues are \(O(1)\). Hence (0.2).
**General formula.** If \(\int_1^M|F|^2\ll M^\beta\) with \(\beta<17/12\) (so that \(X=T^{1/(7/4-\beta)}\le T^3\) satisfies Lemma A), choose \(X=T^{1/(7/4-\beta)}\); balancing \(T X^{1/4}\) and \(T^2X^{\beta-3/2}\) gives
\[
\lambda(\beta)=1+\frac{1}{7-4\beta},\qquad
\beta=\frac{749}{584}\Rightarrow\frac{419}{273},\qquad
\beta=\frac54\Rightarrow\frac32.
\tag{1.6}
\]
Numerically, exact piecewise integration of \(F^2\) up to \(6\cdot10^7\) (output §2) gives
\(\int_U^{2U}|F|^2/U^{5/4}=0.1277,0.1171,0.1192,0.1420,0.1272,0.1223\) for \(U=10^3,10^4,\ldots,3\cdot10^7\); log-slopes \(1.20\)–\(1.33\). The exponent \(5/4\) is stable; \(\beta\) cannot be lowered by any further bound on \(F\) alone.
### 1.3 Why the slicing/tail template stops at \(3/2\)
- **One-coordinate slicing (Lemma A).** On a dyadic block \(p\in[P,2P]\), \(q\in[Q,2Q]\), fixing the smaller variable and using \(|K_T(z)|\le2/|z|\) loses exactly \(P\asymp X^{1/4}\) through Cauchy–Schwarz over slices. Splitting blocks further does not help: the number of blocks multiplied by the loss is invariant.
- **Two-coordinate additive energy.** With \(N_D(h)=\#\{(p,q,p',q'):\Delta,\Delta'\in[D,2D],\ \Delta'-\Delta=h\}\), the kernel bound \(\min(T,2D/h)\) gives, on a block, contribution \(\lesssim D^{-1/2}\sum_{h\ne0}N_D(h)\min(T,2D/h)\). If \(N_D(h)\ll_\varepsilon D^{1/4+\varepsilon}\) for every \(h\ne0\), this is \(\ll_\varepsilon D^{3/4+\varepsilon}\log T\); summing dyadic blocks gives \(\ll X^{3/4+\varepsilon}=T^{3/2+\varepsilon}\) at \(X=T^2\) — the same barrier. Numerically \(\max_{h\ne0}N_D(h)\approx3.9D^{1/4}\) (§2.2), so improving this input to \(D^{\delta}\) is false.
- **Van der Corput / Poisson.** At the top block \(p,q\asymp T^{1/2}\), the phase \(\Phi=-t\log\Delta\) has \(\partial^2\Phi\asymp t/p^2\asymp1\) in both variables: critical curvature. First/second derivative tests give no saving; Poisson summation produces a dual double sum of the same length \(T^{1/2}\); extra AFE terms only lengthen the polynomial or leave an uncontrolled error.
- **Special form \(\Delta=pq(p+q)(p+2q)=xy(x^2-y^2)\).** Writing \(u=x(x-y)\), \(v=y(x+y)\) gives \(\Delta=uv\) and separates the phase into \(-t\log u-t\log v\), but the map \((x,y)\mapsto(u,v)\) is a sparse nonlinear lattice map with Jacobian \(\asymp x^2+y^2\); two-variable Poisson still has \(\asymp T\) dual modes and the same Legendre phase. No new power saving.
## 2. Attack on (OD-T): explicit form, numerics, conditional hypotheses
### 2.1 Explicit constants and signed off-diagonal
Put \(X=cT^2\) with \(c=54\) in the numerics, \(b_\Delta=r(\Delta)\Delta^{-1/4}\) (so \(r(\Delta)^2\) is kept when \(\Delta\) repeats), and
\[
K_T(z)=\int_T^{2T}e^{-itz}dt=\frac{e^{-2iTz}-e^{-iTz}}{-iz},
\qquad |K_T(z)|\le\min\!\Big(T,\frac{2}{|z|}\Big),
\tag{2.1}
\]
with \(\Re K_T(z)=(\sin(2Tz)-\sin(Tz))/z\). For \(P_T(t)=\sum_{\Delta\le X}b_\Delta e^{-it\log\Delta}\),
\[
I(P_T)=\int_T^{2T}|P_T(t)|^2dt
=T\sum_{\Delta\le X}b_\Delta^2
+2\Re\sum_{\Delta<\Delta'\le X}b_\Delta b_{\Delta'}K_T\!\Big(\log\frac{\Delta'}{\Delta}\Big).
\tag{2.2}
\]
**(OD-T) [missing].** For every \(\varepsilon>0\), every \(c>0\), and all four smooth balanced-AFE terms,
\[
\Big|2\Re\sum_{\Delta<\Delta'\le cT^2}
b_\Delta b_{\Delta'}K_T\!\Big(\log\frac{\Delta'}{\Delta}\Big)\Big|
\le C_\varepsilon T^{1+\varepsilon}.
\tag{2.3}
\]
Round 17 showed (OD-T) for all four terms implies the target (MS\(_{14}\)); it was not proved.
**Numerical signed ratio (sharp term-\(00\) polynomial, NUFFT, output §3a).**
| \(T\) | diag \(T\sum b^2\) | \(I(P_T)\) | signed OD | OD/diag | OD/(\(T\log T\)) |
|---:|---:|---:|---:|---:|---:|
| 200 | 1500.3 | 1302.9 | \(-197.4\) | \(-0.1316\) | \(-0.1863\) |
| 400 | 3374.5 | 3226.5 | \(-148.0\) | \(-0.0439\) | \(-0.0618\) |
| 800 | 7495.5 | 7163.8 | \(-331.7\) | \(-0.0443\) | \(-0.0620\) |
| 1600 | 16476.5 | 16091.6 | \(-384.9\) | \(-0.0234\) | \(-0.0326\) |
| 3200 | 35912.2 | 35231.4 | \(-680.8\) | \(-0.0190\) | \(-0.0264\) |
| 6400 | 77720.5 | 78225.0 | \(+504.5\) | \(+0.0065\) | \(+0.0090\) |
| 10000 | 127353.6 | 128174.8 | \(+821.2\) | \(+0.0064\) | \(+0.0089\) |
The sign changes, so no one-sided majorant is involved; the ratio is not monotone (pre-asymptotic) but its magnitude is \(\lesssim0.06\) of the diagonal for \(T\ge400\). Direct double sums at \(T=200,400\) reproduce the NUFFT signed values to \(<0.2\%\).
### 2.2 True absolute kernel, near/far cancellation, and additive spikes
Using the exact \(|\log(\Delta'/\Delta)|\) (not \(\min(T,X/h)\)) gives a much smaller absolute majorant (output §3b):
| \(T\) | diag | signed OD | true abs off | loose \(\min(T,X/h)\) off | true/diag | loose/diag |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 656.2 | \(-41.1\) | 9909.4 | 54802.5 | 15.1 | 83.5 |
| 200 | 1500.3 | \(-197.6\) | 24168.6 | 176617.7 | 16.1 | 117.7 |
| 400 | 3374.5 | \(-148.0\) | 57163.6 | 555190.5 | 16.9 | 164.5 |
Thus Round 16's \(4.42T^2\) and \(3.47T^2\) (“absolute off-diagonal”) were artifacts of bounding \(1/|\log(\Delta'/\Delta)|\) by \(X/h\) for pairs at small \(\Delta\). The exact absolute bound is still \(\sim16\)–17 diag and grows slowly. Splitting pairs by \(h=|\Delta'-\Delta|\le \Delta/T\) (near) versus \(>\Delta/T\) (far):
\[
\begin{array}{c|rr}
T&\text{near signed}&\text{far signed}\\ \hline
100&+491.0&-532.0\\
200&+1102.6&-1300.2\\
400&+2386.7&-2534.8
\end{array}
\]
so the small total OD comes from cancellation between two \(O(T\log T)\)-sized pieces.
**Additive spikes.** Let \(N(h)=\#\{(\Delta,\Delta'):\Delta\ne\Delta',\ \Delta'-\Delta=h\}\), over all terms \(\Delta\le54T^2\) with multiplicity. Then
\[
\begin{array}{c|rrrr}
T&100&200&400\\ \hline
\max_{h\ne0}N(h)&101\ (h=3360)&150\ (h=13440)&212\ (h=174720)\\
\max N(h)/D^{1/4}&3.73&3.91&3.91
\end{array}
\]
with \(D=54T^2\). So \(N(h)\) is far from \(D^{o(1)}\); the additive-energy spikes have the exact scale \(D^{1/4}\) that produces the \(T^{3/2}\) barrier of §1.3.
### 2.3 A clean conditional cluster hypothesis (CL-T)
Partition the log-frequency axis into bins \(I_j=[j/T,(j+1)/T)\) and set
\[
B_j=\sum_{\log\Delta\in I_j}b_\Delta,\qquad M_j=\sum_{\log\Delta\in I_j}b_\Delta^2.
\tag{2.4}
\]
Bins \(j,k\) with \(|j-k|\le1\) can have kernel up to \(T\); for \(|j-k|\ge2\), any \(z=\theta-\theta'\) satisfies \(|z|\ge(|j-k|-1)/T\), so \(|K_T(z)|\le4T/|j-k|\). Hence, using \(2|B_jB_k|\le B_j^2+B_k^2\) and the row bound \(\sum_k\min(1,1/|j-k|)\le C\log(T\log X)\),
\[
\Big|I(P_T)-T\sum_\Delta b_\Delta^2\Big|
\le C T\log(T\log X)\sum_j|B_j|^2 .
\tag{2.5}
\]
**Hypothesis (CL-T) [CONDITIONAL].** For every \(\varepsilon>0\), \(c>0\), \(T\ge2\), \(X\le cT^2\),
\[
\sum_j |B_j|^2\le C_\varepsilon T^\varepsilon\sum_{\Delta\le X}b_\Delta^2
\qquad(\sum_{\Delta\le X}b_\Delta^2\asymp\log X).
\tag{2.6}
\]
Then (2.5) gives \(\int_T^{2T}|P_T|^2dt\ll_\varepsilon T^{1+\varepsilon}\) (absorbing \(\log T\)'s into \(T^\varepsilon\)). This proves the sharp term-\(00\) polynomial target unconditionally under (CL-T); analogous cluster hypotheses on the three dual AFE terms would give (MS\(_{14}\)).
Numerically (output §3c), with exact bins of width \(1/T\) over all \(\Delta\le54T^2\):
\[
\begin{array}{c|rrrrrrr}
T&100&200&400&800&1600&3200&6400\\ \hline
\sum B_j^2/\sum M_j&1.556&1.551&1.531&1.526&1.509&1.487&1.467\\
\max_j B_j^2/M_j&9.0&8.0&10.0&10.0&11.0&12.0&12.8
\end{array}
\]
(\(\max|B_j|=0.639\) is the isolated smallest \(\Delta=6\)). The cluster ratio is stable and slowly decreasing; \(\max B_j^2/M_j\) grows very slowly (effective occupancy), consistent with (CL-T), but finite-range data do not prove it.
### 2.4 Why the standard bilinear/spectral tools do not apply
- **Bombieri–Iwaniec / Deshouillers–Iwaniec** require a bilinear or divisor-type separation \(\sum_m\sum_n x_my_n e(\alpha mn)\) or shifted convolution coefficients with multiplicativity. Here the coefficients \(r(\Delta)r(\Delta+h)\) are not multiplicative (e.g. \(r(2)=r(3)=0\), \(r(6)=1\)) and the phase is \(\log(1+h/\Delta)\), a nonlinear function of the pair.
- **Kuznetsov/spectral** needs the \(b_\Delta\) to be Fourier coefficients of an automorphic form or twisted divisor sums; \(A(s)\) has no Euler product and no Rankin–Selberg unfolding (Round 17 §3). **Shintani/multiple zeta** bounds concern different four-variable objects and only give \(t^{98/99}\)-type subconvexity for their own zeta, not (2.3).
- **Moment/decoupling** estimates cannot see the signed kernel; the fourth moment of \(\zeta\) gives at best \(T^{9/4}\) by Cauchy–Schwarz in the MB variable (Round 16).
- **What would suffice.** Proving (OD-T) (2.3), or the weaker cluster bound (CL-T) (2.6) for the four terms, would give the target. Equivalently, one needs square-root cancellation in the additive correlations of \(\log\Delta(p,q)\) at separation \(1/T\), beyond the absolute energy bound.
## 3. Unweighted exponent via Perron [PROVED arithmetic]
Round-16 Theorem 1: under RH/384, if \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{\lambda+\varepsilon}\) (\(\lambda\ge1\)), then
\[
P(X)=cX^{1/2}-c'X^{1/3}+O_\varepsilon\!\Big(X^{(\lambda-1/2)/(\lambda+1)+\varepsilon}\Big).
\tag{3.1}
\]
Thus
\[
\begin{array}{c|c|c}
\text{input at }\sigma=1/4&\lambda&E=(\lambda-1/2)/(\lambda+1)\\ \hline
\text{Round 17 unconditional}&419/273&565/1384=0.40824\\
\text{Round 18 unconditional}&3/2&2/5=0.40000\\
\text{mean square target}&1+\varepsilon&1/4+\varepsilon\\
\text{Zhai RH }(S_1^*)&\text{---}&127/616\approx0.20617\\
\text{Wild unconditional}&\text{---}&1/4\ \text{(with }\log\text{)}
\end{array}
\]
Even the optimum \(\lambda=1+\varepsilon\) from a \(\sigma=1/4\) mean-square bound gives only \(1/4+\varepsilon\), which is still weaker than Zhai's \(127/616\). The reason Zhai's exponent is better is structural: solving \(E(\sigma)=127/616\) would require \(\sigma<1/4\) or a small \(\lambda(\sigma)\) near \(1/8\); Zhai obtains \(127/616\) from his \(S_1^*\) estimate for \(\sum\mu(d)F(N/d^4)\) (using \(F(u)\ll u^{23/146}\) and the \(L^1\) bound), while the mean-square/\(S_2\) part gives only a smaller error at the chosen cutoff \(y=N^{119/768}\). Improving \(\lambda(1/4)\) from \(419/273\) to \(3/2\) (or even \(1\)) cannot lower the fixed \(S_1^*\) floor \(127/616\).
**Hardy convexity check.** With \(\lambda(1/4)\le3/2\) and Zhai's \(\lambda(24/73)=1\), convexity gives on \([1/4,24/73]\)
\[
\lambda(\sigma)\le1+\frac12\frac{24/73-\sigma}{24/73-1/4},
\]
and the Perron exponent \(E(\sigma)=(\lambda(\sigma)-1+2\sigma)/(\lambda(\sigma)+1)\) is decreasing, with minimum \(24/73\approx0.3288\) at \(\sigma=24/73\). No unweighted improvement beyond \(127/616\). Smoothing/unsmoothing cannot beat this: with a smooth cutoff \(w\in C_c^\infty\), any bound \(M=0\) at \(\sigma=1/4\) yields \(X^{1/4+\varepsilon}\) (Round 11 (2.6)), and unsmoothing adds at best logs.
## 4. Benchmarks [PROVED / NUMERICAL]
1. **\(E_8\) theta numerator.** \(Z_{E8}^{\rm all}(s)=240\zeta(s)\zeta(s-3)\); on \(\Re s=1/4\), functional equations give \(|Z_{E8}^{\rm all}(1/4+it)|^2=240^2(t/2\pi)^7|\zeta(3/4-it)\zeta(15/4-it)|^2(1+O(1/t))\). The standard mean value for \(\Re a,\Re b>1/2\) gives
   \[
   \int_T^{2T}|Z_{E8}^{\rm all}(1/4+it)|^2dt\sim C_{E8}T^8,\qquad
   C_{E8}=240^2\frac{255}{8(2\pi)^7}\frac{\zeta(3/2)\zeta(15/2)\zeta(9/2)^2}{\zeta(9)}.
   \]
   Numerical evaluation: \(C_{E8}=13.853677240885769\ldots\). The primitive quotient \(Z_{E8}^{\rm prim}=Z_{E8}^{\rm all}/\zeta(2s)\) has poles at \(\rho/2\) on \(\Re s=1/4\) under RH; its literal line integral diverges, and typical size is \(t^{7/2+o(1)}\) — no boundedness and no transferable contour balance.
2. **Holomorphic cusp form.** For normalized weight-\(k\), level-\(N\) newform, \(a=(k-1)/2\),
   \[
   |L(1/4+it,f)|^2=\Big|\frac{\Gamma(3/4+a-it)}{\Gamma(1/4+a+it)}\Big|^2|L(3/4-it,f)|^2,
   \]
   and the gamma ratio squared is \((1+O(1/t))t\). With the mean value \(\int_T^{2T}|L(3/4-it,f)|^2dt\sim C_fT\), \(C_f=\sum_n|a_n|^2n^{-3/2}\) (absolutely convergent since \(3/2>1\)), one obtains
   \[
   \int_T^{2T}|L(1/4+it,f)|^2dt\sim\frac32 C_fT^2 .
   \tag{4.1}
   \]
   So the cusp line has exponent \(2\), not \(T^{1+\varepsilon}\); the functional equation moves \(\Re s=1/4\) to \(3/4\) with only a \(t^{1/2}\) gamma amplification. Numerically the gamma ratio squared/t is \(1.0000001,1.0000011,1.0000151\) at \(t=1000\) for \(k=2,4,12\). Dividing by \(\zeta(2s)\) creates poles on the line and destroys the \(L^2\) bound.
3. **Signed benchmark \(Z(s)=\zeta(2s)/\zeta(s)\).** On \(\Re s=1/4\),
   \(|Z(1/4+it)|^2=|\zeta(1/2+2it)|^2/(|\chi(1/4+it)|^2|\zeta(3/4-it)|^2)\), and \(|\chi(1/4+it)|^2\sim(t/2\pi)^{1/2}\) (verified to \(10^{-6}\) at \(t=10^2\)–\(10^4\)). Under 384/RH, \(\zeta(1/2+2it)\) has mean-square \(O(T\log T)\) and \(1/\zeta(3/4-it)\) is controlled since \(3/4>1/2\), giving
   \[
   \int_T^{2T}|Z(1/4+it)|^2dt\ll T^{1/2}\log T\cdot T^{o(1)}
   \qquad(\text{heuristic }T^{1/2}\log T).
   \]
   The scalar functional equation lets a signed quotient decay on the line; \(A\) has no scalar functional equation and both MB factors sit on \(\Re=1/2\).
4. **New provable model \(Z_{\rm res}(s)=\zeta(2s)^2\) (resonant \(B_2\) slice).** On \(\Re s=1/4\), \(Z_{\rm res}(1/4+it)=\zeta(1/2+2it)^2\), so by Ingham's fourth moment,
   \[
   \int_T^{2T}|Z_{\rm res}(1/4+it)|^2dt
   =\frac12\int_{2T}^{4T}|\zeta(1/2+iu)|^4du
   \sim\frac{1}{2\pi^2}T\log^4T=T^{1+o(1)}
   \tag{4.2}
   \]
   (constant \(1/(2\pi^2)=0.0506606\ldots\)). This is a nontrivial two-factor critical-line model where the target \(T^{1+\varepsilon}\) is provable. **Structural feature:** the two frequencies coincide (\(t+y=3t-y\) selects \(y=t\)), so the two-variable Mellin–Barnes average collapses to a single-variable object and the classical fourth moment applies. In \(B_2\), \(u=t+y\) and \(v=3t-y\) are distinct for every \(y\ne t\); the \(y\)-average coherently sums non-coincident critical-line frequencies, producing the additive off-diagonal problem (OD-T). A useful slogan: *provable \(T^{1+\varepsilon}\) requires either a scalar functional equation, a shift of one factor to \(\Re>1/2\), or frequency coincidence; the balanced \(B_2\) contour has none of these.*
## 5. Clean statements and status ledger
- **[PROVED] Theorem A\(^\prime\).** Using Zhai's \(L^2\) estimate \(\int_1^T|F|^2\ll T^{5/4}\log^4T\), for all \(T\ge2\)
  \[
  \int_T^{2T}|A(1/4+it)|^2dt\ll T^{3/2}\log^4T
  \]
  (hence \(T^{3/2+\varepsilon}\)). More generally \(\int_1^M|F|^2\ll M^\beta\) with \(\beta<17/12\) gives \(1+1/(7-4\beta)\). The earlier \(419/273\) is superseded; \(\beta=5/4\) is the endpoint natural scale and numerically sharp.
- **[PROVED] Lemma A (unchanged).** For \(X\le cT^3/\log^3T\), \(\int_T^{2T}|\sum_{\Delta\le X}\Delta^{-1/4-it}|^2dt\ll TX^{1/4}\log^2X\).
- **[CONDITIONAL] (OD-T) / (CL-T).** Either (2.3) for all four balanced-AFE terms, or the cluster bounds (2.6) on the four terms, implies \(\int_T^{2T}|A(1/4+it)|^2dt\ll_\varepsilon T^{1+\varepsilon}\). Neither is proved; the cluster diagnostic is numerically stable (\(1.47\)–\(1.56\), max effective occupancy \(9\)–\(12.8\) for \(T\le6400\)).
- **[PROVED arithmetic] Unweighted.** No route from the new mean-square bound improves Zhai's \(127/616\); the best Perron exponent attainable even from \(\lambda=1+\varepsilon\) at \(\sigma=1/4\) is \(1/4+\varepsilon\).
- **[NUMERICAL, finite range]** Zhai \(F^2\) scaling \(U^{5/4}\); signed OD ratios and near/far cancellation; true vs loose absolute kernel; additive spikes \(\max N(h)\approx3.9D^{1/4}\); cluster ratios; benchmark constants.
- **Open gap.** Prove (OD-T) or (CL-T) for the quartic form \(\Delta=pq(p+q)(p+2q)\), or find a signed argument beyond absolute additive energy. The unconditional exponent is now \(3/2\); the target remains \(T^{1+\varepsilon}\).
