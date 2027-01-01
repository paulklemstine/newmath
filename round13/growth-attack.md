# Round 13 — Vertical growth of \(A(s)=\xi_{B_2}(s)\): MB correction, angular Hecke expansion, and what would prove (L*)

**Date:** 2026-12-30. **Read:** `round11/{close-the-gap,scaled-zeros-theorem,g2-theory,SUMMARY}.md`,
`round10/{witten-contour-proof,SUMMARY}.md`, `round12/growth-and-erh.md`.
**Scripts/outputs:** `experiments/pythagorean_zeta_round13_growth.py` → `output_round13_growth.txt`;
`experiments/pythagorean_zeta_round13_heuristics.py` → `output_round13_heuristics.txt`.

**Verdict.** (L*) is still **not proved**; no new unconditional or RH unweighted exponent beats
Wild's \(1/4\) or Zhai's \(127/616\). Two corrections/advances: (i) Round 12's claim that the
Mellin–Barnes kernel \(F(s,c+iy)\) decays exponentially in \(y\) uniformly in \(|t|\) is **false**;
correcting it removes the claimed RH pointwise exponent \(1-4\sigma\) and Perron exponent \(1/4\)
at \(\sigma\downarrow1/8\). (ii) With the correct stationary-phase size one gets a new RH
pointwise exponent \(p_{\rm RH}=3/2-4\sigma\) on \(1/8<\sigma\le1/4\), \(1-2\sigma\) on
\(1/4\le\sigma\le1/2\), improving Zhai's \(4/3-8\sigma/3\) for every \(\sigma>1/8\) but still
\(p_{\rm RH}(1/8)=1\) and Perron error only \(O(X^{1/2+\varepsilon})\). The Gaussian-integer
Fourier/Hecke decomposition is exact only for \(\Re s>1/2\) in an Abel sense, with non-summable
positive Fourier coefficients; it gives no scalar FE and no subpolynomial bound. Numerically,
the lattice residual \(F(u)=L(u)-k u^{1/2}+k'u^{1/3}\) has \(\mathrm{RMS}/u^{1/8}\approx0.31\)–\(0.39\)
over \(10^3\le u\le3\cdot10^{10}\), consistent with square-root cancellation at the zero scale.

## 1. Literature: verified status of vertical growth and functional equations
Primary sources checked (Dec 2026):
| source | verified statement | status for \(A\) |
|---|---|---|
| **Zhai**, Acta Arith. **105** (2002), 387–403, DOI 10.4064/aa105-4-6, Lemma 5.2, pp. 398–399 | \(Z(s)=\sum_{x>y\ge1}[xy(x^2-y^2)]^{-s}=A(s)\): continuation to \(\Re s>1/8\), simple poles \(1/2,1/3\); \(|Z|\ll\min(\log|t|,(\sigma-1/2)^{-1})\) for \(\sigma\ge1/2\); \(|Z(\sigma+it)|\ll|t|^{8(1/2-\sigma)/3}\log|t|\) uniformly on \(\sigma\ge\sigma_1>1/8\); \(\int_T^{2T}|Z(24/73+it)|^2dt\ll T\log^7T\). Theorem: RH \(\Rightarrow R(N)=O(N^{127/616}\log^{963/308}N)\). | **state of the art explicit boundary exponent** (\(1\) at \(\sigma=1/8\)) and counting error; no verified later improvement. |
| **Au**, arXiv:2412.17196v3 Prop. 3.3, v4 §11; **Bridges–Brindle–Bringmann–Franke**, arXiv:2303.11864v1 Thm 5.14, (5.8) | meromorphic continuation of \(A=\zeta_{\mathfrak{so}(5)}/6^s\); positive poles \(1/2,1/3\); MT\(_2\) representation (5.8); polynomial vertical growth \(O(|t|^{M(K)})\) or \(P_{\sigma_0,\sigma_1}(|t|)\). | polynomial only, \(M(K)\) unspecified. |
| **Komori–Matsumoto–Tsumura**, I (Ann. Inst. Fourier 56, 2006), II (J. Math. Soc. Japan 62, 2010), IV (Glasgow Math. J. 53, 2011), arXiv:1809.01815 | multivariable root-system zetas meromorphic, polynomial vertical order; many **multivariable** functional relations; no diagonal scalar FE. | polynomial only. |
| **Matsumoto**, “On Mordell–Tornheim and other multiple zeta-functions” (2002), Thm 1 & §3; **Okamoto–Onozuka**, Funct. Approx. Comment. Math. 55 (2016), 227–241 | MT\(_2\), MT\(_r\) meromorphic, polynomial vertical order; Okamoto–Onozuka FE for MT\(_r\) via confluent hypergeometric functions. | FE is multivariable, not scalar for \(A=\zeta_{B_2}(s,s,s,s)\). |
| **Shintani**, J. Math. Soc. Japan 24 (1972), 132–188; Thorne notes; **Hough–Lee**, Trans. AMS 375 (2022), 8277–8295, Thm 1 | binary-cubic Shintani zeta: degree-4 FE, poles \(1,5/6\), content scaling \(d^4\); best critical-line subconvexity \(O(\tau^{98/99+\varepsilon})\). | different 4-variable object, but shows degree-4 vertical growth remains far from Lindelöf even with an FE. |
| **Wild** 1955, Pacific J. Math. 5, 85–91; **Lambek–Moser** 1955, ibid. 73–83 | \(P(X)=cX^{1/2}-c'X^{1/3}+O(X^{1/4}\log X)\). | best unconditional unweighted exponent \(1/4\). |

Zhai's PDF confirms the ingredients: Stieltjes summation with \(L(u)=ku^{1/2}-k'u^{1/3}+F(u)\),
\(F(u)\ll u^{23/146}\log^{315/146}u\), \(\int_1^M|F|\ll M^{9/8}\log^2M\), exponential sums in \(F\).
Tao's expdb lists RH \(\theta_{\rm Pythag}\le71/316\approx0.2247\), weaker than Zhai's
\(127/616\approx0.2062\), hence no improvement. No verified source gives \(t^\varepsilon\) on
lines approaching \(1/8\), nor a scalar FE for \(A\).

## 2. Corrected Au/BBBF Mellin–Barnes growth [PROVED + standard stationary phase]
With \(f(x)=(1+x)(1+2x)\), \(F(s,z)=\int_0^\infty f(x)^{-s}x^{z-1}dx\) for \(0<\Re z<2\sigma\),
the substitution \(t=2x/(1+2x)\) gives
\[
F(s,z)=2^{-z}B(z,2s-z)\,{}_2F_1(s,z;2s;\tfrac12),\qquad
A(s)=\frac1{2\pi i}\int_{(c)}F(s,z)\zeta(s+z)\zeta(3s-z)\,dz
+\sum_{j=1}^2\varepsilon_jF(s,z_j)\zeta(4s-1),
\tag{2.1}
\]
where \(0<c<2\sigma\), \(z_1=1-s\), \(z_2=3s-1\), \(\varepsilon_j\in\{0,\pm1\}\) records the
chosen continuation. Both residue kernels are **exponentially small in \(t\)**:
\[
F(s,1-s)=\frac{2^{s-1}\pi\Gamma(3s-1)\Gamma(s+\tfrac12)}
 {\sin(\pi s)\Gamma(2s)\Gamma(\tfrac{3s}{2})\Gamma(\tfrac{s+1}{2})},\qquad
F(s,3s-1)=\frac{\Gamma(1-s)\Gamma(\tfrac{3s+1}{2})}{(3s-1)\Gamma(\tfrac{s+1}{2})}
\tag{2.2}
\]
(checked to 40 digits), each \(O(e^{-\pi|t|}|t|^C)\) for fixed \(\sigma\ne1/3\); multiplying by
\(\zeta(4s-1)\) leaves an \(O(e^{-\pi|t|/2})\) contribution.

**Correction to Round 12.** \(F(s,c+iy)\) is **not** \(O(e^{-\delta|y|})\) uniformly in \(|t|\).
With \(x=e^u\) the phase is \(-t\log f(e^u)+yu\). For \(0<y<2t\) it has a real stationary point
\(x_0\) solving
\[
L(x_0):=\frac{x_0f'(x_0)}{f(x_0)}=\frac{x_0}{1+x_0}+\frac{2x_0}{1+2x_0}=\frac yt\in(0,2).
\tag{2.3}
\]
Stationary phase gives, for \(t>0\),
\( |F(s,c+iy)|\asymp t^{-1/2}f(x_0)^{-\sigma}x_0^c(x_0L'(x_0))^{-1/2}\)
for \(1\lesssim y\lesssim2t\) (\(\asymp t^{-c}y^{c-1/2}\) when \(y\ll t\)); for \(y<0\) and
\(y>2t\) there is no stationary point and decay is \(O(e^{-\pi|y|})\). Hence
\[
\int_{\mathbb R}|F(s,c+iy)|\,dy\asymp_{\sigma,c}(1+|t|)^{1/2},
\tag{2.4}
\]
confirmed numerically (\(\int|F|dy/\sqrt t=6.17,5.96,5.83,5.75\) for \(t=5,10,20,40\)).
Thus (2.1) yields, for \(0<c<2\sigma\),
\[
|A(\sigma+it)|\ll_\varepsilon (1+|t|)^{1/2+\mu(\sigma+c)+\mu(3\sigma-c)+\varepsilon},
\tag{2.5}
\]
where \(\mu(\alpha)=\limsup\log|\zeta(\alpha+it)|/\log t\). Consequences:
- **Unconditional:** convexity \(\mu(\alpha)\le(1-\alpha)/2\) gives \(3/2-2\sigma\) near \(1/8\)
  (\(5/4\) at \(1/8\)), weaker than Zhai after PL; not an improvement.
- **Under RH:** \(\mu(\alpha)\le\max(0,1/2-\alpha)+\varepsilon\). Minimising over \(c\) yields
  \[
  |A(\sigma+it)|\ll_\varepsilon |t|^{p_{\rm RH}(\sigma)+\varepsilon},\qquad
  p_{\rm RH}(\sigma)=\begin{cases}
  \tfrac32-4\sigma,& \tfrac18<\sigma\le\tfrac14,\\
  1-2\sigma,& \tfrac14\le\sigma\le\tfrac12,\\
  0,& \sigma\ge\tfrac12\ \text{(Zhai's }\log|t|\text{ bound).}
  \end{cases}
  \tag{2.6}
  \]
  The middle line is PL between \((1/4,1/2)\) and \((1/2,0)\); at \(1/8\), \(p_{\rm RH}=1\),
  the same boundary exponent as Zhai. Compared with \(p_Z=4/3-8\sigma/3\), \(p_{\rm RH}<p_Z\)
  for every \(\sigma>1/8\) (at \(3/16\), \(3/4\) vs \(5/6\); at \(1/4\), \(1/2\) vs \(2/3\)), but
  both equal \(1\) at \(1/8\).
- BBBF's MT\(_2\) formula (5.8) is equivalent in content (\(K\) terms of
  \(\zeta_{\mathrm{MT},2}(s,s-k,2s+k)\) plus a \(\Gamma\)-integral/\(\Gamma(s)\)); it gives
  only polynomial order unless explicit MT\(_2\) growth is proved; no better boundary exponent found.
- **Phragmén–Lindelöf answer.** With bounds on two vertical lines, PL gives only affine
  interpolation. Zhai's \(p_Z\) is already affine from \((1/8,1)\) to \((1/2,0)\), and PL
  reproduces it. Our new line \((1/4,1/2)\) plus \((1/2,0)\) reproduces \(1-2\sigma\). Since no
  input makes \(p(1/8)<1\), no PL argument reaches \(p(1/8)=0\). No scalar FE \(s\mapsto\alpha-s\)
  exists in the verified sources; KMT relations are multivariable and Okamoto–Onozuka's FE is
  for multivariable MT\(_r\).

## 3. Angular/Fourier decomposition on Gaussian integers [PROVED for \(\Re s>1/2\), Abel only]
For \(z=x+iy=re^{i\phi}\), \(\Delta=xy(x^2-y^2)=\tfrac14r^4\sin4\phi\), and
\(A(s)=\frac18\sum_{z\in\mathbb Z[i],\,xy(x^2-y^2)\ne0}|\Delta(z)|^{-s}\). For \(0<\Re s<1\),
expand \(|\sin\theta|^{-s}=\sum_{k\in\mathbb Z}a_k(s)e^{2ik\theta}\) (\(\theta=4\phi\)). Then
\[
a_k(s)=\frac{2^s\Gamma(1-s)}{\Gamma(1+k-\frac s2)\Gamma(1-k-\frac s2)}
 =\frac{2^s\Gamma(1-s)\sin(\pi s/2)}{\pi}\,
 \frac{\Gamma(k+\frac s2)}{\Gamma(1+k-\frac s2)},
\tag{3.1}
\]
\(a_k=a_{-k}\), \(a_k>0\) for real \(s\in(0,1)\), and \(a_k(s)\sim C_s k^{s-1}\) with
\(C_s=2^s\Gamma(1-s)\sin(\pi s/2)/\pi\). On excluded rays \(xy(x^2-y^2)=0\),
\(e^{8ik\phi}=1\), contributing \(4(1+2^{-2s})\zeta(4s)\). With the Hecke \(L\)-function
\[
L_k(w)=\sum_{z\ne0}\frac{(z/\bar z)^{4k}}{N(z)^w}
 =\sum_{z\ne0}\frac{e^{8ik\phi}}{|z|^{2w}},\qquad L_0(w)=4\zeta(w)L(w,\chi_4),
\tag{3.2}
\]
we get in \(\Re s>1/2\), initially as the Abel limit \(\sum_k a_k(s)r^{|k|}L_k(2s)\), \(r\uparrow1\),
\[
A(s)=\frac{4^s}{8}\sum_{k\in\mathbb Z}a_k(s)
 \Bigl[L_k(2s)-4(1+2^{-2s})\zeta(4s)\Bigr].
\tag{3.3}
\]
**Legitimacy/convergence.** For \(\Re s>1/2\) the \(z\)-sum is absolute, but
\(\sum_k|a_k(s)|\sim C_s\sum k^{\sigma-1}\) diverges for every \(\sigma>0\), and the bracket
constants do not decay uniformly; hence (3.3) is not absolutely summable and cannot be
continued termwise. Each \(L_k\) (\(k\ne0\)) is entire and satisfies a Hecke FE with gamma
factor \(\Gamma(w+4|k|)\) (since \((z/\bar z)^{4k}=z^{8k}N^{-4k}\)), relating \(L_k(2s)\) to
\(L_{-k}(1-2s)\) with factor \(k^{1-4s}\); this is a \(k\)-dependent FE, not a scalar FE for
\(A\). Numerically, radial partial sums \(\sum_{0<|z|\le R}e^{8ik\phi}|z|^{-2w}\) converge
to constants (\(w=0.75,k=1\): \(6.31,6.32,6.33,6.34\) for \(R=50,100,200,400\), while absolute
sums grow \(78.8\to241.2\)), showing strong angular cancellation but no control of the
non-summable \(k\)-sum. **Conclusion:** no meromorphic representation beyond \(\Re s>1/2\), no FE, no new bound.

## 4. Exact Perron exponents from every known input [PROVED]
If \(|A(\sigma+it)|\ll|t|^p\) and \(|1/\zeta(4s)|\ll|t|^q\) (\(q=\varepsilon\) under RH on
\(\sigma>1/8\)), truncated Perron with \(T=X^\tau\), balancing \(X/T\) against
\(X^{\sigma_0}T^{p+q}\), gives
\[
\tau=\frac{1-\sigma_0}{1+p+q},\qquad E(\sigma_0,p)=\frac{\sigma_0+p}{1+p}\quad(q\to0).
\tag{4.1}
\]
If \(\int_T^{2T}|A(\sigma_0+it)|^2dt\ll T^{1+\eta}\), dyadic Cauchy–Schwarz with weight
\(1/t\) gives \(\int_1^X|A(\sigma_0+it)|/t\,dt\ll X^{\eta/2}\log X\), hence error
\(O(X^{\sigma_0+\eta/2+\varepsilon})\). For \(\sigma_j=\tfrac18+\delta_j,\eta_j\downarrow0\)
this gives \(O(X^{1/8+\varepsilon})\), confirming that (5.1) implies the unweighted theorem.

| input | unweighted exponent in \(R(X)\) | status |
|---|---|---|
| Au/BBBF polynomial \(p=M\) (unspecified) | \(E=(M+\frac18)/(M+1)\); \(M=1\Rightarrow9/16\) | RH, no explicit \(M\) |
| Zhai pointwise \(p_Z=4/3-8\sigma/3\) | \(E_Z=(4-5\sigma)/(7-8\sigma)\); \(\inf_{\sigma<1/2}E_Z=1/2\) (\(E_Z(1/8)=9/16\)) | RH + Zhai pointwise |
| **new MB pointwise** (2.6) | \(E=(3/2-3\sigma)/(5/2-4\sigma)\) on \([1/8,1/4]\) decreasing to \(1/2\); \(=1/2\) on \([1/4,1/2]\); best \(1/2\) | RH, **no unweighted gain** |
| Zhai mean-square at \(b=24/73\) | \(E=b=24/73\approx0.32877\) | RH + Zhai mean-square |
| mean-square \(T^{1+\eta}\) at fixed \(\sigma_0\in(1/8,1/2)\) | \(E=\sigma_0+\eta/2\); \(1/4\) at \(\sigma_0=1/4\) (ties Wild); \(1/8\) if \(\sigma_0\to1/8\) | **not proved** |
| Wild classical | \(X^{1/4}\log X\) | unconditional |
| Zhai full theorem | \(X^{127/616}\log^{963/308}X\), \(127/616\approx0.20617\) | RH; best verified unweighted |
| smoothed \(w\in C_c^\infty\) | \(O_{w,\varepsilon}(X^{1/8+\varepsilon})\) | RH, rigorous |
| unweighted with (L*) or (5.1) | \(O_\varepsilon(X^{1/8+\varepsilon})\) | conditional |

Smoothing with a sharp cutoff of width \(\delta\) costs \(X^{1/2}\delta\log X\) and gives
\(E_{\rm sm}(\sigma,M)=(\sigma+M/2)/(M+1)\); at \(1/8,M=1\) this is \(5/16>1/4\), so smoothing
does not bypass \(M\to0\) as \(\sigma\downarrow1/8\). **No new exponent beats \(1/4\) or
\(24/73\) or \(127/616\)**; the new pointwise bound improves only lines \(\sigma>1/8\), and
its Perron optimum remains \(1/2\).

## 5. Under RH: why known \(\zeta\)-moments / \(1/\zeta(4s)\) do not give (5.1) [rigorous gaps]
1. Under RH, Titchmarsh Thm 14.2 gives \(|1/\zeta(4(\sigma+it))|\ll_{\sigma,\eta}|t|^\eta\)
   for fixed \(\sigma>1/8\), and \(1/(1+2^{-2s})\) is bounded there. This suffices for the
   **smoothed** \(O(X^{1/8+\varepsilon})\) theorem, but not for \(A\) on a line approaching \(1/8\).
2. The only exact identity is \(Z_\Delta=A/[(1+2^{-2s})\zeta(4s)]\), which multiplies rather
   than decomposes \(A\). In the MB representation (2.1), the kernel has \(L^1\) norm
   \(\asymp t^{1/2}\), so fixed-line moments of \(\zeta\) (even fourth moment
   \(\int_T^{2T}|\zeta(1/2+it)|^4dt\ll T\log^4T\)) cannot be transferred into an \(L^2\)
   bound for \(A\).
3. RH already gives the sharp individual bound \(\mu(\alpha)=1/2-\alpha\) for \(\alpha\le1/2\);
   moments only give averaged information on the \(\zeta\)-factors, not cancellation in the
   \(y\)-integral. No closure of (5.1) follows.
4. Zeta zero-density locates zeros of \(\zeta(4s)\) at \(\Re s=1/8\); it says nothing about
   \(A(\rho/4)\ne0\), simplicity of zeros, or growth of \(A\) away from zeros.

## 6. Numerical tests [NUMERICAL, finite range]
**Lattice residual.** Exact enumeration of all \(x>y\ge1\) with \(\Delta\le3\cdot10^{10}\)
(221,653 pairs), \(k=\Gamma(1/4)^2/(4\sqrt{2\pi})=1.311028777\),
\(k'=|\zeta(1/3)|(1+2^{-1/3})=1.745916789\), \(F(u)=\#\{\Delta\le u\}-ku^{1/2}+k'u^{1/3}\). Dyadic RMS of \(F(u)/u^{1/8}\) over
\(10^3\le u\le3\cdot10^{10}\) is \(0.333,0.340,0.392,0.316,0.310,0.392,0.381,0.345\)
(max \(\le1.06\)); the sign of \(F\) is positive about half the time. This is consistent with
the RH-scale \(O(u^{1/8+\varepsilon})\), far sharper than \(u^{23/146}\), but it is finite-range
and even inserting \(F(u)\ll u^{1/8+\varepsilon}\) into Zhai's formula (5.1) naively still
reproduces \(p_Z\) after optimizing \(X\) (improvement would need cancellation in the
oscillatory tail, not just size).
**Vertical growth at \(\sigma=3/16\) (\(\delta=1/16\)).** Using Zhai's exact Stieltjes truncation
with \(X=10^8,10^9,10^{10},3\cdot10^{10}\), \(|A(3/16+it)|\) for
\(t=10,30,100,300,1000,3000\) stays between \(0.8\) and \(11.4\) with no monotone growth
(\(t=100:11.35\), \(t=300:5.0\), \(t=1000:1.8\), \(t=3000:4.8\) at \(X=3\cdot10^{10}\);
fitted log-slope \(\approx0.32\)). This is far below Zhai's \(t^{p_Z}=t^{0.833}\)
(at \(t=100\), \(46\); at \(t=1000\), \(316\)) and is not inconsistent with \(t^\varepsilon\),
but truncation error at \(\sigma=3/16\) is \(O(tX^{-0.03}\log X)\); the data cannot prove
(L*). At \(\sigma=1/8\) the convergence threshold \(23/146\) is crossed and this truncation
does not converge.
**Angular cancellation.** Radial Hecke partial sums (3.2) at \(w=3/4,k=1\) stabilize to
\(\approx6.34\) while absolute sums grow \(78.8\to241.2\) for \(R=50\to400\); at \(w=1.2\)
they stabilize to \(5.76\) while absolute sums grow \(15.1\to16.9\). This is the numerical
signature behind (3.3), but does not cure the non-summable \(k\)-sum.

## 7. What would prove (L*) — crisp target list
1. **Pointwise Lindelöf-type bound on lines approaching \(1/8\):** prove (L*)
   \(|A(1/8+\delta_j+it)|\ll_j|t|^{\eta_j}\), \(\delta_j,\eta_j\downarrow0\). In the MB
   integral this needs cancellation in the \(y\)-integral beyond the absolute \(t^{1/2}\) loss,
   or a kernel/contour with \(L^1\) norm \(t^{o(1)}\).
2. **Mean-square (5.1):** prove \(\int_T^{2T}|A(1/8+\delta_j+it)|^2dt\ll_jT^{1+\eta_j}\)
   for \(\delta_j,\eta_j\downarrow0\). This directly gives unweighted
   \(O(X^{1/8+\varepsilon})\). Even \(\int_T^{2T}|A(1/4+it)|^2dt\ll T^{1+\varepsilon}\) would
   give \(O(X^{1/4+\varepsilon})\) under RH; Zhai's known line is \(24/73\).
3. **Square-root cancellation in the lattice remainder/tail:** prove cancellation in
   \(F(u)\) or, more precisely, in \(\int_X^\infty\omega^{-s}\,dF(\omega)\) uniformly for
   \(s=1/8+\delta_j+it\); pointwise \(F(u)\ll u^{1/8+\varepsilon}\) alone is insufficient.
4. **Scalar FE with Lindelöf-quality convexity, or Hecke/spectral input:** an identity
   relating \(A(s)\) to \(\alpha-s\) with gamma factors plus subconvexity on a line right of
   \(1/8\) (none exists; Shintani's degree-4 FE for a different zeta still only gives
   \(98/99\), Hough–Lee), or an absolutely convergent Gaussian-integer Hecke/spectral
   expansion with uniform angular partial-sum cancellation.
5. **For the zero-by-zero formula only:** \(A(\rho/4)\ne0\), simple zeros, and control of
   \(1/\zeta'(\rho)\) are separate unproved requirements (Round 10 (6.4)).
**Bottom line.** Rigorous package unchanged: smoothed \(O_{w,\varepsilon}(X^{1/8+\varepsilon})\)
under RH, unweighted \(O(X^{127/616}\log^{963/308}X)\) under RH (Zhai), and
\(O(X^{1/8+\varepsilon})\) conditional on (L*) or (5.1). The corrected MB analysis sharpens
pointwise bounds for \(\sigma>1/8\) under RH and pinpoints the missing \(t^{1/2}\) oscillatory
cancellation and mean-square input.
