# Round 13 — Scaled-zero signal: frequency evidence and direct non-cancellation tests
> **Correction (Round 14, `round14/direct-noncancellation.md`):** the `T=18` truncation
> affected `j=6–8`; corrected values are `|A(ρ_6/4)|=2.88799`, `|A(ρ_7/4)|=1.43247`,
> `|A(ρ_8/4)|=0.44566` (not `3.6227, 2.1368, 0.2351`), and the corrected `j=8`
> amplitude ratio is `1.016`, not `1.926`. The conclusion that the weak 8th peak is
> explained by small `|A|` is superseded; the corrected amplitude matches the observed
> line. See Round 14 for controlled errors `<10^{-5}`.

**Date:** 2026-12-30. **Script:** `../experiments/pythagorean_zeta_round13_signal.py`
**Output:** `../experiments/output_round13_signal.txt` (run 137.8 s, exit 0).
**Read first:** `round11/{SUMMARY,close-the-gap,scaled-zeros-theorem,g2-theory}.md`, `round12/growth-and-erh.md`.
## 0. Verdict
1. **Numerical observation (strong):** triangular-smoothed counting residuals for all three
   degree-\(d\) root-system streams show sharp spectral peaks at \(\gamma_j/d\) for the first
   Riemann zeros:
   - \(B_2\) area, \(d=4\): peaks at \(\gamma_j/4\), first 7 with frequency errors
     \(|f-\gamma_j/4|\le 0.01\) (resolution \(0.30\)) and peak/background 2.3–35;
   - \(G_2\) sextic, \(d=6\): peaks at \(\gamma_j/6\), first 7 errors \(\le0.014\);
   - \(A_2\) primitive cubic, \(d=3\): peaks at \(\gamma_j/3\), first 8 errors \(\le0.008\).
   Here \(B_2\) uses 53,069,951 seeds to \(10^{16}\), \(G_2\) 1,176,390 to \(10^{20}\),
   \(A_2\) 34,354,045 to \(10^{11}\).
2. **Quantitative amplitude/phase confirmation (strong for \(B_2\)):** direct evaluation of
   \(A(\rho/4)=\xi_{B_2}(\rho/4)\) for the first 8 zeros gives nonzero values (no cancellation).
   The residue formula \(C_\rho=4A(\rho/4)/[(1+2^{-\rho/2})\rho(\rho+4)\zeta'(\rho)]\)
   predicts observed Fourier amplitudes for the first five isolated peaks to \(0.1\%\)–\(3.7\%\)
   and phases to \(0.0004\)–\(0.012\) rad. The weak eighth peak is explained by small
   \(|A(\rho_8/4)|=0.235\), not by a zero of \(A\).
3. **Statistical verdict:** combined power at the pre-specified first seven frequencies is
   significant against random-frequency, translation-comb and residual-shuffle nulls
   (\(p\approx0.001\)–\(0.002\), limited by Monte-Carlo resolution and finite-window correlation).
   This is a frequency-domain smoking gun beyond aggregate error magnitude.
4. **Rigorous status (do not overclaim):** the only fully proved statement remains the
   smoothed/integrated theorem (Theorem A, round 12) under RH (or unconditional if family 384
   is accepted): \(\sum_{\rm seeds}w(\Delta/X)=(c/2)\tilde w(1/2)X^{1/2}-(c'/3)\tilde w(1/3)X^{1/3}
   +O_{w,\varepsilon}(X^{1/8+\varepsilon})\). Frequency peaks, nonzero \(A(\rho/4)\), and
   amplitude ratios are **numerical observations** with quantified error control, not theorems.
   Non-cancellation for all zeros and unweighted \(O(X^{1/8+\varepsilon})\) remain open.
## 1. Exact constants and residuals computed
**\(B_2\) area stream** \(\Delta=mn(m^2-n^2)=dn(d+n)(d+2n)\) (\(d\) odd, \(\gcd(d,n)=1\)):
\[
c=\frac{\Gamma(1/4)^2}{\sqrt2\,\pi^{5/2}}=0.5313399499584218255912451,\quad
c'=\frac{|\zeta(1/3)|(1+2^{-1/3})}{(1+2^{-2/3})\zeta(4/3)}=0.2974615529812601889714624.
\]
For \(w_1(y)=(1-y)_+\), \(S_{w_1}(X)=\sum_{\Delta\le X}(1-\Delta/X)\),
\[
S_{w_1}(X)=\frac{2c}{3}X^{1/2}-\frac{3c'}{4}X^{1/3}+R_{\rm sm}(X),\qquad
\frac{R_{\rm sm}(X)}{X^{1/8}}\sim\sum_\rho C_\rho X^{i\gamma/4},
\]
\[
C_\rho=\frac{4A(\rho/4)}{(1+2^{-\rho/2})\,\rho(\rho+4)\,\zeta'(\rho)},\qquad
A(s)=\xi_{B_2}(s)=\sum_{m,n\ge1}[mn(m+n)(m+2n)]^{-s}.
\]

**\(G_2\) stream** \(R=dn(d+n)(d+2n)(d+3n)(2d+3n)\) (\(\gcd=1,3\nmid d\)):
\[
r_{1/3}=\frac{\Gamma(1/3)^3}{2^{8/3}3^{3/2}\pi}=0.18548544575371756409,\quad
r_{1/5}=\frac{2^{-1/5}+18^{-1/5}}{5}\zeta(1/5)=-0.21012569072047265011,
\]
\[
c=\frac{27r_{1/3}}{2\pi^2}=0.2537136663146095243846432,\quad
c'=\frac{5r_{1/5}}{(1+3^{-3/5})\zeta(6/5)}=-0.1238363551223405306784901,
\]
\[
S_{w_1}(X)=\frac{3c}{4}X^{1/3}+\frac{5c'}{6}X^{1/5}+R_{\rm sm}(X),\qquad
\frac{R_{\rm sm}(X)}{X^{1/12}}\sim\sum_\rho C_\rho^{G_2}X^{i\gamma/6}.
\]

**\(A_2\) primitive cubic stream** \(F=jk(j+k)\), \(\gcd(j,k)=1\); \(Z_{\rm prim}=\xi_{A_2}(s)/\zeta(3s)\),
with (derived here, confirmed by counts)
\[
\operatorname*{Res}_{2/3}\xi_{A_2}=\frac{\Gamma(1/3)^2}{3\Gamma(2/3)}=1.7666387502854499573,\quad
\operatorname*{Res}_{1/2}\xi_{A_2}=\zeta(1/2)=-1.4603545088095868129.
\]
Dividing by \(\zeta(3s)\),
\[
N(X)=1.6109813632260795765\,X^{2/3}-1.1180280885320842507\,X^{1/2}+R(X),
\]
\[
S_{w_1}(X)=0.966588817935647746\,X^{2/3}-0.7453520590213895\,X^{1/2}+R_{\rm sm}(X),
\qquad \frac{R_{\rm sm}(X)}{X^{1/6}}\sim\sum_\rho C_\rho^{A_2}X^{i\gamma/3}.
\]
All residuals use exact sorted seeds: each seed is enumerated once; \(P(X)\) and
\(\sum_{\Delta\le X}\Delta\) come from binary search + exact-ish prefix sums
(G2 Python integers; B2/A2 `longdouble`, error negligible relative to \(X^{1/8}\) or \(X^{1/6}\)).
\(S_{w_1}=P-X^{-1}\sum_{\Delta\le X}\Delta\) is exactly the triangular weight.
## 2. Spectrum and null tests
Log-uniform grid \(N=8000\), Hann-windowed zero-padded FFT in \(t=\ln X\):
\(B_2\): \(\ln X\in[\ln10^6,\ln10^{16}]\), resolution \(2\pi/\Delta t=0.303\);
\(G_2\): \([\ln10^6,\ln10^{20}]\), resolution \(0.195\);
\(A_2\): \([\ln10^3,\ln10^{11}]\), resolution \(0.342\).
For each stream: predicted \(f_j=\gamma_j/d\), local background median in \(\pm1.5\)
excluding \(\pm0.35\), and null tests on first 7 frequencies (Fisher random-frequency-set,
global translation-comb \(\delta\in[-1,1]\), residual-value shuffle).

```
B2 (gamma/4)       j   f_pred    f_peak       err       amp       bg  ratio
                   1    3.5337    3.5320   -0.0017   0.03846  0.00109  35.31
                   2    5.2555    5.2563   +0.0008   0.02080  0.00332   6.27
                   3    6.2527    6.2559   +0.0032   0.01662  0.00498   3.34
                   4    7.6062    7.5970   -0.0092   0.00867  0.00189   4.59
                   5    8.2338    8.2385   +0.0047   0.00563  0.00245   2.29
                   6    9.3965    9.4047   +0.0081   0.00466  0.00172   2.71
                   7   10.2297   10.2210   -0.0087   0.00356  0.00130   2.74
                   8   10.8318   10.8208   -0.0110   0.00163  0.00308   0.53
                  9/10 12.001/12.443 merged broad peak 12.345 (overlap)
```
Residual \(\mathrm{std}(R_{\rm sm}/X^{1/8})=0.03965\) (mean \(-0.0221\)); raw
\(P\)-residual \(\mathrm{std}=0.4273\). The raw residual also peaks at \(\gamma_j/4\),
larger by \(\approx4/|\rho+4|\): first five peaks 0.145,0.117,0.104,0.069,0.044 at
\(f=3.540,5.248,6.256,7.605,8.247\). B2 nulls: empirical single-frequency
\(p=0.0009,0.059,0.104,0.215,0.297,0.347,0.428\); Fisher random-set \(p=0.0020\)
(200k draws); translation \(p=0.0020\); shuffle \(p=0.0010\) (1000 permutations).
Sensitivity (first 5 freq/amp): \([10^8,10^{16}]\):
3.530/0.03846, 5.259/0.02085, 6.248/0.01658, 7.612/0.00851, 8.185/0.00545;
\([10^6,10^{15}]\): 3.536/0.03847, 5.258/0.02093, 6.248/0.01676, 7.590/0.00855,
8.266/0.00558; Blackman: 3.532/0.03844, 5.256/0.02082, 6.248/0.01655,
7.589/0.00834, 8.272/0.00521. Locations/heights stable.

```
G2 (gamma/6)       j   f_pred    f_peak       err       amp       bg  ratio
                   1    2.3558    2.3559   +0.0001   0.04850  0.00386  12.55
                   2    3.5037    3.5041   +0.0005   0.01498  0.00572   2.62
                   3    4.1685    4.1645   -0.0040   0.00922  0.00870   1.06
                   4    5.0708    5.0807   +0.0099   0.02002  0.00365   5.49
                   5    5.4892    5.4793   -0.0099   0.01374  0.00438   3.14
                   6    6.2644    6.2706   +0.0062   0.00404  0.00692   0.58
                   7    6.8198    6.8120   -0.0078   0.01005  0.00411   2.44
                   8    7.2212    7.2344   +0.0132   0.00628  0.00390   1.61
                   9    8.0009    7.9899   -0.0109   0.00844  0.00265   3.19
                  10    8.2956    8.2993   +0.0037   0.00974  0.00214   4.55
```
Residual std \(0.0564\). Nulls: Fisher \(p=0.0017\), translation \(p=0.0010\),
shuffle \(p=0.0010\). Sensitivity \([10^8,10^{20}]\):
2.353/0.04823, 3.498/0.01506, 4.165/0.00919, 5.046/0.02055, 5.518/0.01360.

```
A2 (gamma/3)       j   f_pred    f_peak       err       amp       bg  ratio
                   1    4.7116    4.7070   -0.0046   0.04548  0.00056  81.49
                   2    7.0073    7.0085   +0.0011   0.03139  0.00201  15.62
                   3    8.3370    8.3310   -0.0060   0.01224  0.00245   5.00
                   4   10.1416   10.1430   +0.0014   0.00796  0.00310   2.57
                   5   10.9784   10.9865   +0.0081   0.01146  0.00445   2.58
                   6   12.5287   12.5277   -0.0010   0.00934  0.00395   2.36
                   7   13.6396   13.6420   +0.0024   0.01191  0.00504   2.37
                   8   14.4424   14.4439   +0.0015   0.00837  0.00283   2.96
```
Residual std \(0.0713\). Counts confirm constants: at \(10^{11}\),
\(N=34,354,045\), main \(=34,353,989.81\), \((N-\mathrm{main})/X^{1/6}=0.810\),
smoothed residual \(0.0263\). Nulls: Fisher \(p=0.0011\), translation \(p=0.0015\),
shuffle \(p=0.0010\). Sensitivity \([10^4,10^{11}]\):
4.713/0.04549, 7.011/0.03145, 8.344/0.01245, 10.260/0.00808, 10.950/0.01146.
## 3. Direct evaluation of \(A(s)=\xi_{B_2}(s)\) at \(s=\rho/4\)
With \(f_B(x)=(1+x)(1+2x)\), \(F_f(s,z)=\int_0^\infty f_B(x)^{-s}x^{z-1}dx
=2^{-s}B(2s-z,z)\,{}_2F_1(s,2s-z;2s;1/2)\). Summing over \(n/m\) gives
\(A(s)=\frac1{2\pi i}\int_{(c)}F_f(s,z)\zeta(s+z)\zeta(3s-z)\,dz\), initially
for \(\Re s>1/2\). Continuing to \(0<\Re s<1/3\), \(0<c<2\Re s\) crosses the two
zeta poles:
\[
A(s)=I_c(s)+[F_f(s,1-s)+F_f(s,3s-1)]\,\zeta(4s-1),\quad
I_c(s)=\frac1{2\pi i}\int_{(c)}F_f(s,z)\zeta(s+z)\zeta(3s-z)\,dz.
\]
Validation: at \(s=2,c=1/2\), \(I_c=0.0313774173811857596\) vs
\(A(2)=\pi^8/302400=0.0313774173811857606\) (reldiff \(3\times10^{-17}\)); at
\(s=1/3\) the residue of the two \(F_f\) terms reproduces
\(\operatorname{Res}_{1/3}A=-0.581972263146271\) (numeric \(-0.5819785\) at
\(\epsilon=10^{-6}\), \(-0.58197288\) at \(10^{-7}\)). Evaluated with mpmath at
\(s=1/8+i\gamma/4\), \(c=1/8,T=18\). Error control (first/second zero):
changing \(T\to20\) gives rel. changes \(6.6\times10^{-8}\) / \(7.4\times10^{-5}\);
changing \(c\to0.10\) gives \(5.5\times10^{-8}\) / \(1.8\times10^{-5}\).
Conservative error \(<10^{-4}\).

```
 j   |A(rho/4)|    2|C_rho|  obs 2|coef|   ratio   dphase(rad)
 1     1.135634   0.038426     0.038458  1.0008   -0.00041
 2     2.160933   0.020812     0.020799  0.9994   +0.00524
 3     1.263820   0.016662     0.016621  0.9976   -0.00135
 4     1.278876   0.008496     0.008664  1.0199   +0.00647
 5     1.586316   0.005423     0.005624  1.0371   -0.01236
 6     3.622697   0.005867     0.004661  0.7945   -0.06239
 7     2.136805   0.005328     0.003556  0.6674   +0.10139
 8     0.235136   0.000847     0.001630  1.9256   -0.41668
```
`obs 2|coef|` is the Hann-windowed projection at exact \(f=\gamma_j/4\). First five
isolated peaks match amplitude and phase to \(<4\%\) and \(<0.013\) rad; j=6–8 are
weak/overlapping and suffer leakage (joint 7-frequency fit explains \(74.5\%\) of
variance). **No cancellation** for tested zeros: \(|A(\rho_j/4)|\in[0.235,3.623]\),
all far from zero. The weak \(f_8=10.8318\) peak comes from the smallest tested
\(|A|=0.235\), not from a zero of \(A\).
## 4. Caveats and honest scope
- Peaks are finite-window observations of a finite sum. The rigorous statement is only
  the smoothed theorem; the individual-\(C_\rho\) zero-sum expansion is formal (needs
  growth/symmetric convergence/simple-zero control).
- Peak heights suffer Hann leakage when lines are closer than resolution (B2 j=9/10,
  all j\(\ge\)6); isolated first-7 frequency errors are \(\lesssim0.014\). Null
  \(p\)-values are floored at Monte-Carlo resolution (\(\sim10^{-3}\)), not precise tails.
- The continuation formula for \(A(\rho/4)\) was derived from Mellin–Barnes and checked
  against \(A(2)\), the residue at \(1/3\), and observed amplitudes/phases; it was not
  independently formalized here. \(\operatorname{Res}_{1/2}\xi_{A_2}=\zeta(1/2)\) was
  derived by Euler–Maclaurin and confirmed by counts.
- Non-cancellation is verified only for 8 zeros of \(B_2\); no claim is made for
  \(A_2(\rho/3)\), \(A_{G_2}(\rho/6)\), or all zeros. Family 384 remains an unverified
  repository claim; the smoothed theorem stays RH-conditional (or unconditional under 384).
## 5. Next tests
1. Evaluate \(A_2(\rho/3)\) and \(A_{G_2}(\rho/6)\) by analogous Mellin–Barnes
   continuation for the first 10 zeros; compare \(C_\rho\) amplitudes/phases to spectra.
2. Fit the first-20 scaled zeros jointly to remove leakage bias and extend \(B_2\) to
   \(X=10^{17}\)–\(10^{18}\) if memory permits.
3. Scan \(|A(\rho_j/4)|/|\zeta'(\rho_j)|\) for the first \(10^2\)–\(10^3\) zeros and test
   whether empirical spectral amplitudes track the predicted \(4|A|/(|1+2^{-\rho/2}||\rho||\rho+4||\zeta'|)\).
4. Derive a rigorous smoothed explicit formula with contour-growth control (the
   remaining \((L_*)\) gap) and bound tail-zero error in the frequency domain.
5. Cross-check other rational-scale streams (e.g. \(A_1\times A_1\), degree 2) where
   continuation is available; only \(d=3,4,6\) have root-system continuations now.
