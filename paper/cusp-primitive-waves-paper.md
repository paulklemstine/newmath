# Primitive cusp-form \(L\)-function quotients: pure scaled-zero waves and Selberg cancellation

*Draft — 2026-12-30 (Round 18 revision of the Round-17 paper). Analytic statements are labelled by their hypotheses; numerical spectra are finite-window observations, not theorems. The Round-17 correction to the line mean-square exponent and the signed Euler benchmark are included in §2.*

## Abstract

Let \(f\) be a normalized holomorphic cusp newform of weight \(k\), level \(N\), trivial nebentypus, and let \(\lambda_f(n)=a_n/n^{(k-1)/2}\), so that \(L(s,f)=\sum_{n\ge1}\lambda_f(n)n^{-s}\) is entire with functional equation \(s\leftrightarrow1-s\). We study the quotient
\[
Z_{f,d}(s):=\frac{L(s,f)}{\zeta(ds)}.
\]
Because \(L(s,f)\) is entire, \(Z_{f,d}\) has no geometric main pole: its only possible poles in \(\operatorname{Re}s>0\), under RH for \(\zeta\), are at the scaled zeros \(s=\rho/d\), with residue \(L(\rho/d,f)/(d\zeta'(\rho))\) unless cancelled by a zero of \(L(\rho/d,f)\). It has a zero at \(s=1/d\), a finite value \(Z_{f,d}(0)=-2L(0,f)\) independent of \(d\), and no pole at \(s=1\). Möbius inversion on \(d\)-th powers produces coefficients \(b_n=\sum_{m^d\mid n}\mu(m)\lambda_f(n/m^d)\). For smooth weights \(w\in C_c^\infty(0,\infty)\), we prove a no-main-term theorem: the smoothed partial sum is a sum over scaled zeta zeros plus \(O_{w,\varepsilon}(X^{1/(2d)+\varepsilon})\), with no main term. Convexity and Lindelöf bounds give explicit vertical exponents and unweighted Perron exponents \(2d/(4d-1)\) and \(1/2\); the sharp \(1/(2d)\) remains open. On the fixed line \(\operatorname{Re}s=1/4\), the raw cusp \(L\)-function satisfies \(|L(1/4+it,f)|\asymp t^{1/2}|L(3/4-it,f)|\), so its line mean square is \(T^{2+o(1)}\) (\(O(T^{2+\varepsilon})\) from the standard second-moment bound at \(3/4\), with the shifted moment asymptotic predicting \(\asymp T^2\)); this corrects an earlier \(T^{3/2+o(1)}\) statement. The signed benchmark \(Z(s)=\zeta(2s)/\zeta(s)\) decays on the same line, with mean square \(O(T^{1/2+2\varepsilon})\) under verified RH. Numerical spectra for \(\Delta\), \(32.2.a.a\), and \(9.4.a.a\) up to \(N_{\max}=10^7\) show peaks at \(\gamma_j/d\) for \(d=2,4,6\), supported by null tests, and direct evaluations of all 36 tested values \(L(\rho_j/d,f)\) are nonzero with \(|L|\in[0.921,5.160]\). Finally, the aligned product \(L(s,f)Z_S((d/2)s)/\zeta(ds)\) is holomorphic on \(\operatorname{Re}s>0\) and has a new zero at \(2/d\), unlike the literal product \(Z_{f,d}(s)Z_S(ds)\).

## 1. Normalized cusp forms and the quotient \(Z_{f,d}\)

Let \(f(z)=\sum_{n\ge1}a_nq^n\) be a normalized newform of weight \(k\), level \(N\), trivial nebentypus, with \(a_1=1\). Put \(a=(k-1)/2\) and
\[
\lambda_f(n):=\frac{a_n}{n^{(k-1)/2}},\qquad L(s,f):=\sum_{n\ge1}\lambda_f(n)n^{-s}. \tag{1.1}
\]
Deligne's bound \(|\lambda_f(n)|\le d(n)\) gives absolute convergence for \(\operatorname{Re}s>1\); \(L(s,f)\) is entire and satisfies
\[
\Lambda(s,f):=\Bigl(\frac{\sqrt N}{2\pi}\Bigr)^s\Gamma(s+a)L(s,f)=\varepsilon_f\,\Lambda(1-s,f), \tag{1.2}
\]
with \(\varepsilon_f=\pm1\) for real coefficients. Trivial zeros of \(L(s,f)\) lie at \(s=-a-m\), \(m\ge0\); nontrivial zeros lie in \(0<\operatorname{Re}s<1\).

We use three forms:
- \(\Delta=\eta^{24}\): weight \(12\), level \(1\), \(\lambda=\tau(n)/n^{11/2}\), Fricke \(w=+1\);
- \(32.2.a.a=\eta(4z)^2\eta(8z)^2\): weight \(2\), level \(32\), CM by \(\mathbb Q(i)\), \(w=-1\);
- \(9.4.a.a=\eta(3z)^8\): weight \(4\), level \(9\), CM by \(\mathbb Q(\sqrt{-3})\), \(w=+1\).

For the CM forms, coefficients were computed exactly from lattice sums: for \(32.2.a.a\), \(a_n=\frac14\sum_{N(w)=n}\chi_1(w)w\) with \(w\in\mathbb Z[i]\), \(\chi_1(i)=-i\); for \(9.4.a.a\), \(a_n=\frac16\sum_{N(w)=n}\chi_3(w)w^3\) with \(w\in\mathbb Z[\omega]\) and \(\chi_3(a+b\omega)=+1,-1,0\) according as \(a+b\equiv1,2,0\pmod3\). Both agree with the eta products for \(n\le60\) with zero mismatches.

For an integer \(d\ge1\) define
\[
Z_{f,d}(s):=\frac{L(s,f)}{\zeta(ds)}. \tag{1.3}
\]
Since \(1/\zeta(ds)\) has a simple zero at \(ds=1\), has simple poles at zeros of \(\zeta(ds)\), and \(\zeta(0)=-1/2\), the divisor follows from that of \(L(s,f)\).

**Convention.** Throughout, \(\rho=\beta+i\gamma\) runs over nontrivial zeros of \(\zeta\), so \(\beta=1/2\) under RH. The quotient \(Z_{f,d}\) is indexed by \(d\ge1\), while \(D=d/2\) is used for the aligned Selberg product in §4; numerical ordinates \(\gamma_j\) refer to the first zeros of \(\zeta\).

**Proposition 1 (divisor of \(Z_{f,d}\)).** \(Z_{f,d}\) is meromorphic on \(\mathbb C\). At \(s=\rho/d\), where \(\rho\) is a zero of \(\zeta\) of multiplicity \(m_\rho\), it has a pole of order \(\max(0,m_\rho-\operatorname{ord}_{\rho/d}L)\); if \(\rho\) is simple and \(L(\rho/d,f)\ne0\), the residue is
\[
\operatorname*{Res}_{s=\rho/d}Z_{f,d}(s)=\frac{L(\rho/d,f)}{d\,\zeta'(\rho)}. \tag{1.4}
\]
At \(s=1/d\) there is a zero of order \(1+\operatorname{ord}_{1/d}L\ge1\), generically simple. At \(s=-2m/d\) (\(m\ge1\)) there are poles from trivial zeros of \(\zeta\), unless cancelled by zeros of \(L\). At zeros of \(L\) there are zeros unless coincident with a \(1/\zeta\) pole. At \(s=0\),
\[
Z_{f,d}(0)=-2L(0,f), \tag{1.5}
\]
independent of \(d\). There is no pole at \(s=1\), and under RH for \(\zeta\) there is no pole in \(\operatorname{Re}s>1/(2d)\).

The values at \(0\) for the three forms are
\[
\begin{array}{c|ccc}
f & \Delta & 32.2.a.a & 9.4.a.a\\ \hline
L(0,f) & 0.734722929610348 & 0.371987385904164 & 0.614365500222437\\
Z_{f,d}(0) & -1.46944585922070 & -0.74397477180833 & -1.22873100044487
\end{array} \tag{1.6}
\]
The special value at \(1/d\) is always zero; locally, since \(\zeta(1+w)=1/w+O(1)\),
\[
Z_{f,d}(s)=d\,L(1/d,f)\,(s-1/d)+O\!\left((s-1/d)^2\right) \tag{1.7}
\]
when \(L(1/d,f)\ne0\), so the zero is simple with derivative \(dL(1/d,f)\). In the aligned Selberg product of §5 this zero is converted into a finite nonzero value.

At \(0\), the independence of \(d\) in (1.5) follows directly from \(\zeta(0)=-1/2\); the three numeric values in (1.6) are the ones used in the constant subtraction for the smoothed spectra of §3.

## 2. Coefficients, smoothed theorem, and vertical growth

For \(\operatorname{Re}s>1\), \(1/\zeta(ds)=\sum_{m\ge1}\mu(m)m^{-ds}\), so with
\[
b_n:=\sum_{m^d\mid n}\mu(m)\lambda_f(n/m^d) \tag{2.1}
\]
one has \(Z_{f,d}(s)=\sum_{n\ge1}b_nn^{-s}\). For \(w\in C_c^\infty(0,\infty)\) let \(\widehat w(s)=\int_0^\infty w(y)y^{s-1}\,dy\). Mellin inversion gives, for \(c>1\),
\[
\sum_{n\ge1}b_n\,w(n/X)=\frac1{2\pi i}\int_{(c)}Z_{f,d}(s)X^s\widehat w(s)\,ds. \tag{2.2}
\]

**Hypothesis (H\(_\sigma\)).** On the line \(\sigma_0=1/(2d)+\varepsilon\),
\[
|L(\sigma_0+it,f)|\ll (1+|t|)^A,
\qquad
\bigl|1/\zeta(d\sigma_0+idt)\bigr|\ll_\varepsilon(1+|t|)^\varepsilon. \tag{2.3}
\]
The second estimate is unconditional under RH for \(\zeta\), and also follows from standard zero-free regions; the first is polynomial growth.

**Convexity.** The functional equation (1.2) plus absolute convergence on \(\operatorname{Re}s=1+\varepsilon\) gives, for \(0\le\sigma\le1\),
\[
|L(\sigma+it,f)|\ll_{f,\varepsilon}\bigl(N(1+|t|)^2\bigr)^{(1-\sigma)/2+\varepsilon}. \tag{2.4}
\]
At \(\sigma_0\) this yields \(A_{\rm conv}=1-\sigma_0+\varepsilon=1-1/(2d)+O(\varepsilon)\). **Lindelöf on \(\operatorname{Re}s\ge1/2\)** gives \(|L(1-\sigma_0+it,f)|\ll t^\varepsilon\); applying the functional equation adds \(t^{1-2\sigma_0}\), so \(A_L=1-2\sigma_0+\varepsilon=1-1/d+O(\varepsilon)\).

Under RH for \(\zeta\), \(1/\zeta(ds)\) has no poles in \(\operatorname{Re}s>1/(2d)\), and Borel–Carathéodory supplies the polynomial bound (2.3) on the line \(\operatorname{Re}(ds)=1/2+d\varepsilon\). Shifting the contour from \(c>1\) to \(\sigma_0\) crosses no poles; rapid decay of \(\widehat w\) kills polynomial growth. This proves the no-main-term smoothing estimate:
\[
\sum_{n\ge1}b_n\,w(n/X)=O_{w,\varepsilon}\!\left(X^{1/(2d)+\varepsilon}\right). \tag{2.5}
\]
If \(w(0)\ne0\) (for example \(w_1=(1-y)_+\), \(\widehat w_1=1/[s(s+1)]\)), the pole of \(\widehat w\) at \(s=0\) contributes the constant Abel term \(Z_{f,d}(0)\) from (1.5).

Shifting further to \(\sigma_1=1/(2d)-\varepsilon\), with the same polynomial vertical bounds and rapid decay of \(\widehat w\), gives the zero-sum form
\[
\sum_{n\ge1}b_n\,w(n/X)
=\sum_{\rho}\frac{L(\rho/d,f)}{d\,\zeta'(\rho)}\,
\widehat w(\rho/d)\,X^{\rho/d}
+O_{w,\varepsilon}\!\left(X^{1/(2d)+\varepsilon}\right), \tag{2.6}
\]
under Lindelöf/functional-equation bounds for absolute convergence; standard avoidance of poles on horizontal segments is understood. For \(w_1\),
\[
S_{w_1}(X):=\sum_{n\le X}b_n(1-n/X)
=Z_{f,d}(0)+\sum_\rho C_\rho X^{\rho/d}+\cdots,
\qquad
C_\rho=\frac{d\,L(\rho/d,f)}{\rho(\rho+d)\,\zeta'(\rho)}. \tag{2.7}
\]

**Unweighted truncated Perron.** Taking \(c=1+1/\log X\) (error \(O(X^{1+\varepsilon}/T)\)) and shifting to \(\sigma_0\) (vertical error \(O(X^{\sigma_0}T^A)\)), balancing at \(T=X^{(1-\sigma_0)/(A+1)}\) gives
\[
O(X^{e_A+\varepsilon}),\qquad
e_A=\sigma_0+\frac{A(1-\sigma_0)}{A+1}. \tag{2.8}
\]
Thus
\[
e_{\rm conv}=\frac{2d}{4d-1}
\qquad\Bigl(\frac47,\frac8{15},\frac{12}{23}\text{ for }d=2,4,6\Bigr),
\qquad
e_L=\frac12. \tag{2.9}
\]
The relevant numerical exponents are collected in the following table. The final column is the unproved target \(1/(2d)\).

\[
\begin{array}{c|c|c|c|c|c}
d & \sigma_0 & A_{\rm conv} & A_L & e_{\rm conv} & e_L/target\\ \hline
1 & 1/2+\varepsilon & 1/2 & 0 & 2/3 & 1/2\ /\ 1/2\\
2 & 1/4+\varepsilon & 3/4 & 1/2 & 4/7 & 1/2\ /\ 1/4\\
4 & 1/8+\varepsilon & 7/8 & 3/4 & 8/15 & 1/2\ /\ 1/8\\
6 & 1/12+\varepsilon & 11/12 & 5/6 & 12/23 & 1/2\ /\ 1/12
\end{array} \tag{2.10}
\]
Here \(A_{\rm conv}=1-1/(2d)\) and \(A_L=1-1/d\) are the growth exponents on \(\sigma_0\) from (2.4) and from Lindelöf plus the functional equation. The target \(X^{1/(2d)+\varepsilon}\) requires \(A=0\), i.e. subpolynomial growth of \(Z_{f,d}\) on \(\operatorname{Re}s=1/(2d)+\varepsilon\), or a mean-square/\((L^*)\)-type substitute. Functional equation (1.2) forces \(L\) to grow like \(t^{1-2\sigma_0}=t^{1-1/d}\) on \(\sigma_0<1/2\) whenever \(L(1-\sigma_0+it)\) is not small, so pointwise \(A=0\) is not expected. For \(d=1\), \(L(s,f)/\zeta(s)\) has the familiar \(X^{1/2}\) Perron scale, where \(A_L=0\) and \(e_L=1/2\) already meet the target; no sharper unweighted exponent is claimed here.

**Line mean square at \(\operatorname{Re}s=1/4\) (Round-17 correction).** For a normalized weight-\(k\) newform \(L(s,f)\) with \(\Lambda(s,f)=(N^{1/2}/2\pi)^s\Gamma(s+a)L(s,f)\), \(a=(k-1)/2\), the functional equation gives
\[
|L(1/4+it,f)|=\left|\frac{\gamma(3/4-it)}{\gamma(1/4+it)}\right|\,|L(3/4-it,f)|
\asymp t^{1/2}|L(3/4-it,f)|,
\tag{2.11}
\]
since the gamma-factor ratio is \(\asymp t^{1/2}\) for fixed \(k,N\). The standard GL2 second-moment bound at \(\operatorname{Re}s=3/4\),
\(\int_T^{2T}|L(3/4-it,f)|^2\,dt\ll T^{1+\varepsilon}\), therefore gives
\[
\int_T^{2T}|L(1/4+it,f)|^2\,dt\ll T^{2+\varepsilon},
\tag{2.12}
\]
and the shifted second-moment asymptotic predicts \(\asymp T^2\), i.e. order \(T^{2+o(1)}\). This **corrects the Round-16 claim \(T^{3/2+o(1)}\)** (which corresponds to a gamma ratio \(t^{1/4}\), not \(t^{1/2}\)). It concerns the raw \(L(s,f)\); the quotient \(Z_{f,2}(s)=L(s,f)/\zeta(2s)\) has extra poles at \(\rho/2\) on \(\operatorname{Re}s=1/4\) and has no literal finite line \(L^2\) mean.

**Signed benchmark \(\zeta(2s)/\zeta(s)\).** For comparison with the parity-filtered \(B_2\) area series \(A(s)=\xi_{B_2}(s)\), consider \(Z(s)=\zeta(2s)/\zeta(s)=\sum_{n\ge1}\lambda(n)n^{-s}\). At \(s=1/4+it\),
\[
|Z(1/4+it)|^2=\frac{|\zeta(1/2+2it)|^2}{|\chi(1/4+it)|^2\,|\zeta(3/4-it)|^2},
\qquad |\chi(1/4+it)|\asymp t^{1/4},
\]
where \(\chi\) is the functional-equation factor of \(\zeta\). Under the kernel-checked RH (family 384; see the companion paper §4.1), \(|\zeta(1/2+2it)|\ll_\varepsilon t^\varepsilon\) and, since \(\operatorname{Re}(3/4)>1/2\), \(|1/\zeta(3/4-it)|\ll_\varepsilon t^\varepsilon\). Hence
\[
|Z(1/4+it)|\ll_\varepsilon t^{-1/4+\varepsilon},\qquad
\int_T^{2T}|Z(1/4+it)|^2\,dt\ll_\varepsilon T^{1/2+2\varepsilon}
\tag{2.13}
\]
(heuristically \(\asymp T^{1/2}\log T\)). This contrast shows that a *signed* Euler-product quotient can decay on the target line because the inverse zeta is moved to \(\operatorname{Re}>1/2\); the nonnegative-coefficient \(B_2\) series \(A(s)\) has no scalar functional equation of this type, which is why the mean-square question for \(A\) is genuinely different. The corrected exponents and benchmark are used in the companion paper §2.4 and are documented in `round17/meansquare-proof.md`.

## 3. Numerical spectra and direct residue checks

**Coefficient generation.** With \(N_{\max}=10^7\), \(\tau(n)\) for \(\Delta\) was computed exactly by PARI `mfcoefs(mfDelta(),Nmax)` and converted to double precision; normalized \(\lambda_f(n)\) are generally non-integral, so exact integer arithmetic is impossible for the quotient coefficients. CM coefficients came from compiled C lattice loops. Precision checks: \(L(2,f)\) from the Mellin/Fricke integral versus the direct series differs by at most \(2\times10^{-13}\); \(\sum_{n\le N_{\max}}b_nn^{-2}\) versus \(L(2,f)/\zeta(2d)\) differs by at most \(1.4\times10^{-12}\) for all nine pairs \((f,d)\); CM coefficients match eta products to \(n\le60\); Fricke signs hold to \(5\times10^{-16}\); \(\max|\lambda|\) is \(6.28,11.80,10.36\).

**Grid and spectrum.** For each \((f,d)\), the \(b_n\) were formed in \(O(N_{\max}\zeta(d))\) operations, and \(S_{w_1}(X)=\sum_{n\le X}b_n(1-n/X)\) was evaluated at \(6000\) log-uniform points \(X\in[2,0.995\times10^7]\). Writing \(R(X)=(S_{w_1}(X)-Z_{f,d}(0))/X^{1/(2d)}\), a Hann-windowed FFT zero-padded to \(2^{18}\) has resolution \(2\pi/\Delta t=0.4075\). The raised triangular weight \(w_2(y)=y(1-y)_+\) (with \(w_2(0)=0\), no Abel constant) reduces the residual mean/std to approximately \((-0.02,0.06\text{--}0.13)\) and preserves the peaks, confirming the constant subtraction.

**Peak table.** Here err \(=f_{\rm peak}-\gamma_j/d\); an asterisk means \(|{\rm err}|>0.5\) resolution (blended/leakage); ratio is the exact Hann projection amplitude divided by local median background.

\[
\begin{array}{c|cccc}
\text{form},d & j=1\ \text{err/ratio} & j=2 & j=3 & j=4\\ \hline
\Delta,2 & +0.0008/63.0 & -0.0020/37.0 & -0.0010/33.1 & +0.0055/4.5\\
f_{32},2 & -0.0085/42.4 & -0.0114/21.3 & -0.0010/16.8 & +0.0148/4.7\\
f_9,2 & +0.0008/65.0 & -0.0020/44.0 & -0.0103/34.4 & -0.0131/2.8\\
\Delta,4 & -0.0183/10.7 & +0.0036/2.2 & -0.0051/1.8 & -0.0532/2.2\\
f_{32},4 & +0.0097/9.3 & +0.0036/3.0 & -0.0051/1.6 & +0.1240/1.5\\
f_9,4 & -0.0089/15.8 & -0.0057/1.0 & +0.0042/2.3 & -0.0159/1.7\\
\Delta,6 & -0.0433/2.7 & -0.0442/1.4 & -0.4852^*/1.6^* & -0.0541/1.2\\
f_{32},6 & -0.0060/5.5 & -0.0722/0.8 & +0.1302/0.9 & +0.1231/2.4\\
f_9,6 & -0.0153/3.1 & -0.0815/2.2 & -0.4852^*/1.0^* & +0.4588^*/0.8^*
\end{array} \tag{3.1}
\]
At \(d=2\) the first seven zeros give clear peaks with frequency errors at most about \(0.015\); at \(d=4\), lines \(1\)–\(3\) are mostly resolved; at \(d=6\), \((\gamma_3-\gamma_2)/6=0.665\) lies below the Hann resolution \(0.4075\), so higher lines merge and only \(j=1\) (partly \(j=2,4\)) are clean local maxima. The resolution quoted here is set by the log-uniform sampling grid and the zero-padded FFT, not by an analytic uncertainty principle.

**Null tests.** On the pre-specified first \(K=7\) frequencies \(\gamma_j/d\), Fisher random-frequency, translation-comb, and shuffled-residual tests give:
- \(\Delta\): \(d=2\) \(0.00084/0.0010/0.086\); \(d=4\) \(0.044/0.014/0.12\); \(d=6\) \(0.16/0.052/0.068\).
- \(f_{32}\): \(d=2\) \(0.0014/0.0075/0.0020\); \(d=4\) \(0.0066/0.0040/0.0020\); \(d=6\) \(0.044/0.0050/0.0020\).
- \(f_9\): \(d=2\) \(0.00084/0.0010/0.0020\); \(d=4\) \(0.0185/0.0075/0.0020\); \(d=6\) \(0.088/0.022/0.0020\).

The \(p\)-floors are \(1/200000\) for the random set, \(1/2001\) for translation, and \(1/501\) for shuffling. Single-frequency \(p\)-values at \(j=1\) are \(0.0006\) for \(d=2\) and for \(f_9\) at \(d=4\), \(0.0014\text{--}0.0031\) for most \(d=4\) cases, and \(0.0014\text{--}0.0126\) for \(d=6\). The combined \(d=6\) tests are weakest; we do not overclaim.

**Direct non-cancellation and amplitude/phase.** With \(a=(k-1)/2\),
\[
L(s,f)=\frac{(2\pi)^{s+a}}{\Gamma(s+a)}
\int_{1/\sqrt N}^{\infty}f(iy)
\Bigl[y^{s+a-1}+wN^{k/2-s-a}i^k y^{k-s-a-1}\Bigr]\,dy \tag{3.2}
\]
(checked against \(L(2,f)\)) was used to evaluate \(L(\rho_j/d,f)\) for \(j\le4\), all three forms, and \(d=2,4,6\). All \(36\) values are nonzero, with
\[
|L(\rho_j/d,f)|\in[0.921,5.160]. \tag{3.3}
\]
For \(w_1\), the predicted coefficient is \(C_\rho\) from (2.7). Observed Hann projection amplitude \(2|C_{\rm obs}|\) versus \(2|C_\rho|\) agrees to \(0.2\%\text{--}0.3\%\) at \(d=2\) for all forms and \(j\le4\) (for \(\Delta\), \(d=2\): \(1.002,0.998,0.998,1.000\); phase errors \(<0.001\) rad), to at most \(4\%\) at resolved \(d=4\) lines (phase \(\le0.04\) rad), and within about \(10\%\) for the first two \(d=6\) lines (phase \(<0.07\) rad; merged \(j\ge3\) deviate up to about \(25\%/0.55\) rad by leakage). These checks test the residue formula (1.4) and the sign/normalisation of the Hankel/Mellin transform (3.2) simultaneously: a sign error in the Fricke involution or a missing \(d\)-factor would flip or rescale the observed phase/amplitude.

**Worked frequency scale.** The first five ordinates \(\gamma_j\) are
\[
14.13472514,\ 21.02203964,\ 25.01085758,\ 30.42487613,\ 32.93506159.
\]
The detected targets are \(\gamma_j/d\). For \(d=2\) they are approximately \(7.067,10.511,12.505,15.212,16.468\), spaced by about \(3.4\); for \(d=4\) they are \(3.534,5.256,6.253,7.606,8.234\), spaced by \(1.7\), still several resolution units apart; for \(d=6\) they are \(2.356,3.504,4.168,5.071,5.489\), with the first gap \(1.148\) and the third/fourth gap \(0.904\), while \((\gamma_3-\gamma_2)/6=0.665\) is already below the \(0.4075\) resolution. This explains why the Hann spectra resolve progressively fewer lines as \(d\) increases. In the \(\Delta,2\) row of (3.1), the four peak errors are \(+0.0008,-0.0020,-0.0010,+0.0055\), all well inside the resolution; the exact Hann amplitudes match the residue prediction to about \(0.2\%\) and the phases agree to better than \(0.001\) rad.

**Reproducibility.** The numerical results in (1.6), (3.1), and (3.3) were produced by
\[
\texttt{experiments/pythagorean\_zeta\_round16\_cusp.py}
\quad\longrightarrow\quad
\texttt{experiments/output\_round16\_cusp.txt}.
\]
The run took about \(97\) s: PARI computation of \(\tau(n)\) to \(10^7\) about \(66\) s, C lattice sums about \(0.7\) s, nine spectra about \(2\) s each, and direct \(L(\rho_j/d,f)\) evaluations about \(3\) s total. All files are under `~/newmath`; `~/lean` was untouched. Numerical peaks are finite-window observations and are not used as substitutes for the analytic statements of §§1–2 and §4.

## 4. Aligned Selberg cancellation

**Conventions for the Selberg divisor.** We use the \(PSL(2,\mathbb Z)\) normalization of Round 14/15 and Round 17 Maass II (`round15/selberg-2.md`, `round17/maass-2.md`): in \(\operatorname{Re}u>0\), \(Z_S\) has a simple zero at \(u=1\), zeros at \(u=1/2\pm ir_j\) with multiplicity \(m_j\), and zeros at \(u=\rho/2\) for nontrivial zeros \(\rho\) of \(\zeta\); its only pole in \(\operatorname{Re}u>0\) is simple at \(u=1/2\). Negative integers are zeros, not poles; poles occur at \(u=0\) and \(u=1/2-k\) (\(k\ge0\)). The scattering determinant satisfies \(\varphi(1/2)=-1\) and \(\varphi(s)\varphi(1-s)=1\) (checked numerically to \(3.2\times10^{-61}\) at rational points). Therefore \(Z_S(ds)\) vanishes at \(s=\rho/(2d)\), not \(\rho/d\). Consequently the literal product \(Z_{f,d}(s)Z_S(ds)\) does not cancel the \(1/\zeta(ds)\) poles at \(\rho/d\). The aligned denominator is \(Z_S((d/2)s)\), matching the \(B_2/G_2\) products with \(D=d/2\).

**Theorem candidate (aligned product).** For \(D>0\), set
\[
F_{f,D}(s):=\frac{L(s,f)\,Z_S(Ds)}{\zeta(2Ds)}. \tag{4.1}
\]
Given the standard Selberg divisor above, \(F_{f,D}\) is holomorphic on \(\operatorname{Re}s>0\). For \(d=2,4,6\) and \(D=d/2\), write \(F_{f,d}(s)=L(s,f)Z_S((d/2)s)/\zeta(ds)\). Then:
- \(F_{f,d}\) has zeros at the nontrivial zeros of \(L(s,f)\) (on \(\operatorname{Re}s=1/2\) under GRH for \(f\));
- Maass zeros of \(Z_S\) give zeros at \(s=1/d\pm 2ir_j/d\) with multiplicity \(m_j\);
- \(s=2/d\) is a new simple zero, since \(Z_S(1)=0\) and there is no geometric pole to cancel it (unless \(L(2/d,f)=0\), in which case the zero has higher order);
- \(s=1/d\) is finite and, provided \(L(1/d,f)\ne0\), nonzero, because the pole of \(Z_S(Ds)\) at \(Ds=1/2\) is cancelled by the zero of \(1/\zeta(2Ds)\) at \(2Ds=1\);
- at \(s=\rho/d\), the Selberg zero at \(Ds=\rho/2\) cancels the \(1/\zeta(2Ds)\) pole, leaving \(\operatorname{ord}L(\rho/d,f)\); hence \(F_{f,d}\) is finite, and is zero only if \(L(\rho/d,f)=0\);
- there are no poles in \(\operatorname{Re}s>0\).

On the negative real axis, at \(s=-m/D\) (\(m\ge1\)) the trivial-zero pole of \(1/\zeta(2Ds)\) is cancelled by the Selberg zero of order \(\mu_m\), leaving order \(\mu_m-1+\operatorname{ord}L\ge0\); there are simple poles at \(s=-(2k-1)/(2D)\), \(k\ge1\), unless cancelled by \(L\). On the boundary \(s=0\) there is a pole from \(Z_S(0)\).

**Literal product.** \(Z_{f,d}(s)Z_S(ds)=LZ_S(ds)/\zeta(ds)\) is only meromorphic in \(\operatorname{Re}s>0\): it has uncancelled poles at \(\rho/d\), a pole at \(1/(2d)\), zeros at \(\rho/(2d)\), Maass zeros at \(1/(2d)\pm ir_j/d\), and a double zero at \(1/d\). The aligned product (4.1) is the correct cusp analogue. In the language of the companion paper §7 and Round 17 Maass II, \(Z_S\) is the Mayer determinant and \(Q_d=\zeta(2ds)/Z_S(ds)\) has the positive generalized expansion over closed geodesics and squares; the aligned product here cancels the same divisor structures in the holomorphic cusp setting.

**Comparison with \(B_2/G_2\) and theta/lattice quotients.** For \(B_2\) (\(d=4\), \(D=2\)) one has \(F_B=Z_\Delta Z_S(2s)\), and for \(G_2\) (\(d=6\), \(D=3\)) one has \(F_G=S_RZ_S(3s)\), where \(Z_\Delta=A_{B_2}/[(1+2^{-2s})\zeta(4s)]\) and \(S_R=A_{G_2}/[(1+3^{-3s})\zeta(6s)]\). Both \(Z_\Delta\) and \(S_R\) have geometric Witten poles at \(1/2\) and \(1/3\), respectively, equal to \(1/D\); these poles cancel the Selberg zero \(Z_S(1)=0\), so the corresponding points are finite nonzero. Cusp quotients have no geometric main pole, so the same point \(s=1/D=2/d\) is instead a genuine simple zero of \(F_{f,d}\).

\[
\begin{array}{c|c|c|c|c}
\text{product} & D & \text{finite at }1/d & \text{at }2/d=1/D & \text{Maass zeros}\\ \hline
F_B=Z_\Delta Z_S(2s) & 2 & - & \text{finite nonzero} & 1/4\pm ir_j/2\\
F_G=S_R Z_S(3s) & 3 & - & \text{finite nonzero} & 1/6\pm ir_j/3\\
F_{f,2}=LZ_S(s)/\zeta(2s) & 1 & \text{finite nonzero} & \text{simple zero} & 1/2\pm ir_j\\
F_{f,4}=LZ_S(2s)/\zeta(4s) & 2 & \text{finite nonzero} & \text{simple zero} & 1/4\pm ir_j/2\\
F_{f,6}=LZ_S(3s)/\zeta(6s) & 3 & \text{finite nonzero} & \text{simple zero} & 1/6\pm ir_j/3
\end{array} \tag{4.2}
\]
The \(B_2/G_2\) rows have no \(1/d\)-entry here because their Witten main pole is at \(1/D\); for the cusp rows the point \(1/d=1/(2D)\) is the cancellation between the Selberg pole at \(1/(2D)\) and the zero of \(1/\zeta(1)\).

In theta/lattice primitive zetas \(Z_L^{\rm prim}(s)=Z_L(s)/\zeta(2s)\), the scaling is \(d=2\); these retain arithmetic theta poles and have the universal special value \(Z_L^{\rm prim}(0)=2\) for every even lattice (from \(Z_L(0)=-1\) and \(\zeta(0)=-1/2\)), in contrast with the \(f\)-dependent value \(Z_{f,d}(0)=-2L(0,f)\) in (1.5). They also have nontrivial zeros of \(Z_L\) and denominator poles at \(\rho/2\), so the same reason that forbids a geometric main pole in \(Z_{f,d}\) is absent: cusp forms are entire, whereas theta zetas are not.

## 5. Scope, limitations, and open problems

1. **No new L-function or RH claim.** The quotients, Möbius inversion on \(d\)-th powers, and normalized \(\lambda_f(n)\) are elementary packaging applied to classical cusp forms. The main new statements are the systematic family \(L(s,f)/\zeta(ds)\), its divisor and no-main-term analysis, the frequency detection and direct \(L(\rho/d,f)\) checks, and the aligned Selberg product.
2. **Hypotheses.** The divisor statement (Proposition 1) is unconditional given standard theory of \(\zeta\) and \(L(s,f)\). The smoothed estimate (2.5) uses RH for \(\zeta\) (kernel-checked via family 384 in the project record) and polynomial vertical growth of \(L(s,f)\), the latter unconditional by convexity. The zero-sum form (2.6) additionally uses standard contour avoidance and growth bounds. The line mean-square statement (2.12) for the raw \(L\)-function uses the standard GL2 second-moment bound at \(\operatorname{Re}s=3/4\); the matching lower order is the predicted shifted moment asymptotic, so \(T^{2+o(1)}\) is an upper bound plus standard prediction, not a new theorem. The signed benchmark (2.13) uses verified RH (family 384) and standard zero-free-region bounds on \(\operatorname{Re}s>1/2\).
3. **Unweighted counts.** The unweighted Perron exponents (2.9) are not sharp: \(X^{1/(2d)+\varepsilon}\) remains open and would require \(A=0\) or a mean-square/\((L^*)\) substitute. Functional-equation growth makes pointwise \(A=0\) unlikely below \(1/2\).
4. **Numerics.** The spectra are finite-window observations at \(N_{\max}=10^7\); the \(d=6\) lines are resolution-limited. Direct non-cancellation is verified only for the \(36\) tested triples \((f,d,j\le4)\); it is not a theorem for all zeros. Amplitude/phase agreement is excellent for isolated lines and degrades for merged lines, as expected from leakage.
5. **Selberg input.** The divisor of \(Z_S\) is taken from the standard modular-surface theory; no new Selberg-trace calculation is performed here. The aligned product theorem is conditional on that divisor. The positivity question for generalized Selberg/Maass expansions, and GRH for non-CM \(L(s,f)\), are separate open problems.
6. **Open targets.** The main open items are: a proof of the sharp unweighted estimate \(O(X^{1/(2d)+\varepsilon})\); a proof of non-cancellation \(L(\rho/d,f)\ne0\) for all zeros (only finite checks are available); GRH for non-CM \(f\); and a systematic quantitative comparison of the cusp waves with the \(B_2/G_2\) and theta/lattice wave hierarchies. None of these is claimed here.

## Data availability

The script and its full numerical output are preserved under `~/newmath/experiments` as `pythagorean_zeta_round16_cusp.py` and `output_round16_cusp.txt`. Derived tables are reproduced in `round16/cusp-forms.md`. The Round-17 line mean-square correction, signed benchmark, and Selberg/Maass data are in `round17/meansquare-proof.md`, `round17/maass-2.md`, and the companion main paper §§2.4, 7; all files are under `~/newmath`, and `~/lean` was not modified.

## References

- LMFDB (forms \(32.2.a.a\), \(9.4.a.a\), and \(\Delta\)); MIT OCW 18.783 (cusp-form \(L\)-functions), as cited in `round16/cusp-forms.md`.
- J. Kühn, N. Robles, and D. Zeindler, arXiv:1609.03738 (normalized coefficients and \(L\)-functions of cusp forms).
- DLMF §27.4.5 (Möbius inversion and Dirichlet series of reciprocal zeta); standard lecture notes on \(1/\zeta\).
- W. Nowak (1997, 2005); M. N. Huxley and W. Nowak (1996), primitive lattice point results, as cited in `round16/cusp-forms.md` and `paper/quarter-scaled-zeros-paper.md`.
- T. A. Hulse, C. I. Kuan, D. Lowry-Duda, and A. Walker, arXiv:1512.01299 (closest prior art: \(L(s,f\times g)/\zeta(2s)\) with pole cancellation).
- D. A. Hejhal, LNM 548 (1976), LNM 1001 (1983); A. Vignéras, Astérisque 61 (1979), 235–249 (modular-surface Selberg zeta and trace formula, as cited in `round14/selberg-numeric.md`).
- D. Mayer, Bull. Amer. Math. Soc. 25 (1991), Thm 2 (Mayer transfer-operator determinant).
- E. Witten (1991); K. C. Au, arXiv:2412.17196; Y. Komori, K. Matsumoto, and H. Tsumura, arXiv:0907.0972 (Witten zeta functions and values, as cited in `round13/quantum-bridge.md`).
- Standard Perron formula and zero-free region inputs: as in `round16/wildcard-converses.md` and the Selberg/Pythagorean references cited there.
