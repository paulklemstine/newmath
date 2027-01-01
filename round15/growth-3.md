# Round 15 — Universal Perron growth barrier, Euler-product benchmarks, and vertical growth of \(A(s)=\xi_{B_2}(s)\)

**Date:** 2026-12-30. **Read:** `round14/{growth-2,SUMMARY}.md`, `round13/{growth-attack,erh-384-check}.md`, `round11/close-the-gap.md`, `round14` growth scripts/output.  
**Scripts/outputs:** `experiments/pythagorean_zeta_round15_growth.py` \(\to\) `output_round15_growth.txt`; `experiments/pythagorean_zeta_round15_benchmarks.py` \(\to\) `output_round15_benchmarks.txt`.  
Family 384 is kernel-checked, so RH and the Dedekind/Hecke ERH inputs are quoted unconditionally; below “RH” means this verified theorem.

**Verdict.** (i) The sufficient vertical-growth input for an unweighted \(O(X^{1/(2d)+\varepsilon})\) theorem is precisely *subpolynomial* growth of \(Z_{\rm all}\) on lines \(\Re s=1/(2d)+\delta\) (or a mean-square bound \(T^{1+\eta}\) there); polynomial growth \(t^p\) hardens the sharp Perron exponent to the exact \((1/(2d)+p)/(1+p)\). (ii) For \(Z(s)=\zeta(ks)/\zeta(ds)\) under RH we get genuine unweighted theorems with scaled-zero poles: in particular \(\sum_{n\le X}\lambda(n)=O(X^{1/2+\varepsilon})\), and for \(d\le k<2d\),
\(\sum_{n\le X}c_{k,d}(n)=X^{1/k}/\zeta(d/k)+O_\varepsilon(X^{1/(2d)+\varepsilon})\) with signed coefficients; for \(k<d\) Perron degrades to \(E=(d-k+1)/(3d-k)\). Among quotients \(\prod_i\zeta(k_is)/\zeta(ds)\) with numerator \(t^{o(1)}\) on the target line (\(k_i\ge d\)), **no nontrivial nonnegative-coefficient quotient exists**; nonnegative examples necessarily have some \(k_i<d\) (e.g. \(\zeta(s)/\zeta(2s)=\sum\mu^2(n)n^{-s}\)) and Perron alone misses the sharp bound. (iii) New higher-cutoff numerics confirm drift at \(t\gtrsim 2\cdot10^4\) is a truncation artifact, while for \(t\le10^4\) the exponent fits still track \(1-4\sigma\) within \(\pm0.1\); fits are unstable to the \(t\)-window at low \(\sigma\), and at \(\sigma=1/4\) the extended mean-square \(I(T)/(T\log T)\) stabilises near \(2\), so it is consistent with \(T\log T\) (allowed by (5.1)) rather than proving a positive power. (iv) No new rigorous pointwise bound on lines \(\sigma>1/8\) or on (L*) is obtained from RH/ERH + Shintani/spectral/angular methods; one small rigorous mean-square improvement by Hardy convexity is recorded.

## 1. The universal Perron growth barrier [PROVED]

Let \(d\ge1\), \(\alpha:=1/(2d)\). Suppose
\[
Z_{\rm prim}(s)=\sum_{n\ge1}a_n n^{-s}=Z_{\rm all}(s)/\zeta(ds)
\]
(up to analytic nonvanishing factors), where \(Z_{\rm all}(s)=\sum b_n n^{-s}\) has \(b_n\ge0\) and meromorphic continuation to \(\Re s>\alpha\). Under RH the zeros of \(\zeta(ds)\) lie on \(\Re s=\alpha\); for every fixed \(\sigma_0>\alpha\) and every \(\varepsilon>0\),
\[
|1/\zeta(ds)|\ll_{\sigma_0,\varepsilon}|t|^\varepsilon \qquad(\Re s=\sigma_0,\ |t|\ge2),
\tag{1.1}
\]
by the standard RH zero-free inverse bound (Titchmarsh Thm 14.2). Also, under RH, \(\zeta(w+it)\ll_\varepsilon(1+|t|)^\varepsilon\) for \(\Re w\ge1/2\) (Littlewood/Lindelöf under RH).

**Lemma 1 (Perron exponents).** Fix \(\sigma_0=\alpha+\delta\) and suppose
\[
|Z_{\rm all}(\sigma_0+it)|\le C_\delta(1+|t|)^{p(\sigma_0)},\qquad |t|\ge2.
\tag{1.2}
\]
Assume the usual polynomial strip bound and that the horizontal segments are absorbed (in §2 the starting line can be taken arbitrarily close to the abscissa; see the E8 remark for a counterexample when it cannot). Then truncated Perron with height \(T=X^\tau\) gives
\[
\sum_{n\le X}a_n=\sum_{\substack{\rho\ {\rm poles}\\ \Re\rho>\sigma_0}}\operatorname{Res}_{\rho}\!\Big(Z_{\rm prim}(s)\frac{X^s}{s}\Big)
+O_{\delta,\varepsilon}\!\big(X^{(\sigma_0+p)/(1+p)+\varepsilon}\big).
\tag{1.3}
\]
Indeed the near-Perron error is \(\ll X^{1+\varepsilon}/T\), the vertical integral on \(\Re s=\sigma_0\) is \(\ll X^{\sigma_0}T^p\log T\), and balancing \(1-\tau=\sigma_0+p\tau\) gives
\[
\tau=\frac{1-\sigma_0}{1+p},\qquad
E(\sigma_0,p)=1-\tau=\frac{\sigma_0+p}{1+p}.
\tag{1.4}
\]
Including the inverse-zeta exponent \(q\) changes this to \((p,q)\mapsto p+q\), \(E=(\sigma_0+p+q)/(1+p+q)\); under (1.1) one takes \(q=\varepsilon\).

**Corollary 1 (exact barrier formula).** With \(\sigma_0=\alpha+\delta\):
1. If \(p(\sigma_0)=p>0\) is fixed as \(\delta\downarrow0\), then
\[
\inf_{\delta>0}E(\alpha+\delta,p)=\frac{\alpha+p}{1+p}
=\frac{\frac1{2d}+p}{1+p}>\frac1{2d}.
\tag{1.5}
\]
This is the requested exact polynomial-growth exponent. Numerically for \(\alpha=1/8\): \(p=1\mapsto9/16\), \(p=1/2\mapsto5/12\), \(p=1/4\mapsto3/10\).
2. If \(p(\alpha+\delta)\to0\) as \(\delta\downarrow0\) (in particular if there are \(\delta_j,\eta_j\downarrow0\) with \(|Z_{\rm all}(\alpha+\delta_j+it)|\le C_j|t|^{\eta_j}\)), then \(E\to\alpha\), giving the unweighted \(O_\varepsilon(X^{\alpha+\varepsilon})\) theorem. Thus the sufficient growth condition is exactly subpolynomial growth on shrinking lines approaching \(\Re s=\alpha\), not merely any fixed positive power.
3. If \(p(\alpha+\delta)\to p_0>0\), the best exponent is \((\alpha+p_0)/(1+p_0)\); if a bound is available on every line, one optimises \(E(\sigma,p(\sigma))=(\sigma+p(\sigma))/(1+p(\sigma))\) over \(\sigma>\alpha\).

**Lemma 2 (mean-square substitute).** If for some sequence \(\delta_j,\eta_j\downarrow0\),
\[
\int_T^{2T}|Z_{\rm prim}(\alpha+\delta_j+it)|^2\,dt\ll_j T^{1+\eta_j}\qquad(T\ge2),
\tag{1.6}
\]
then dyadic Cauchy–Schwarz gives \(\int_1^X|Z_{\rm prim}(\alpha+\delta_j+it)|\,dt/t\ll_j X^{\eta_j/2+\varepsilon}\); Perron with \(T=X\) yields error \(O_j(X^{\alpha+\delta_j+\eta_j/2+\varepsilon})\). Hence (1.6) implies unweighted \(O_\varepsilon(X^{\alpha+\varepsilon})\). More generally a mean-square bound \(T^{1+\eta}\) on a fixed line \(\sigma_0\) gives exponent \(\sigma_0+\eta/2\) (for \(A\) at \(\sigma_0=1/4,\eta=0\) this is \(1/4\)). For \(A\), (1.6) is Round-11's (5.1). Conversely, pointwise (1.2) implies (1.6) with \(\eta=2p(\sigma_0)\); thus (1.6) is strictly weaker than pointwise subpolynomial growth.

**Smoothing and positivity.** For a fixed \(w\in C^\infty_c((0,\infty))\), \(\widetilde w\) decays faster than any power, so any polynomial vertical growth is integrable: the weighted sum \(S_w(X)\) has error \(O_{w,\varepsilon}(X^{\sigma_0+\varepsilon})\) for every \(\sigma_0>\alpha\) (Round-11 Thm A), no (L*)-type input needed. Positivity \(b_n\ge0\) makes the abscissa a real singularity (Landau) and removes cancellation in the defining Dirichlet series, but by itself does **not** force positive polynomial growth on vertical lines left of the abscissa (ζ(s) has nonnegative coefficients and is \(t^\varepsilon\) on \(\Re s=1/2+\delta<1\) under RH). For \(A\), the barrier comes from the meromorphic continuation/MB representation, not from positivity alone.

### 1.1 Application to \(A(s)=\xi_{B_2}(s)\)

Here \(d=4\), \(\alpha=1/8\), \(Z_{\rm all}=A(s)\) (coefficients \(r(n)\ge0\)), and
\[
Z_{\rm prim}(s)=Z_\Delta(s)=\frac{A(s)}{(1+2^{-2s})\zeta(4s)}.
\]
The factor \((1+2^{-2s})^{-1}\) is bounded and nonzero on \(\Re s>1/8\), and (1.1) supplies \(q=\varepsilon\). Using the models for \(p(\sigma)\) from Rounds 11–14 and Lemma 1/2:

| input for \(A\) | \(p(\alpha+\delta)\) as \(\delta\downarrow0\) | boundary \(E=(1/8+p)/(1+p)\) | optimised \(\inf_{\sigma>1/8}E\) |
|---|---|---|---|
| Zhai \(p_Z=4/3-8\sigma/3\) | \(1-(8/3)\delta\to1\) | \(9/16\) | \(1/2\) (at \(\sigma\to1/2\)) |
| Round-13 MB + RH \(p_{\rm RH}\) | \(1-4\delta\to1\) | \(9/16\) | \(1/2\) (on \([1/4,1/2]\)) |
| chirp candidate \(p_{\rm cand}=\max(0,1-4\sigma)\) | \(1/2-4\delta\to1/2\) | \(5/12\) | \(1/4\) (at \(\sigma=1/4\)) |
| (L*) / (5.1) / subpolynomial | \(\to0\) | \(1/8\) | \(1/8\) |

Two conclusions matter. First, even the *conjectural* chirp law (4.1) has \(p\to1/2\) at the boundary \(1/8\), so Lemma 1 gives only \(O(X^{5/12+\varepsilon})\) on the boundary line and \(O(X^{1/4+\varepsilon})\) after optimising at \(\sigma=1/4\) (where \(p=0\)); it does **not** prove \(X^{1/8+\varepsilon}\). Second, every known rigorous pointwise bound has \(p\to1\) at \(1/8\), so Perron gives at best \(9/16\) on the boundary and \(1/2\) after optimisation; Round-14's table is thus an instance of (1.4), not an accident.

### 1.2 Explicit Euler-product/numerator examples

**(a) \(E_8\) primitive theta count (blocked).** The primitive \(E_8\)-root count is \(r_{\rm prim}(n)=240\sum_{d^2\mid n}\mu(d)\sigma_3(n/d^2)=240\prod_{p^e\parallel n}p^{3(e-1)}(p^3+1)\ge0\) (checked against \(\sum_{d^2\mid n}r_{\rm prim}(n/d^2)=240\sigma_3(n)\) for \(n\le100\); see benchmark output). Its Dirichlet series is
\[
Z_{\rm prim}(s)=\frac{240\,\zeta(s)\zeta(s-3)}{\zeta(2s)},\qquad d=2,\quad \alpha=1/4,\quad Z_{\rm all}=240\zeta(s)\zeta(s-3).
\]
Under RH, on \(\sigma=1/4+\delta\): \(\zeta(s)\) has \(p_1=1/2-\sigma=1/4-\delta\) by the functional equation plus the RH bound on \(\zeta(1-s)\) at \(\Re=3/4-\delta\), and \(\zeta(s-3)\) has \(p_2=1/2-(\sigma-3)=13/4-\delta\) (dual \(\zeta(4-s)\) has \(\Re=15/4-\delta>1\)). Hence \(p(\delta)=7/2-2\delta\to7/2\), and (1.5) gives \(E=(1/4+7/2)/(1+7/2)=5/6\) (optimising over \(\sigma\in[1/4,7/2]\) gives the same minimum at \(\sigma=1/4\)). The growth of \(\zeta(s-3)\) on the target line—with no scalar FE for the product—blocks Perron. Moreover the coefficients grow like \(n^3\), so absolute convergence requires \(c>4\); the literal truncated Perron horizontal term \(X^c/T\) then forces \(E\ge(\sigma+p(\sigma)c)/(1+p(\sigma))\): at \(\sigma=1/4\) this is \(19/6\), and optimising over \(\sigma\) still gives \(>3\) (e.g. \(25/8\) at \(\sigma=1/2\)), worse than the elementary \(O(X^3)\) from \(C(X)=240\sum_{k\le X}\mu^2(k)S_3(\lfloor X/k\rfloor)\). Fixed smooth weights still give \(O_{w,\varepsilon}(X^{1/4+\varepsilon})\) via Mellin because \(\widetilde w\) decay kills the \(t^{7/2}\) growth.

**(b) \(Z(s)=\zeta(2ds)/\zeta(ds)\) (Perron-good).** Here \(Z_{\rm all}=\zeta(2ds)\): on \(\Re s=\alpha+\delta\), \(\Re(2ds)=1+2d\delta>1\), so \(|Z_{\rm all}|\le\zeta(1+2d\delta)\ll_\delta1\), while (1.1) controls \(1/\zeta(ds)\). Thus \(p=0\), Lemma 1 gives \(O_\varepsilon(X^{\alpha+\varepsilon})\) unconditionally under 384. The coefficients are signed:
\[
\frac{\zeta(2ds)}{\zeta(ds)}=\sum_{m\ge1}\lambda(m)m^{-ds}
=\sum_{n\ge1}c_d(n)n^{-s},\qquad c_d(m^d)=\lambda(m),
\]
with \(\lambda\) the Liouville function. Hence the unweighted statement is
\[
\sum_{n\le X}c_d(n)=\sum_{m\le X^{1/d}}\lambda(m)=O_\varepsilon(X^{1/(2d)+\varepsilon}).
\tag{1.7}
\]
The scaled-zero poles are at \(s=\rho/d\) (\(\Re s=1/(2d)\)); the numerator pole at \(s=1/(2d)\) sits on the same line, so Perron to the right of the line gives the absolute order (1.7) but does not separate a main term from the zero sum. At \(d=1\), (1.7) is the classical RH bound \(\sum_{n\le X}\lambda(n)=O(X^{1/2+\varepsilon})\).

## 2. Solvable Euler-product benchmarks [PROVED under RH/384]

Let \(Z_{k,d}(s)=\zeta(ks)/\zeta(ds)\), \(d\ge1\), \(\alpha=1/(2d)\), and let \(c_{k,d}(n)\) be its Dirichlet coefficients (signed except for cancellations). Under RH we use
\[
|\zeta(ks+it)|\ll_{\delta,\varepsilon}(1+|t|)^\varepsilon\quad (k\ge d,\ \Re s=\alpha+\delta),
\qquad |1/\zeta(ds+it)|\ll_{\delta,\varepsilon}(1+|t|)^\varepsilon .
\tag{2.1}
\]
For \(k\ge d\), Perron on \(\Re s=\alpha+\delta\) (horizontal terms absorbed as \(c\to(\max(1/k,1/d))^+\)) yields, with poles crossed exactly when \(1/k>\alpha\):

| regime | exact Perron theorem under RH | exponent |
|---|---|---|
| \(k=d\) | \(Z_{k,d}\equiv1\) (cancellation) | trivial |
| \(d<k<2d\) | \(\displaystyle \sum_{n\le X}c_{k,d}(n)=\frac{X^{1/k}}{\zeta(d/k)}+O_\varepsilon(X^{1/(2d)+\varepsilon})\) | \(1/(2d)\) |
| \(k\ge2d\) | \(\displaystyle \sum_{n\le X}c_{k,d}(n)=O_\varepsilon(X^{1/(2d)+\varepsilon})\) (no pole right of \(\alpha\)) | \(1/(2d)\) |
| \(k<d\) | \(\displaystyle \sum_{n\le X}c_{k,d}(n)=\frac{X^{1/k}}{\zeta(d/k)}+O_\varepsilon(X^{E_{k,d}+\varepsilon})\), \(\ E_{k,d}=\dfrac{d-k+1}{3d-k}\) | \(>\dfrac{1}{2d}\) |

For \(k<d\), \(\Re(ks)<1/2\) on the target line, so the functional equation gives \(|\zeta(ks)|\asymp t^{1/2-k\alpha-k\delta+o(1)}\), i.e. \(p(\delta)=(d-k)/(2d)-k\delta\to(d-k)/(2d)=:p_0\); Lemma 1 then gives \(E=(\alpha+p_0)/(1+p_0)=(d-k+1)/(3d-k)\). A clean concrete new instance with a genuine main term and scaled zeros is \(k=3,d=2\):
\[
\zeta(3s)/\zeta(2s)=\sum c(n)n^{-s},\qquad
\sum_{n\le X}c(n)=\frac{X^{1/3}}{\zeta(2/3)}+O_\varepsilon(X^{1/4+\varepsilon}),
\tag{2.2}
\]
with \(c(p^2)=-1,c(p^3)=1,c(p)=0\), etc. (first values in benchmark output); the poles at \(\rho/2\) lie on \(\Re s=1/4\). Another clean instance is \(d=2,k=1\):
\[
\zeta(s)/\zeta(2s)=\sum\mu^2(n)n^{-s},\qquad
\sum_{n\le X}\mu^2(n)=\frac{X}{\zeta(2)}+O_\varepsilon(X^{2/5+\varepsilon})\quad\text{(Perron)},
\tag{2.3}
\]
but here a separate Möbius-hyperbola identity \(\mu^2(n)=\sum_{d^2\mid n}\mu(d)\) and RH for \(M(x)\) improves the error to \(O_\varepsilon(X^{1/4+\varepsilon})\), showing Perron's \(2/5\) is not optimal when extra coefficient structure is available.

**Products.** For \(Z(s)=\prod_{i=1}^r\zeta(k_is)/\zeta(ds)\), all \(k_i\ge d\), the same proof gives
\[
\sum_{n\le X}c(n)=\sum_{\substack{\rho\ {\rm pole}\\ \Re\rho>1/(2d)}}\operatorname{Res}_{\rho}\Big(Z(s)\frac{X^s}{s}\Big)+O_\varepsilon(X^{1/(2d)+\varepsilon}),
\tag{2.4}
\]
with coincident \(1/k_i\) producing higher-order poles (log factors harmless). If some \(k_i<d\), then \(p_0=\sum_{k_i<d}(d-k_i)/(2d)\) and Lemma 1 gives \(E=(1/(2d)+p_0)/(1+p_0)\) with \(p_0\) replaced by the sum; residues at poles \(\Re>E\) are still crossed. Denominator powers \(\zeta(ds)^{-m}\) are allowed (inverse subpolynomial bound unchanged) and do not alter the exponents.

**Nonnegative-coefficient classification.** For \(\prod_i\zeta(k_is)/\zeta(ds)\) with all \(k_i\ge d\), the local Euler factor at \(p\) is \(F(X)=(1-X^d)\prod_i(1-X^{k_i})^{-1}\), \(X=p^{-s}\). Its numerator expansion has coefficient \(a_d=\#\{n_i\ge0:\sum k_in_i=d\}\), which is \(1\) iff some \(k_i=d\), otherwise \(0\) (all \(k_i\ge d\)). Hence the coefficient of \(X^d\) in \(F\) is \(a_d-1\): it equals \(-1<0\) unless some \(k_i=d\), in which case \(\zeta(ds)\) cancels and the quotient is simply a product of \(\zeta(k_is)\) (nonnegative but with no scaled-zero denominator). Thus:
- **No nontrivial nonnegative-coefficient quotient of this Perron-good form exists.**
- Apart from the cancellation case\(k_i=d\), nonnegative variants require some \(k_i<d\); e.g. \(\zeta(s)/\zeta(2s)=\sum\mu^2(n)n^{-s}\) (since \(1\mid2\)) or \(\zeta(ds)/\zeta(2ds)=\sum\mu^2(n)n^{-ds}\), but then \(p_0>0\) and Perron alone gives \(E>1/(2d)\) (for \(d=2,k=1\), \(2/5\) instead of \(1/4\)).
- The \(E_8\) primitive series is a nonnegative-coefficient primitive quotient, but outside this unshifted class; its nonnegativity comes from the shifted theta identity, and its growth is still blocked (\(p=7/2\)).

## 3. Vertical growth, finite-\(T\) artifacts, and mean-square at \(\sigma=1/4\) [NUMERICAL]

**Setup.** The Round-14 Stieltjes cutoff formula with \(X=10^{12},\dots,10^{17}\) was used; \(A(2)=0.031377417381186\) is stable to all cutoffs. \(X=10^{15}\) is the main cutoff, \(X=10^{14}\) gives drift error bars, and \(X=10^{16}/10^{17}\) tests convergence. 28 log-spaced \(t\in[30,10^4]\), 12 values of \(\sigma\). Full tables are in `output_round15_growth.txt`; summary (RMS4 is the slope of log bin-RMS over 4 log-bins, with formal SE; drift14/15 is max relative pointwise cutoff change on the grid—the corresponding medians are \(3.1\times10^{-2},3.7\times10^{-3},9.5\times10^{-5}\) at \(\sigma=0.13,0.25,0.40\), with maxima near zeros):

| \(\sigma\) | \(p_Z\) | \(p_{\rm RH13}\) | \(p_{\rm cand}\) | OLS raw \(\pm\) s.e. | Theil–Sen | RMS3 | RMS4 \(\pm\) s.e. | drift14/15 |
|---|---|---|---|---|---|---|---|---|
| 0.130 | .987 | .980 | .480 | .535\(\pm\).059 | .537 | .516 | .562\(\pm\).055 | 6.3e-1 |
| 0.160 | .907 | .860 | .360 | .428\(\pm\).058 | .423 | .402 | .445\(\pm\).047 | 4.9e-1 |
| 0.200 | .800 | .700 | .200 | .284\(\pm\).061 | .286 | .248 | .285\(\pm\).027 | 3.7e-1 |
| 0.250 | .667 | .500 | .000 | .114\(\pm\).081 | .116 | .079 | .102\(\pm\).019 | 2.2e-1 |
| 0.300 | .533 | .400 | .000 | .006\(\pm\).071 | .012 | -.009 | -.004\(\pm\).087 | 8.5e-2 |
| 0.400 | .267 | .200 | .000 | -.021\(\pm\).071 | -.024 | -.035 | -.028\(\pm\).071 | 8.2e-3 |
| 0.500 | .000 | .000 | .000 | .006\(\pm\).059 | -.006 | -.036 | -.026\(\pm\).034 | 5.0e-4 |

**What the new fits say.**
- Across \(0.13\le\sigma\le0.22\), a 2-D fit of the fitted exponent gives `OLS_raw: p=1.0005-3.577σ`, `RMS3: 1.012-3.813σ`, `RMS4: 1.078-3.962σ`; the chirp law predicts slope \(-4\), intercept \(1\), while Zhai/RH13 predict slopes \(-8/3\), \(-4\) with larger intercepts \(4/3,3/2\). Formal cross-\(\sigma\) SEs are tiny (0.01), but they ignore the \(t\)-window and cutoff systematics below.
- **The fit is not robust to the \(t\)-window.** At \(\sigma=0.13\), RMS3 slopes for the first \(12,16,20,24,28\) \(t\)-points are \(0.371,0.466,0.614,0.621,0.516\); at \(\sigma=0.20\): \(0.281,0.275,0.323,0.329,0.248\). Local block RMS slopes (first to last quarter) are \(0.41,-0.13,-0.39,0.08\) at \(\sigma=0.13\), i.e. sign-changing fluctuations rather than a clean power. In particular the apparent \(+0.08\) offset of RMS4 above \(p_{\rm cand}\) for \(\sigma\le0.22\) is not stable.
- **High-\(t\) points \(t\ge3\cdot10^4\) are not converged and must be discarded.** At \(\sigma=0.13\): \(|A(10^4)|=85.46,85.65,85.69\) for \(X=10^{15},10^{16},10^{17}\) (0.2%, 0.05%); but at \(t=3\cdot10^4\), \(307.3,337.0,412.6\) (9%,18%), and at \(t=10^5\), \(60.0,113.6,42.1\) (47%,170%). At \(\sigma=0.25,t=10^5\): \(0.91,1.55,0.77\) (41%,101%). At \(\sigma\ge0.4\) convergence is good even at \(t=10^5\) (drift \(\le4\cdot10^{-3}\) at 0.4, \(\le10^{-4}\) at 0.5). Thus Round-14's \(t\le10^4\) range was at the edge of convergence at low \(\sigma\), and any claimed growth at \(t>10^4\) is a cutoff artifact; the drift is caused by the slowly decaying Stieltjes tail (empirical scale \(tX^{1/8-\sigma}\)).
- **Reassessment vs \(p_Z\)/RH13 and vs chirp.** Over the converged range \(t\le10^4\), fitted exponents at \(\sigma\le0.22\) are ~0.3–0.5 at \(\sigma=0.13\), far below Zhai's ~0.99 and RH13's ~0.98 (by factors >10 in amplitude at \(t=10^4\)); the data still decisively disfavour both upper bounds in finite range. At \(\sigma=0.3\)–\(0.5\) slopes are statistically zero, consistent with boundedness. But the finite range cannot distinguish exact \(t^{1-4\sigma}\) from a slower crossover, nor does the sparse oscillatory sample pin the exponent better than \(\sim\pm0.1\) at low \(\sigma\).
- **Growth law consistency.** There is no functional equation for \(A\) (Round 13/14), so no symmetry or convexity constraint relates \(p(\sigma)\) at \(1/8\) to values elsewhere; the only analytic constraints are upper bounds \(p_{\rm RH13},p_Z\) and PL interpolation. The exponent \(1-4\sigma\) has a natural origin only in the MB chirp: \(|\chi(s+c+iy)\chi(3s-c-iy)|\asymp t^{1-4\sigma}\), and negative values are clamped to boundedness at \(\sigma=1/4\). It could be the true upper exponent if the dual \(\zeta\)-product does not cancel the chirp, but the numerics neither prove exactness nor give a lower bound; in particular an upper bound \(t^{\max(0,1-4\sigma)}\) alone would not logically refute (L*) or (5.1) (a two-sided \(\asymp\) law would).

**Mean-square at \(\sigma=1/4\) to \(T=500\).** Dense trapezoid \(h=0.1\) on \(t\in[10,1000]\) at \(X=10^{12}\) (no aliasing: \(\log X=27.6<\pi/h=31.4\), \(h=0.1\) vs \(0.2\) differs \(<5\cdot10^{-4}\) on \([100,200]\), \([400,500]\)); cutoff check at 40 points: median relative change \(X=10^{12}\to10^{13}\) is \(3.4\cdot10^{-3}\), \(X=10^{12}\to10^{14}\) is \(4.1\cdot10^{-3}\) (max near zeros 10–14%). Results:

| \(T\) | 10 | 20 | 50 | 100 | 200 | 400 | 500 |
|---|---|---|---|---|---|---|---|
| \(I(T)=\int_T^{2T}|A|^2dt\) | 30.48 | 69.01 | 342.3 | 890.3 | 1973 | 5012 | 6488 |
| \(I(T)/T\) | 3.05 | 3.45 | 6.85 | 8.90 | 9.87 | 12.53 | 12.98 |
| \(I(T)/(T\log T)\) | 1.32 | 1.15 | 1.75 | 1.93 | 1.86 | 2.09 | 2.09 |

Fits over \(T\ge100\) give log-slope \(1.248\pm0.031\) (effective \(p_{\rm ms}=0.124\pm0.016\)); over \(T\ge200\), \(1.310\pm0.037\). Thus \(I(T)/T\) is still increasing—there is no numerical support for a bounded \(I(T)/T\)—but \(I(T)/(T\log T)\) stabilises at \(\approx2.0\)–2.1 for \(T\ge100\). So the data are consistent with \(I(T)\asymp T\log T\), which is allowed by (5.1) (\(T^{1+\eta}\) for every \(\eta>0\)), and do not force a positive power \(p_{\rm ms}\approx0.12\). Larger \(T\) (and a non-Stieltjes representation) would be needed to separate \(\log T\) from \(T^{0.12}\); FFT-binning evaluation was tested but binning error is amplified by cancellation (\(\kern1pt\sim0.6\%\) at \(t=10^4\) even with \(h=5\cdot10^{-6}\)), so direct evaluation was retained.

## 4. Fresh attempt at (L*) and sharpest formal implication graph

**Attempts that yield no new pointwise bound on \(\sigma>1/8\).** (a) RH plus the MB formula still gives only \(p_{\rm RH}(\sigma)=3/2-4\sigma\) on \((1/8,1/4]\): to beat the \(t^{1/2}\) \(L^1\)-norm of \(F\) one needs cancellation in the \(y\)-integral against the chirp \(\chi_1\chi_2\), which is (3.2), unproved. (b) *Shintani/spectral:* the binary-cubic Shintani zeta has a degree-4 FE but is a different four-variable object; Hough–Lee's \(t^{98/99}\) subconvexity is far from \(t^\varepsilon\) and does not apply to \(A\). No scalar FE or Rankin–Selberg unfolding exists for \(A\) (checked again in 2026 literature, Round 14 §1.2). (c) *Hecke/angular:* \(A(s)=\frac{4^s}{8}\sum_k a_k(s)[L_k(2s)-4(1+2^{-2s})\zeta(4s)]\) has \(a_k(s)\asymp k^{\sigma-1}\), so the \(k\)-sum diverges for every \(\sigma>0\). Using the Hecke FE gives summands \(a_k(s)\gamma_k(s)L_{-k}(1-2s)\asymp k^{-3\sigma}L_{-k}(1-2s)\), but the dual argument \(1-2s\) has real part \(1-2\sigma<1/2\) for \(\sigma>1/4\); verified RH gives zero locations and (via the classical RH corollary) individual \(t^\varepsilon\) bounds on \(\Re w>1/2\), but not uniform-in-weight bounds on \(\Re w<1/2\), and does not make the absolutely divergent angular series converge on any \(1/8<\sigma\le1/3\). Cesàro/Abel continuation remains limited to \(\Re s>1/2\). (d) *Zero-location data:* verified 384 locates zeros of \(\zeta(4s)\) on \(\Re s=1/8\) but gives no information on values or zeros of \(A\); zero-density/mean-square of \(1/\zeta(4s)\) does not overcome the \(t^{1/2}\) kernel loss. So (L*) remains open and no new rigorous pointwise bound on a line \(\sigma>1/8\) is obtained.

**One small rigorous mean-square refinement [PROVED, conditional only on cited inputs].** Using Zhai's mean-square at \(b=24/73\) (\(\lambda(b)=1\)) and the RH pointwise bound \(\lambda(\sigma)\le1+2p_{\rm RH}=4-8\sigma\) on \(1/8<\sigma\le1/4\); by Hardy's convexity theorem for mean values (valid under the known polynomial strip bound; poles at \(1/2,1/3\) are harmless from this strip), the mean-square exponent \(\lambda(\sigma)=\inf\{\lambda:\int_T^{2T}|A(\sigma+it)|^2dt\ll T^{\lambda+\varepsilon}\}\) satisfies
\[
\lambda(\sigma)\le 1+\frac{2(b-\sigma)}{b-1/8}\quad(1/8<\sigma\le b),\qquad
\lambda(\sigma)\le1\quad(b\le\sigma\le1/2),
\tag{4.1}
\]
with \(b=24/73\). At \(\sigma=1/4\) this gives \(\lambda=211/119\approx1.773\), improving the pointwise-derived \(2\); at \(\sigma=0.2\) it gives \(2.264\) vs \(2.4\). It gives no unweighted gain (mean-square Perron at \(1/4\) gives \(E=1/4+(\lambda-1)/2=0.637>1/2\)), but it is the only new rigorous mean-square statement found. (All numbers reproduce in `output_round15_benchmarks.txt` §5.)

**Sharpest implication graph.** Write:
- **(R)** verified RH/ERH (384); consequences: (1.1), \(\zeta(w+it)\ll t^\varepsilon\) for \(\Re w\ge1/2\), and zero-free location.
- **(Z)** Zhai unconditional \(\int_T^{2T}|A(24/73+it)|^2dt\ll T\log^7T\).
- **(P_RH)** Round-13 MB pointwise bounds \(p_{\rm RH}\); **(P_Z)** Zhai pointwise \(p_Z\).
- **(L*)** \(\exists\delta_j,\eta_j\downarrow0: |A(1/8+\delta_j+it)|\le C_j|t|^{\eta_j}\).
- **(MS)** \(\exists\delta_j,\eta_j\downarrow0:\int_T^{2T}|A(1/8+\delta_j+it)|^2dt\ll_j T^{1+\eta_j}\) (Round-11 (5.1)).
- **(C)** chirp MB estimate (Round-14 (3.2)); **(P_c)** its formal consequence \(p_{\rm cand}(\sigma)=\max(0,1-4\sigma)\). Let **(L_low)** be a two-sided lower bound \(p(\sigma)\ge c>0\) for all \(\sigma\in(1/8,1/4]\).

Then
\[
\begin{array}{c}
\mathbf{(R)}\ \Rightarrow\ \mathbf{(P_{RH})},\quad \text{smoothed }S_w(X)\text{ error }X^{1/8+\varepsilon},\quad
\mathbf{(R)+(Z)+(P_{RH})}\Rightarrow(4.1)\text{ mean-square envelope},\\[2mm]
\mathbf{(L^*)}\ \Rightarrow\ \mathbf{(MS)}\ \Rightarrow\ \sum_{n\le X}\text{seed}(n)=\text{main}+O_\varepsilon(X^{1/8+\varepsilon}),\\[2mm]
\mathbf{(R)+(C)}\ \Rightarrow\ \mathbf{(P_c)}\ \Rightarrow\ \text{unweighted }O(X^{1/4+\varepsilon})\text{ via }\sigma=1/4
\quad(\text{not }X^{1/8+\varepsilon}),\\[2mm]
\mathbf{(P_c)+(L_{\rm low})}\ \Rightarrow\ \neg\mathbf{(L^*)}\ \text{and}\ \neg\mathbf{(MS)};
\qquad \mathbf{(P_c)}\text{ alone does not refute them.}
\end{array}
\]
Also (L*) is stronger than (MS); (MS) is not known to imply (L*); the unweighted \(X^{1/8+\varepsilon}\) theorem could in principle hold without either via direct cancellation in the lattice tail, but no such proof is known. Under (R), \(\mathbf{(L^*)}\) or \(\mathbf{(MS)}\) closes the unweighted theorem; nothing in 384, Shintani, spectral or angular methods supplies either.

## 5. Status ledger and bottom line

**Proved rigorously.** Universal Lemma 1/2 (Perron exponents \((1/(2d)+p)/(1+p)\), subpolynomial/mean-square sufficiency); the Euler-product theorems (1.7), (2.2), (2.4) under verified RH/384, with signed coefficients and scaled-zero poles at \(\Re s=1/(2d)\); the nonnegative-coefficient classification for \(\prod\zeta(k_is)/\zeta(ds)\); the \(E_8\) growth computation \(p=7/2\), \(E=5/6\) (and horizontal \(19/6\) obstruction); the Hardy-convexity mean-square envelope (4.1).

**Numerical, finite range.** For \(t\le10^4\) and \(X=10^{15}\)–\(10^{16}\), \(|A(\sigma+it)|\) is still well below Zhai/RH13 at \(\sigma\le0.22\) and consistent with boundedness on \(\sigma\ge1/4\); RMS fits give exponents near \(\max(0,1-4\sigma)\), with a non-robust \(\sim+0.08\) offset below \(1/4\) and \(t\)-window uncertainty \(\pm0.1\). Points \(t\ge3\cdot10^4\) at \(\sigma\le0.25\) are unconverged (drift up to 170%), so earlier extrapolations beyond \(10^4\) are invalid. At \(\sigma=1/4\), \(I(T)/(T\log T)\approx2.0\)–2.1 for \(T=100\)–500, consistent with \(T\log T\) (and hence with (5.1) at \(1/4\)) as well as with a small positive power \(p_{\rm ms}\approx0.12\pm0.02\).

**Open / bottom line.** \((L^*)\), (5.1) and unweighted \(O(X^{1/8+\varepsilon})\) remain unproved; the best rigorous unweighted exponent for \(P(X)\) remains \(127/616\) (Zhai under RH/384) and the smoothed theorem \(X^{1/8+\varepsilon}\) is unconditional modulo standard polynomial bounds. The growth barrier is precisely the subpolynomial-at-\(1/(2d)\) condition of §1; no current analytic input supplies it for \(A\).
